#!/usr/bin/env python3
"""Export confirmed HOG and/or single-copy sets without suitability filtering."""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from workflow_io import (PipelineError, digest, file_info, output_hashes, read_tsv,
                         sha256, stage, write_tsv)
from orthofinder_inputs import safe, write_fasta
from orthofinder_pipeline import result_summary
from orthofinder_store import DiskStore, tsv_writer


def groups(path, samples, store, scope):
    with path.open(encoding='utf-8-sig', newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        fields = reader.fieldnames or []
        key = 'Orthogroup' if 'Orthogroup' in fields else 'HOG'
        metadata = {'Orthogroup', 'HOG', 'OG', 'Gene Tree Parent Clade'}
        if key not in fields or len(fields) != len(set(fields)) or set(fields) - metadata - set(samples):
            raise PipelineError(f'Unexpected orthogroup/HOG table columns: {path}')
        for row in reader:
            if None in row or any(value is None for value in row.values()):
                raise PipelineError('Malformed orthogroup/HOG row')
            name = safe(row[key], 'orthogroup')
            store.mark(scope, 'group', name)
            members = {}
            for sample in set(fields) - metadata:
                values = [v.strip() for v in row[sample].split(',') if v.strip()]
                for value in values:
                    store.mark(scope, 'gene', value)
                members[sample] = values
            yield name, members


def validated_run(root):
    complete = json.loads((root / 'complete.json').read_text())
    if complete.get('scope') != 'L2_OrthoFinder_inference' or complete.get('status') != 'COMPLETE':
        raise PipelineError('A completed new dual-entry OrthoFinder run is required')
    for name, key in (('orthofinder_results.tsv', 'results_sha256'), ('available_hog_nodes.tsv', 'nodes_sha256')):
        if sha256(root / name) != complete[key]:
            raise PipelineError('Changed public OrthoFinder manifest')
    run = json.loads((root / 'run.json').read_text())
    if digest(run) != complete['signature']:
        raise PipelineError('Changed run provenance')
    prepared = root / 'prepared'
    receipt = json.loads((prepared / 'complete.json').read_text())
    if receipt['signature'] != complete['signature'] or receipt['outputs'] != output_hashes(prepared):
        raise PipelineError('Changed representative proteins/CDS/maps')
    native = json.loads((root / 'inference.json').read_text())
    work = root / native['attempt']
    if native['signature'] != complete['signature'] or native['outputs'] != output_hashes(work):
        raise PipelineError('Changed native inference output')
    result = work / native['result']
    if str(result.relative_to(root)) != complete['result_relative_dir']:
        raise PipelineError('Native result path differs from completion receipt')
    summary = result_summary(result, complete['samples'])
    return complete, prepared, result, summary


def export(root, config_path, output, resume=False):
    root = root.resolve(strict=True)
    complete, prepared, result, summary = validated_run(root)
    output = output.resolve()
    if output == root or root in output.parents or output in root.parents:
        raise PipelineError('Export output and inference directory must be separate')
    cfg = json.loads(config_path.read_text(encoding='utf-8-sig'))
    if not isinstance(cfg, dict) or not cfg or set(cfg) - {'hog', 'single_copy'}:
        raise PipelineError('Select hog and/or single_copy with explicit dataset settings')
    all_samples = complete['samples']
    for branch, spec in cfg.items():
        required = {'node', 'taxa'} if branch == 'hog' else {'taxa', 'min_taxa', 'min_loci'}
        if not isinstance(spec, dict) or set(spec) != required:
            raise PipelineError(f'{branch} requires exactly {sorted(required)}')
        taxa = spec['taxa']
        if not isinstance(taxa, list) or len(taxa) < 2 or any(not isinstance(t, str) for t in taxa) or len(set(taxa)) != len(taxa) or set(taxa) - set(all_samples):
            raise PipelineError('Explicit unique dataset analysis-unit labels required, drawn from this run')
        if branch == 'single_copy':
            if type(spec['min_taxa']) is not int or not 2 <= spec['min_taxa'] <= len(taxa) or type(spec['min_loci']) is not int or spec['min_loci'] < 1:
                raise PipelineError('Confirm single-copy min_taxa and dataset-specific positive min_loci')
        else:
            nodes = {r['node']: r for r in summary['nodes']}
            if not isinstance(spec['node'], str) or spec['node'] not in nodes or not nodes[spec['node']]['available']:
                raise PipelineError('Choose an available HOG node from this completed run')
            if set(taxa) - set(nodes[spec['node']]['samples'].split(',')):
                raise PipelineError('HOG taxa must belong to the selected ancestral node')
    sig = digest(dict(inference_signature=complete['signature'], config=cfg,
                      config_file=file_info(config_path), script=sha256(__file__),
                      inputs_script=sha256(Path(__file__).with_name('orthofinder_inputs.py')),
                      store_script=sha256(Path(__file__).with_name('orthofinder_store.py')),
                      shared_io=sha256(Path(__file__).resolve().parents[1] / 'workflow_io.py')))

    def action(work):
        from contextlib import ExitStack
        with ExitStack() as stack:
            store = DiskStore(work / 'export-index.sqlite', prepared, all_samples)
            stack.callback(store.close)
            membership = stack.enter_context(tsv_writer(work / 'gene_tip_map.tsv',
                ['branch', 'locus', 'tip', 'id', 'sample', 'taxon', 'gene_id', 'transcript_id']))
            sequence_map = stack.enter_context(tsv_writer(work / 'sequence_map.tsv', ['branch', 'record_id', 'sample']))
            evaluations = stack.enter_context(tsv_writer(work / 'evaluate_inputs.tsv',
                ['dataset_id', 'branch', 'locus', 'path', 'sequence_type', 'requires_mafft', 'evaluation_state',
                 'copies', 'represented_taxa', 'tip_map', 'sequence_map', 'source_table']))
            return export_branches(work, store, membership, sequence_map, evaluations)

    def export_branches(work, store, membership, sequence_map, evaluations):
        statistics = []
        for branch, spec in cfg.items():
            folder = work / branch
            (folder / 'protein').mkdir(parents=True)
            (folder / 'cds').mkdir()
            if branch == 'hog':
                node = next(r for r in summary['nodes'] if r['node'] == spec['node'])
                table = result / node['table']
            else:
                table = result / 'Orthogroups/Orthogroups.tsv'
            count, examined = 0, 0
            for name, members in groups(table, all_samples, store, branch):
                examined += 1
                # Validate every membership, including copies outside the selected subset.
                for sample, identifiers in members.items():
                    for identifier in identifiers:
                        if store.rep(identifier)['sample'] != sample:
                            raise PipelineError(f'Unknown or mismatched native gene ID: {identifier}')
                selected = {t: members.get(t, []) for t in spec['taxa']}
                if branch == 'single_copy' and (any(len(v) > 1 for v in selected.values()) or
                                                 sum(bool(v) for v in selected.values()) < spec['min_taxa']):
                    continue
                if not any(selected.values()):
                    continue
                protein_records, cds_records = [], []
                for sample, identifiers in selected.items():
                    for identifier in identifiers:
                        tip = sample if branch == 'single_copy' else identifier
                        row = store.rep(identifier)
                        protein_records.append((tip, store.sequence('protein', identifier)))
                        cds_records.append((tip, store.sequence('cds', identifier)))
                        membership.writerow(dict(branch=branch, locus=name, tip=tip, id=identifier,
                                               sample=sample, taxon=row['taxon'],
                                               gene_id=row['gene_id'], transcript_id=row['transcript_id']))
                        sequence_map.writerow(dict(branch=branch, record_id=tip, sample=sample))
                write_fasta(folder / 'protein' / (name + '.fa'), protein_records)
                write_fasta(folder / 'cds' / (name + '.fa'), cds_records)
                store.db.execute('INSERT INTO loci VALUES (?,?,?,?)',
                    (branch, name, len(protein_records), sum(bool(v) for v in selected.values())))
                count += 1
            blocked = branch == 'single_copy' and count < spec['min_loci']
            state = 'blocked_insufficient' if blocked else 'pending'
            statistics.append(dict(branch=branch, examined_groups=examined, exported_loci=count,
                                   requested_taxa=len(spec['taxa']), min_taxa=spec.get('min_taxa', ''),
                                   min_loci=spec.get('min_loci', ''), evaluation_state=state,
                                   reason='Too few single-copy loci for the confirmed plan; pause this branch' if blocked else 'L3-02 suitability evaluation required'))
            for name, copies, taxa in store.db.execute('SELECT name,copies,taxa FROM loci WHERE branch=? ORDER BY rowid', (branch,)):
                # Proteins remain orthology evidence; only matched CDS enters evaluation/alignment.
                for kind in ('cds',):
                    evaluations.writerow(dict(dataset_id=branch + '_' + spec.get('node', 'root') + '_' + kind,
                        branch=branch, locus=name, path=str(output / branch / kind / (name + '.fa')),
                        sequence_type='nucleotide',
                        requires_mafft=1, evaluation_state=state, copies=copies, represented_taxa=taxa,
                        tip_map=str(output / 'gene_tip_map.tsv'), sequence_map=str(output / 'sequence_map.tsv'), source_table=str(table)))
        write_tsv(work / 'dataset_summary.tsv', ['branch', 'examined_groups', 'exported_loci', 'requested_taxa', 'min_taxa', 'min_loci', 'evaluation_state', 'reason'], statistics)
        store.db.commit()
        from workflow_io import atomic_json
        atomic_json(work / 'export_provenance.json', dict(config=cfg, source_run=str(root), source_signature=complete['signature'],
                    native_result=str(result), hog_nodes=summary['nodes']))
        return dict(status='EXPORTED_PENDING_EVALUATION', datasets=statistics)

    receipt = stage(output, sig, action, resume)
    for dataset in receipt['datasets']:
        print(dataset['branch'], dataset['exported_loci'], dataset['evaluation_state'], dataset['reason'])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run-dir', type=Path, required=True)
    parser.add_argument('--config', type=Path, required=True)
    parser.add_argument('--output-dir', type=Path, required=True)
    parser.add_argument('--resume', action='store_true')
    args = parser.parse_args()
    export(args.run_dir, args.config.resolve(strict=True), args.output_dir, args.resume)


if __name__ == '__main__':
    try:
        main()
    except (ValueError, OSError) as exc:
        print(f'ERROR: {exc}', file=sys.stderr)
        sys.exit(1)
