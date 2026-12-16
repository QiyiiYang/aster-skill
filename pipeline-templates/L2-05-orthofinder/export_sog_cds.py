#!/usr/bin/env python3
"""Selected SOI SOGs -> matched CDS family/strict single-copy evaluation inputs."""
from __future__ import annotations

import argparse
from collections import Counter
from contextlib import ExitStack
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from workflow_io import PipelineError, atomic_json, digest, file_info, output_hashes, read_tsv, sha256, stage, write_tsv
from orthofinder_inputs import safe, write_fasta
from orthofinder_store import DiskStore, tsv_writer
from export_datasets import validated_run


def selected_sog(source, inference, result):
    """Verify managed SOI output and the exact OrthoFinder evidence it consumed."""
    receipt = json.loads((source / 'complete.json').read_text())
    run = json.loads((source / 'run.json').read_text())
    if (receipt.get('state') != 'COMPLETE' or receipt.get('scope') != 'SOI_syntenic_groups'
            or digest(run) != receipt.get('signature')):
        raise PipelineError('A completed, unchanged SOI run is required')
    if sha256(source / 'sog_results.tsv') != receipt['manifest_sha256']:
        raise PipelineError('Changed SOG manifest')
    if set(receipt.get('stages', [])) != {'orthology', 'filtered', 'clustered'}:
        raise PipelineError('SOI stage receipts are incomplete')
    for name in receipt['stages']:
        folder = source / name
        r = json.loads((folder / 'complete.json').read_text())
        if r['signature'] != receipt['signature'] or r['outputs'] != output_hashes(folder):
            raise PipelineError('Changed SOI stage: ' + name)
    old_result = Path(run['config']['orthofinder_results'])
    # SOI may have consumed an archived copy of the same native result. Verify
    # every consumed native evidence file by content, not an old scratch prefix.
    checked = set()
    for item in run['inputs']:
        path = Path(item['path'])
        if old_result in path.parents:
            relative = path.relative_to(old_result)
            if sha256(result / relative) != item['sha256']:
                raise PipelineError('SOI orthology evidence differs from the CDS source')
            checked.add(str(relative))
    if 'Orthogroups/Orthogroups.tsv' not in checked:
        raise PipelineError('Missing SOI-to-OrthoFinder provenance link')
    rows = read_tsv(source / 'sog_results.tsv', ('relative_groups',))
    if len(rows) != 1 or rows[0]['relative_groups'] != 'clustered/syntenic_orthogroups.mcl':
        raise PipelineError('Unexpected SOG output path')
    return source / rows[0]['relative_groups'], receipt


def export(source, run_dir, config_path, output, resume=False):
    source, run_dir = source.resolve(strict=True), run_dir.resolve(strict=True)
    inference, prepared, result, _ = validated_run(run_dir)
    groups, receipt = selected_sog(source, inference, result)
    cfg = json.loads(config_path.read_text(encoding='utf-8-sig'))
    if not isinstance(cfg, dict) or not cfg or set(cfg) - {'family', 'single_copy'}:
        raise PipelineError('Select family and/or single_copy with explicit taxa/min_loci')
    for branch, spec in cfg.items():
        if not isinstance(spec, dict) or set(spec) != {'taxa', 'min_loci'}:
            raise PipelineError('Each branch requires exactly taxa and min_loci')
        taxa = spec['taxa']
        if (not isinstance(taxa, list) or len(taxa) < 2 or any(not isinstance(t, str) for t in taxa)
                or len(set(taxa)) != len(taxa) or set(taxa) - set(inference['samples'])):
            raise PipelineError('Explicit unique analysis units from the source run required')
        if branch == 'family' and set(taxa) != set(inference['samples']):
            raise PipelineError('Family export preserves the full source cohort; no implicit pruning')
        if type(spec['min_loci']) is not int or spec['min_loci'] < 1:
            raise PipelineError('Confirm a positive per-branch min_loci criterion')
    output = output.resolve()
    for root in (source, run_dir):
        if output == root or output in root.parents or root in output.parents:
            raise PipelineError('CDS output must be separate from the input run directories')
    if config_path.resolve() == output or output in config_path.resolve().parents:
        raise PipelineError('Keep export config outside output')
    code = Path(__file__).parent
    sig = digest(dict(soi=receipt['signature'], groups=file_info(groups), inference=inference['signature'],
        source_run=file_info(source / 'run.json'), config=cfg, config_file=file_info(config_path),
        code={p.name: sha256(p) for p in [Path(__file__), code / 'export_datasets.py',
            code / 'orthofinder_store.py', code / 'orthofinder_inputs.py', code.parent / 'workflow_io.py']}))

    def action(work):
        statistics = []
        with ExitStack() as stack:
            store = DiskStore(work / 'cds-index.sqlite', prepared, inference['samples'])
            stack.callback(store.close)
            maps = stack.enter_context(tsv_writer(work / 'gene_tip_map.tsv',
                ['branch', 'locus', 'tip', 'id', 'sample', 'taxon', 'gene_id', 'transcript_id']))
            decisions = stack.enter_context(tsv_writer(work / 'group_decisions.tsv',
                ['branch', 'locus', 'copies', 'represented_taxa', 'decision']))
            evaluation = stack.enter_context(tsv_writer(work / 'evaluate_inputs.tsv',
                ['dataset_id', 'branch', 'locus', 'path', 'sequence_type', 'requires_mafft',
                 'evaluation_state', 'copies', 'represented_taxa', 'tip_map', 'sequence_map', 'summary_method']))
            sequence_maps, counts = {}, Counter()
            for branch in cfg:
                (work / branch / 'cds').mkdir(parents=True)
                sequence_maps[branch] = stack.enter_context(tsv_writer(work / branch / 'sequence_map.tsv', ['record_id', 'sample']))
            examined = 0
            with groups.open() as handle:
                for line in handle:
                    if not line.strip():
                        continue
                    if ':' not in line:
                        raise PipelineError('Malformed SOG row')
                    name, identifiers = line.split(':', 1)
                    name = safe(name, 'SOG'); identifiers = identifiers.split()
                    if not identifiers:
                        raise PipelineError('Empty SOG')
                    store.mark('source', 'group', name)
                    members = []
                    for identifier in identifiers:
                        store.mark('source', 'gene', identifier)
                        members.append(store.rep(identifier))
                    units = Counter(r['sample'] for r in members)
                    examined += 1
                    for branch, spec in cfg.items():
                        reason = 'accepted'
                        if set(units) - set(spec['taxa']):
                            reason = 'outside_expected_taxa'
                        elif branch == 'single_copy' and any(n != 1 for n in units.values()):
                            reason = 'multiple_copies'
                        elif branch == 'single_copy' and set(units) != set(spec['taxa']):
                            reason = 'missing_taxa'
                        decisions.writerow(dict(branch=branch, locus=name, copies=len(members), represented_taxa=len(units), decision=reason))
                        if reason != 'accepted':
                            continue
                        records = []
                        for row in members:
                            identifier, sample = row['id'], row['sample']
                            tip = identifier if branch == 'family' else sample
                            records.append((tip, store.sequence('cds', identifier)))
                            maps.writerow(dict(branch=branch, locus=name, tip=tip, id=identifier, sample=sample,
                                taxon=row['taxon'], gene_id=row['gene_id'], transcript_id=row['transcript_id']))
                            sequence_maps[branch].writerow(dict(record_id=tip, sample=sample))
                        write_fasta(work / branch / 'cds' / (name + '.fasta'), records)
                        store.db.execute('INSERT INTO loci VALUES (?,?,?,?)', (branch, name, len(members), len(units)))
                        counts[branch] += 1
            if not examined:
                raise PipelineError('Empty SOG set')
            for branch, spec in cfg.items():
                state = 'pending' if counts[branch] >= spec['min_loci'] else 'blocked_insufficient'
                method = 'ASTRAL-Pro' if branch == 'family' else 'ASTRAL-IV/wASTRAL_if_eligible'
                statistics.append(dict(branch=branch, examined_groups=examined, exported_loci=counts[branch],
                    expected_taxa=len(spec['taxa']), min_loci=spec['min_loci'], evaluation_state=state, summary_method=method))
                for name, copies, taxa in store.db.execute('SELECT name,copies,taxa FROM loci WHERE branch=? ORDER BY rowid', (branch,)):
                    evaluation.writerow(dict(dataset_id='sog_' + branch + '_cds', branch=branch, locus=name,
                        path=str(output / branch / 'cds' / (name + '.fasta')), sequence_type='nucleotide', requires_mafft=1,
                        evaluation_state=state, copies=copies, represented_taxa=taxa, tip_map=str(output / 'gene_tip_map.tsv'),
                        sequence_map=str(output / branch / 'sequence_map.tsv'), summary_method=method))
            store.db.commit()
        write_tsv(work / 'dataset_summary.tsv', list(statistics[0]), statistics)
        atomic_json(work / 'export_provenance.json', dict(source_soi=str(source), source_soi_signature=receipt['signature'],
            source_inference=str(run_dir), source_inference_signature=inference['signature'], config=cfg,
            sequence_type='CDS', protein_use='orthology_evidence_only'))
        return dict(status='CDS_EXPORTED_PENDING_EVALUATION', datasets=statistics)

    completed = stage(output, sig, action, resume)
    print(json.dumps(completed, sort_keys=True))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--soi-run', type=Path, required=True)
    parser.add_argument('--orthofinder-run', type=Path, required=True)
    parser.add_argument('--config', type=Path, required=True)
    parser.add_argument('--output-dir', type=Path, required=True)
    parser.add_argument('--resume', action='store_true')
    args = parser.parse_args()
    export(args.soi_run, args.orthofinder_run, args.config.resolve(strict=True), args.output_dir, args.resume)


if __name__ == '__main__':
    try:
        main()
    except (ValueError, OSError) as exc:
        print(f'ERROR: {exc}', file=sys.stderr)
        sys.exit(1)
