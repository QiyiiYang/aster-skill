#!/usr/bin/env python3
"""Genome annotations / prepared RNA proteins -> complete OrthoFinder 3.2."""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
import sys
import tempfile
import time

from Bio import Phylo, __version__ as BIO_VERSION

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from workflow_io import (PipelineError, atomic_json, digest, execute, file_info,
                         output_hashes, read_tsv, sha256, stage, write_tsv)
from execution_context import allocation_id, allocation_cpus, allocation_nodes, allocation_memory_mb
from orthofinder_inputs import load_samples, location, prepare

VERSION = '3.2'


def config(path, entry):
    cfg = json.loads(path.read_text(encoding='utf-8-sig'))
    required = {'timeout', 'tie_policy'}
    extra = {'threads', 'search_threads', 'analysis_threads', 'mode', 'core_samples', 'assign_batches',
             'memory_budget_mb', 'species_tree', 'rna_inputs', 'rna_results', 'busco_assessment'}
    if not isinstance(cfg, dict) or required - set(cfg) or set(cfg) - required - extra:
        raise PipelineError('Config requires timeout/tie_policy and explicit thread settings; unknown keys rejected')
    if 'mode' in cfg:
        if cfg['mode'] not in ('full', 'core_assign') or 'threads' in cfg or not {'search_threads', 'analysis_threads'} <= set(cfg):
            raise PipelineError('mode full/core_assign requires search_threads and analysis_threads, without legacy threads')
    elif set(cfg) & {'search_threads', 'analysis_threads', 'core_samples', 'assign_batches'}:
        raise PipelineError('Explicit mode required for the new execution settings')
    for key in (('search_threads', 'analysis_threads') if 'mode' in cfg else ('threads',)):
        if type(cfg.get(key)) is not int or cfg[key] < 1:
            raise PipelineError('Positive threads required')
    if type(cfg['timeout']) not in (int, float) or not math.isfinite(cfg['timeout']) or cfg['timeout'] <= 0:
        raise PipelineError('Positive threads and finite timeout required')
    if 'memory_budget_mb' in cfg and (type(cfg['memory_budget_mb']) is not int or cfg['memory_budget_mb'] < 1):
        raise PipelineError('memory_budget_mb must be a positive confirmed allocation budget')
    if cfg.get('mode') != 'core_assign' and set(cfg) & {'core_samples', 'assign_batches'}:
        raise PipelineError('Core and batch lists belong only to core_assign')
    if cfg['tie_policy'] not in ('error', 'lexicographic'):
        raise PipelineError('tie_policy must be error or explicitly confirmed lexicographic')
    if entry == 'genome' and set(cfg) & {'rna_inputs', 'rna_results', 'busco_assessment'}:
        raise PipelineError('RNA evidence fields belong to the RNA entry')
    for key in ('rna_inputs', 'rna_results', 'busco_assessment'):
        if key in cfg:
            cfg[key] = str(location(cfg[key], path.parent))
    tree = cfg.get('species_tree', {'source': 'internal'})
    if not isinstance(tree, dict) or tree.get('source') not in ('internal', 'external'):
        raise PipelineError('species_tree.source must be internal or external')
    if tree['source'] == 'internal':
        if set(tree) != {'source'}:
            raise PipelineError('Internal tree has no external options')
    else:
        if {'source', 'path', 'rooting'} - set(tree) or set(tree) - {'source', 'path', 'rooting', 'label_map'}:
            raise PipelineError('External tree requires path and a description of confirmed rooting; optional label_map')
        if not isinstance(tree['rooting'], str) or not tree['rooting'].strip():
            raise PipelineError('Record the user-confirmed external-tree rooting')
        tree = dict(tree, path=str(location(tree['path'], path.parent)))
        if tree.get('label_map'):
            tree['label_map'] = str(location(tree['label_map'], path.parent))
    cfg['species_tree'] = tree
    return cfg


def parse_tree(path, samples, label_map=None):
    try:
        tree = Phylo.read(path, 'newick')
    except Exception as exc:
        raise PipelineError(f'Invalid single Newick species tree: {path}') from exc
    tips = tree.get_terminals()
    names = [tip.name for tip in tips]
    if any(not n for n in names) or len(set(names)) != len(names) or len(tree.root.clades) < 2:
        raise PipelineError('Species tree requires unique named tips and a non-unary root')
    if any(clade.branch_length is not None and
           (not math.isfinite(clade.branch_length) or clade.branch_length < 0) for clade in tree.find_clades()):
        raise PipelineError('Species-tree branch lengths must be finite and nonnegative')
    if label_map:
        rows = read_tsv(label_map, ('tip', 'sample'))
        mapping = {r['tip']: r['sample'] for r in rows}
        if len(mapping) != len(rows) or len({r['sample'] for r in rows}) != len(rows) or set(mapping) != set(names):
            raise PipelineError('External-tree label_map must be a bijection covering every input tip')
        for tip in tips:
            tip.name = mapping[tip.name]
    if {tip.name for tip in tips} != set(samples):
        raise PipelineError('Species-tree tips must exactly match analysis sample labels; no automatic pruning/merging/rooting')
    return tree


def result_summary(result, samples):
    table = result / 'Orthogroups/Orthogroups.tsv'
    count = 0
    with table.open(encoding='utf-8-sig', newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        if len(reader.fieldnames or []) != len(samples) + 1 or set(reader.fieldnames or []) != {'Orthogroup', *samples}:
            raise PipelineError('Final orthogroup columns do not match samples')
        for row in reader:
            if None in row or any(v is None for v in row.values()):
                raise PipelineError('Malformed final orthogroup row')
            count += 1
    if not count:
        raise PipelineError('Empty final orthogroups')
    parse_tree(result / 'Species_Tree/SpeciesTree_rooted.txt', samples)
    labels = result / 'Species_Tree/SpeciesTree_rooted_node_labels.txt'
    tree = parse_tree(labels, samples)
    nodes = []
    for clade in tree.get_nonterminals():
        name = clade.name
        if not name or not re.fullmatch(r'N[0-9]+', name):
            raise PipelineError('Missing/invalid OrthoFinder species-tree node label')
        source = table if name == 'N0' else result / 'Phylogenetic_Hierarchical_Orthogroups' / (name + '.tsv')
        nodes.append(dict(node=name, samples=','.join(t.name for t in clade.get_terminals()),
                          table=str(source.relative_to(result)), available=int(source.is_file())))
    if len({n['node'] for n in nodes}) != len(nodes) or 'N0' not in {n['node'] for n in nodes}:
        raise PipelineError('Duplicate/missing root node label in OrthoFinder result')
    return dict(orthogroups=count, nodes=nodes)


def archive_public(out):
    paths = [out / name for name in ('complete.json', 'orthofinder_results.tsv', 'available_hog_nodes.tsv') if (out / name).exists()]
    if paths:
        history = out / 'history' / str(time.time_ns())
        history.mkdir(parents=True)
        for path in paths:
            path.rename(history / path.name)


def infer(out, prepared, binary, cfg, signature, samples, resume):
    receipt_path = out / 'inference.json'
    if receipt_path.exists():
        receipt = json.loads(receipt_path.read_text())
        work = out / receipt['attempt']
        if not resume or receipt['signature'] != signature or output_hashes(work) != receipt['outputs']:
            raise PipelineError('Changed native output/checkpoint; use a new output directory')
        return work / receipt['result']
    attempts = out / 'attempts'
    attempts.mkdir(exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix='native-', dir=attempts))
    # Native paths remain stable; never rename OrthoFinder working directories.
    shutil.copytree(prepared / 'proteomes', work / 'proteomes')
    command = [binary, '-f', str(work / 'proteomes'), '-S', 'diamond',
               '-t', str(cfg['threads']), '-a', str(cfg['threads'])]
    if cfg['species_tree']['source'] == 'external':
        spec = cfg['species_tree']
        tree = parse_tree(spec['path'], samples, spec.get('label_map'))
        Phylo.write(tree, work / 'species_tree.nw', 'newick')
        command += ['-s', str(work / 'species_tree.nw')]
    try:
        execute(command, work, 'orthofinder', cfg['timeout'])
        results = list((work / 'proteomes/OrthoFinder').glob('Results_*'))
        if len(results) != 1 or not results[0].is_dir():
            raise PipelineError('Exactly one complete native Results_* directory required')
        result_summary(results[0], samples)
        atomic_json(receipt_path, dict(signature=signature, attempt=str(work.relative_to(out)),
                                      result=str(results[0].relative_to(work)), outputs=output_hashes(work)))
        return results[0]
    except BaseException as exc:
        atomic_json(work / 'failure.json', dict(error=str(exc)))
        raise


def run(args):
    if not allocation_id() and not args.allow_local:
        raise PipelineError('Run inside a verified allocation; --allow-local is for reviewed small tests')
    if allocation_nodes() != 1:
        raise PipelineError('This entry requires a single-node allocation')
    cfg_path = args.config.resolve(strict=True)
    cfg = config(cfg_path, args.entry)
    threads = [cfg[k] for k in ('threads', 'search_threads', 'analysis_threads') if k in cfg]
    if allocation_cpus() and max(threads) > allocation_cpus():
        raise PipelineError('threads exceed the allocation')
    if cfg.get('memory_budget_mb', 0) > (allocation_memory_mb() or float('inf')):
        raise PipelineError('memory_budget_mb exceeds the allocation')
    binary = Path(args.orthofinder)
    if not binary.is_absolute() or not binary.is_file() or not os.access(binary, os.X_OK):
        raise PipelineError('Provide an executable absolute OrthoFinder path from the selected runtime')
    manifest = args.manifest.resolve(strict=True)
    samples, evidence = load_samples(manifest, args.entry, cfg)
    labels = [r['sample'] for r in samples]
    if 'mode' in cfg:
        from orthofinder_native import phase_plan
        phase_plan(cfg, labels)
    elif args.stop_after or args.restart_from:
        raise PipelineError('Native stage controls require explicit mode full/core_assign')
    # Resolve ambiguity and invalid biological mappings before creating output or launching tools.
    from orthofinder_inputs import representative_inputs
    for sample in samples:
        representative_inputs(sample, cfg['tie_policy'])
    tree_evidence = {}
    if cfg['species_tree']['source'] == 'external':
        spec = cfg['species_tree']
        parse_tree(spec['path'], labels, spec.get('label_map'))
        tree_evidence = {k: file_info(spec[k]) for k in ('path', 'label_map') if spec.get(k)}
    out = args.output_dir.resolve()
    all_files = [manifest, cfg_path, binary, *[Path(f['path']) for s in samples for f in s['sources'].values()],
                 *[Path(f['path']) for f in evidence.values()], *[Path(f['path']) for f in tree_evidence.values()]]
    if any(p == out or out in p.parents for p in all_files):
        raise PipelineError('Inputs/tools/evidence must remain outside the output directory')
    version = subprocess.run([str(binary), '-v'], capture_output=True, text=True, timeout=min(30, cfg['timeout']))
    clean = re.sub(r'\x1b\[[0-?]*[ -/]*[@-~]', '', version.stdout + version.stderr)
    if version.returncode or not re.search(r'OrthoFinder\s*(?::v|version\s+)' + re.escape(VERSION) + r'(?![.\w])', clean, re.I):
        raise PipelineError(f'Expected the frozen OrthoFinder {VERSION}; got {clean.strip()}')
    source = Path(__file__).parent
    signature = dict(entry=args.entry, manifest=file_info(manifest), config=cfg, samples=samples,
                     evidence=evidence, tree_evidence=tree_evidence, executable=file_info(binary),
                     version=clean.strip(), python=sys.version, biopython=BIO_VERSION,
                     code={str(p.name): sha256(p) for p in [Path(__file__), source / 'orthofinder_inputs.py', source / 'orthofinder_native.py', source / 'orthofinder_store.py',
                          source.parent / 'workflow_io.py', source.parent / 'execution_context.py']},
                     environment={k: os.environ.get(k, '') for k in ('PATH', 'CONDA_PREFIX', 'PYTHONPATH', 'LD_LIBRARY_PATH')})
    out.mkdir(parents=True, exist_ok=True)
    lock = out / '.orthofinder.lock'
    try:
        lock.mkdir()
    except FileExistsError as exc:
        raise PipelineError('Worker lock exists; inspect the owner/process before recovery') from exc
    handlers = {}
    active = False
    def interrupted(signum, frame):
        raise PipelineError(f'Interrupted by signal {signum}')
    try:
        atomic_json(lock / 'owner.json', dict(pid=os.getpid(), allocation=allocation_id()))
        for sig in (signal.SIGTERM, signal.SIGINT):
            handlers[sig] = signal.signal(sig, interrupted)
        if (out / 'run.json').exists():
            if not args.resume or json.loads((out / 'run.json').read_text()) != signature:
                raise PipelineError('Existing run needs matching --resume; input/settings/tool changes require new output')
        else:
            if any(p != lock for p in out.iterdir()):
                raise PipelineError('Refusing ambiguous nonempty output')
            atomic_json(out / 'run.json', signature)
            atomic_json(out / 'versions.json', dict(orthofinder=VERSION, executable=str(binary), output=clean))
        active = True
        archive_public(out)
        sig = digest(signature)
        prepared = out / 'prepared'
        stage(prepared, sig, lambda work: prepare(samples, cfg['tie_policy'], work), args.resume)
        if 'mode' in cfg:
            from orthofinder_native import infer_phases
            result = infer_phases(out, prepared, str(binary), cfg, sig, labels, args.resume,
                                  args.stop_after, args.restart_from, result_summary, parse_tree)
            if result is None:
                print('ORTHOFINDER_CHECKPOINT: native stage stopped; no final HOG/evaluation manifest published')
                return
        else:
            result = infer(out, prepared, str(binary), cfg, sig, labels, args.resume)
        summary = result_summary(result, labels)
        write_tsv(out / 'available_hog_nodes.tsv', ['node', 'samples', 'table', 'available'], summary['nodes'])
        write_tsv(out / 'orthofinder_results.tsv', ['entry', 'result_dir', 'prepared_dir', 'version', 'species_tree_source', 'evaluation_state'],
                  [dict(entry=args.entry, result_dir=str(result), prepared_dir=str(prepared), version=VERSION,
                        species_tree_source=cfg['species_tree']['source'], evaluation_state='pending')])
        atomic_json(out / 'complete.json', dict(status='COMPLETE', scope='L2_OrthoFinder_inference',
                    signature=sig, samples=labels, orthogroups=summary['orthogroups'], result_dir=str(result),
                    result_relative_dir=str(result.relative_to(out)),
                    results_sha256=sha256(out / 'orthofinder_results.tsv'),
                    nodes_sha256=sha256(out / 'available_hog_nodes.tsv'), evaluation_state='pending'))
        print('ORTHOFINDER_COMPLETE: select/confirm HOG node and dataset export plan; evaluation pending')
    except BaseException as exc:
        if active:
            archive_public(out)
            atomic_json(out / ('failure-' + str(time.time_ns()) + '.json'), dict(error=str(exc)))
        raise
    finally:
        for sig, handler in handlers.items():
            signal.signal(sig, handler)
        (lock / 'owner.json').unlink(missing_ok=True)
        lock.rmdir()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--entry', choices=('genome', 'rna'), required=True)
    parser.add_argument('--manifest', type=Path, required=True)
    parser.add_argument('--config', type=Path, required=True)
    parser.add_argument('--orthofinder', required=True)
    parser.add_argument('--output-dir', type=Path, required=True)
    parser.add_argument('--resume', action='store_true')
    parser.add_argument('--stop-after', choices=('searches', 'orthogroups', 'gene_trees', 'species_tree'))
    parser.add_argument('--restart-from', choices=('searches', 'orthogroups', 'gene_trees', 'species_tree'))
    parser.add_argument('--allow-local', action='store_true')
    run(parser.parse_args())


if __name__ == '__main__':
    try:
        main()
    except (ValueError, OSError, subprocess.SubprocessError) as exc:
        print(f'ERROR: {exc}', file=sys.stderr)
        sys.exit(1)
