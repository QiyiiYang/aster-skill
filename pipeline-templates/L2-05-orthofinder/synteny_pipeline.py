#!/usr/bin/env python3
"""Explicit WGDI pairs -> SOI OI filtering -> resource-bounded MCL SOGs."""
import argparse
import json
import math
import os
from pathlib import Path
import re
import signal
import subprocess
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from workflow_io import (PipelineError, atomic_json, digest, execute, file_info,
                         output_hashes, read_tsv, sha256, stage, write_tsv)
from execution_context import allocation_id, allocation_cpus, allocation_nodes
from orthofinder_inputs import sequences
from synteny_io import (blocks, normalized, orthology_files, orthology_pairs,
                        parse_groups, prepare, samples)


BASE = {'threads', 'timeout', 'tools', 'expected_versions'}
WGDI = {'pairs', 'coordinate_subset_policy', 'blast_evalue', 'blast_max_targets', 'blast_max_hsps',
        'wgdi_score', 'wgdi_grading', 'wgdi_mg', 'wgdi_repeat_number', 'wgdi_multiple', 'wgdi_comparison', 'wgdi_pvalue'}
SOI = {'wgdi_run', 'orthofinder_results', 'oi_cutoff', 'oi_upper', 'min_block_pairs',
       'include_inparalogs', 'cluster_inflation', 'cluster_same_species'}


def positive(value, label, integer=False, zero=False):
    if type(value) not in ((int,) if integer else (int, float)) or not math.isfinite(value) or value < 0 or (not zero and value == 0):
        raise PipelineError(f'{label} must be a finite {"nonnegative" if zero else "positive"} number')


def load_config(path, mode):
    cfg = json.loads(path.read_text(encoding='utf-8-sig'))
    required = BASE | (WGDI if mode == 'wgdi' else SOI)
    if not isinstance(cfg, dict) or set(cfg) != required:
        raise PipelineError(f'{mode} config requires exactly {sorted(required)}; confirm missing choices')
    positive(cfg['threads'], 'threads', integer=True); positive(cfg['timeout'], 'timeout')
    needed = {'wgdi', 'blastp', 'makeblastdb'} if mode == 'wgdi' else {'soi', 'mcl'}
    if not isinstance(cfg['tools'], dict) or set(cfg['tools']) != needed or not isinstance(cfg['expected_versions'], dict) or set(cfg['expected_versions']) != needed:
        raise PipelineError('Bind every required tool to an absolute executable and its audited expected version')
    for key, value in cfg['tools'].items():
        p = Path(value)
        if not p.is_absolute() or not p.is_file() or not os.access(p, os.X_OK):
            raise PipelineError(f'Absolute executable required for {key}')
        expected = cfg['expected_versions'][key]
        if not isinstance(expected, str) or not re.fullmatch(r'[A-Za-z0-9_.+-]+', expected):
            raise PipelineError('Explicit safe expected version string required')
    if mode == 'wgdi':
        if cfg['coordinate_subset_policy'] not in ('exact', 'protein_matched'):
            raise PipelineError('Choose coordinate_subset_policy exact or explicitly protein_matched')
        if not isinstance(cfg['pairs'], list) or not cfg['pairs'] or any(not isinstance(p, list) or len(p) != 2 or any(not isinstance(s, str) for s in p) for p in cfg['pairs']):
            raise PipelineError('Explicit ordered sample pairs required; self comparisons are never inferred')
        if len({tuple(p) for p in cfg['pairs']}) != len(cfg['pairs']):
            raise PipelineError('Duplicate comparison pair')
        if cfg['wgdi_comparison'] not in ('genomes', 'chromosomes'):
            raise PipelineError('WGDI comparison must be genomes or chromosomes')
        for key in ('blast_evalue',):
            positive(cfg[key], key)
        positive(cfg['wgdi_pvalue'], 'wgdi_pvalue', zero=True)
        if cfg['wgdi_pvalue'] > 1: raise PipelineError('WGDI pvalue must be between 0 and 1')
        for key in ('blast_max_targets', 'blast_max_hsps', 'wgdi_repeat_number', 'wgdi_multiple', 'wgdi_score'):
            positive(cfg[key], key, integer=True)
        for key, length in (('wgdi_grading', 3), ('wgdi_mg', 2)):
            if not isinstance(cfg[key], list) or len(cfg[key]) != length:
                raise PipelineError(f'{key} requires {length} numbers')
            for v in cfg[key]: positive(v, key, integer=True)
    else:
        for key in ('wgdi_run', 'orthofinder_results'):
            p = Path(cfg[key]); cfg[key] = str((p if p.is_absolute() else path.parent / p).resolve(strict=True))
        positive(cfg['oi_cutoff'], 'oi_cutoff', zero=True); positive(cfg['oi_upper'], 'oi_upper')
        if not 0 <= cfg['oi_cutoff'] < cfg['oi_upper'] <= 1:
            raise PipelineError('OI range requires 0 <= lower < upper <= 1')
        positive(cfg['min_block_pairs'], 'min_block_pairs', integer=True, zero=True)
        positive(cfg['cluster_inflation'], 'cluster_inflation')
        if cfg['cluster_inflation'] <= 1:
            raise PipelineError('MCL inflation must be > 1')
        if type(cfg['include_inparalogs']) is not bool or type(cfg['cluster_same_species']) is not bool:
            raise PipelineError('Explicit include_inparalogs/cluster_same_species booleans required')
    return cfg


def tool_versions(cfg, probes=None):
    result = {}
    for key, executable in cfg['tools'].items():
        flag = '-version' if key in ('blastp', 'makeblastdb') else '--version'
        p = subprocess.run([executable, flag], capture_output=True, text=True, timeout=min(cfg['timeout'], 30))
        output = re.sub(r'\x1b\[[0-?]*[ -/]*[@-~]', '', p.stdout + p.stderr)
        expected = cfg['expected_versions'][key]
        if p.returncode or not re.search(r'(?<![\w.])' + re.escape(expected) + r'(?![\w.])', output):
            raise PipelineError(f'{key} version mismatch: expected {expected}, got {output.strip()}')
        # Optional-module warnings may contain timestamps. Keep them as evidence,
        # but fingerprint executable identity + matched version, not volatile logs.
        result[key] = dict(executable=file_info(executable), version=expected)
        if probes is not None:
            probes[key] = dict(command=[executable, flag], returncode=p.returncode, stdout=p.stdout, stderr=p.stderr)
    return result


def wgdi_run(root):
    receipt = json.loads((root / 'complete.json').read_text())
    if receipt.get('scope') != 'WGDI_pairs' or receipt.get('state') != 'COMPLETE':
        raise PipelineError('A completed new WGDI pair run is required')
    if digest(json.loads((root / 'run.json').read_text())) != receipt['signature']:
        raise PipelineError('Changed WGDI provenance')
    if sha256(root / 'pair_results.tsv') != receipt['manifest_sha256']:
        raise PipelineError('Changed WGDI pair manifest')
    for name in receipt['stages']:
        folder = root / name
        r = json.loads((folder / 'complete.json').read_text())
        if r['signature'] != receipt['signature'] or r['outputs'] != output_hashes(folder):
            raise PipelineError(f'Changed WGDI stage: {name}')
    return receipt, read_tsv(root / 'pair_results.tsv', ('left', 'right', 'relative_file', 'blocks', 'status'))


def run_wgdi(out, items, cfg, sig, resume):
    prepared = out / 'prepared'
    stage(prepared, sig, lambda w: prepare(items, cfg['coordinate_subset_policy'], w), resume)
    by_name = {r['sample']: r for r in items}
    genes = set().union(*(set(sequences(prepared / (s + '.fa'), protein=True)) for s in by_name))
    stages = ['prepared']
    # Build each selected subject database once, independent of pair count.
    for subject in sorted({p[1] for p in cfg['pairs']}):
        def action(work):
            execute([cfg['tools']['makeblastdb'], '-in', str(prepared / (subject + '.fa')),
                     '-dbtype', 'prot', '-out', 'proteins'], work, 'makeblastdb', cfg['timeout'])
            if not any(p.stat().st_size for p in work.glob('proteins.*')):
                raise PipelineError('makeblastdb returned no database files')
            return dict(subject=subject)
        name = 'databases/' + subject
        stage(out / name, sig, action, resume); stages.append(name)
    results = []
    for index, (left, right) in enumerate(cfg['pairs'], 1):
        name = 'pairs/pair' + str(index).zfill(4)
        def action(work):
            execute([cfg['tools']['blastp'], '-query', str(prepared / (left + '.fa')),
                '-db', str(out / 'databases' / right / 'proteins'), '-outfmt', '6',
                '-evalue', str(cfg['blast_evalue']), '-max_target_seqs', str(cfg['blast_max_targets']),
                '-max_hsps', str(cfg['blast_max_hsps']), '-num_threads', str(cfg['threads']), '-out', 'hits.tsv'],
                work, 'blastp', cfg['timeout'])
            blast = work / 'hits.tsv'
            if not blast.is_file(): raise PipelineError('BLASTP did not create its output')
            if not blast.stat().st_size:
                (work / 'blocks.collinearity').write_text('')
                return dict(blocks=0, status='no_hits')
            for line in blast.read_text().splitlines():
                row = line.split('\t')
                if len(row) != 12 or row[0] not in genes or row[1] not in genes or not row[0].startswith(left + '|') or not row[1].startswith(right + '|'):
                    raise PipelineError('Invalid BLAST output IDs/columns')
                if not all(math.isfinite(float(v)) for v in row[2:]):
                    raise PipelineError('Nonfinite BLAST output')
            values = dict(gff1=str(prepared / (left + '.gff')), gff2=str(prepared / (right + '.gff')),
                lens1=str(prepared / (left + '.lens')), lens2=str(prepared / (right + '.lens')),
                blast='hits.tsv', blast_reverse='false', comparison=cfg['wgdi_comparison'], multiple=cfg['wgdi_multiple'],
                process=cfg['threads'], evalue=cfg['blast_evalue'], score=cfg['wgdi_score'],
                grading=','.join(map(str, cfg['wgdi_grading'])), mg=','.join(map(str, cfg['wgdi_mg'])),
                pvalue=cfg['wgdi_pvalue'], repeat_number=cfg['wgdi_repeat_number'],
                positon='order', savefile='blocks.collinearity')
            (work / 'wgdi.conf').write_text('[collinearity]\n' + ''.join(f'{k} = {v}\n' for k, v in values.items()))
            execute([cfg['tools']['wgdi'], '-icl', 'wgdi.conf'], work, 'wgdi', cfg['timeout'])
            path = work / 'blocks.collinearity'
            if not path.is_file(): raise PipelineError('WGDI returned success without its output')
            count = sum(1 for _ in blocks(path, genes))
            return dict(blocks=count, status='blocks' if count else 'no_blocks')
        result = stage(out / name, sig, action, resume); stages.append(name)
        results.append(dict(left=left, right=right, relative_file=name + '/blocks.collinearity', **result))
    write_tsv(out / 'pair_results.tsv', ['left', 'right', 'relative_file', 'blocks', 'status'], results)
    return dict(scope='WGDI_pairs', stages=stages, manifest_sha256=sha256(out / 'pair_results.tsv'),
                comparisons=len(results), total_blocks=sum(r['blocks'] for r in results))


def run_soi(out, cfg, sig, resume):
    source = Path(cfg['wgdi_run']); receipt, pairs = wgdi_run(source)
    proteins = {}
    for path in sorted((source / 'prepared').glob('*.fa')):
        proteins.update(sequences(path, protein=True))
    evidence = out / 'orthology'
    stage(evidence, sig, lambda w: orthology_pairs(Path(cfg['orthofinder_results']), proteins, w, cfg['include_inparalogs']), resume)
    paths = [source / r['relative_file'] for r in pairs if int(r['blocks']) > 0]
    if not paths:
        raise PipelineError('No WGDI blocks; review inputs/assembly/parameters without automatically relaxing them')
    def filter_action(work):
        execute([cfg['tools']['soi'], 'filter', '-s', *map(str, paths), '-o', str(evidence / 'orthology.pairs.tsv'),
                 '-c', str(cfg['oi_cutoff']), '-u', str(cfg['oi_upper']), '-n', str(cfg['min_block_pairs'])],
                work, 'soi-filter', cfg['timeout'], stdout_path=work / 'orthologous.collinearity')
        count = sum(1 for _ in blocks(work / 'orthologous.collinearity', proteins))
        if not count: raise PipelineError('No blocks retained by the confirmed OI settings; pause rather than relax')
        return dict(input_blocks=sum(int(r['blocks']) for r in pairs), retained_blocks=count,
                    boundary='lower < OI <= upper')
    stats = stage(out / 'filtered', sig, filter_action, resume)
    def cluster_action(work):
        edges = set()
        for _, rows in blocks(out / 'filtered/orthologous.collinearity', proteins):
            for row in rows:
                left, right = row[0], row[2]
                if left != right and (cfg['cluster_same_species'] or left.split('|')[0] != right.split('|')[0]):
                    edges.add(tuple(sorted((left, right))))
        if not edges: raise PipelineError('No graph edges remain under the confirmed same-species policy')
        with (work / 'synteny.network.tsv').open('w') as handle:
            for edge in sorted(edges): handle.write('\t'.join(edge) + '\n')
        # Same unweighted syntenic graph + MCL algorithm as soi cluster. Run MCL
        # explicitly to avoid upstream's fixed 10 threads / unchecked shell pipes.
        execute([cfg['tools']['mcl'], 'synteny.network.tsv', '--abc', '-I', str(cfg['cluster_inflation']),
                 '-te', str(cfg['threads']), '-o', 'clusters.raw.tsv'], work, 'mcl', cfg['timeout'])
        seen = set(); groups = []
        for line in (work / 'clusters.raw.tsv').read_text().splitlines():
            genes = sorted(line.split())
            if not genes or len(set(genes)) != len(genes) or set(genes) & seen or set(genes) - set(proteins):
                raise PipelineError('Invalid MCL membership')
            seen.update(genes); groups.append(genes)
        if seen != set().union(*map(set, edges)):
            raise PipelineError('MCL output does not cover the graph genes exactly')
        with (work / 'syntenic_orthogroups.mcl').open('w') as handle:
            for i, genes in enumerate(sorted(groups), 1): handle.write(f'SOG{i}: ' + ' '.join(genes) + '\n')
        return dict(edges=len(edges), sogs=len(groups), clustering='unweighted_syntenic_graph_MCL',
                    singleton_groups=sum(len(g) == 1 for g in groups))
    clustered = stage(out / 'clustered', sig, cluster_action, resume)
    write_tsv(out / 'sog_results.tsv', ['relative_groups', 'wgdi_run', 'orthofinder_results', 'evaluation_state', 'blocks', 'sogs'],
              [dict(relative_groups='clustered/syntenic_orthogroups.mcl', wgdi_run=str(source),
                    orthofinder_results=cfg['orthofinder_results'], evaluation_state='pending',
                    blocks=stats['retained_blocks'], sogs=clustered['sogs'])])
    atomic_json(out / 'filter_summary.json', dict(**stats, **clustered, config=cfg))
    return dict(scope='SOI_syntenic_groups', stages=['orthology', 'filtered', 'clustered'], wgdi_signature=receipt['signature'],
                manifest_sha256=sha256(out / 'sog_results.tsv'), **stats, **clustered)


def run(args):
    if not allocation_id() and not args.allow_local:
        raise PipelineError('Use a verified allocation; --allow-local is for reviewed small tests')
    if allocation_nodes() != 1: raise PipelineError('Single-node allocation required')
    cfg = load_config(args.config.resolve(strict=True), args.mode)
    if allocation_cpus() and cfg['threads'] > allocation_cpus(): raise PipelineError('threads exceed allocation')
    inputs = []
    items = None
    if args.mode == 'wgdi':
        if args.manifest is None: raise PipelineError('WGDI requires --manifest')
        manifest = args.manifest.resolve(strict=True); items = samples(manifest)
        if any(set(pair) - {r['sample'] for r in items} for pair in cfg['pairs']): raise PipelineError('Unknown comparison sample')
        for item in items: normalized(item, cfg['coordinate_subset_policy'])
        inputs = [file_info(manifest), *[v for s in items for v in s['files'].values()]]
    else:
        if args.manifest is not None: raise PipelineError('SOI consumes the explicit WGDI run from config')
        source = Path(cfg['wgdi_run']); wgdi_run(source)
        original, _ = wgdi_run(source)
        paths = [source / name for name in ('complete.json', 'run.json', 'pair_results.tsv')]
        paths += [p for name in original['stages'] for p in (source / name).rglob('*') if p.is_file()]
        inputs = [dict(path=str(p.resolve()), size=p.stat().st_size, sha256=sha256(p)) for p in paths]
        result = Path(cfg['orthofinder_results'])
        needed = [result / n for n in ('Orthogroups/Orthogroups.tsv', 'Species_Tree/SpeciesTree_rooted.txt', 'WorkingDirectory/SequenceIDs.txt')]
        needed += list((result / 'WorkingDirectory').glob('Species*.fa')) + orthology_files(result)
        inputs += [file_info(p) for p in needed]
    out = args.output_dir.resolve()
    if any(Path(v['path']) == out or out in Path(v['path']).parents for v in inputs):
        raise PipelineError('Inputs must be outside output')
    probes = {}; versions = tool_versions(cfg, probes)
    code = Path(__file__).parent
    signature = dict(mode=args.mode, config=cfg, inputs=inputs, tools=versions, python=sys.version,
        context={k: os.environ.get(k, '') for k in ('PATH', 'CONDA_PREFIX', 'PYTHONPATH', 'LD_LIBRARY_PATH')},
        code={str(p): sha256(p) for p in [Path(__file__), code / 'synteny_io.py', code / 'orthofinder_inputs.py',
              code.parent / 'workflow_io.py', code.parent / 'execution_context.py']})
    out.mkdir(parents=True, exist_ok=True); lock = out / '.synteny.lock'
    try: lock.mkdir()
    except FileExistsError as exc: raise PipelineError('Worker lock exists; inspect owner/process before recovery') from exc
    handlers = {}; active = False
    def interrupted(signum, frame): raise PipelineError(f'Interrupted by signal {signum}')
    def archive():
        published = [out / n for n in ('complete.json', 'pair_results.tsv', 'sog_results.tsv', 'filter_summary.json') if (out / n).exists()]
        if published:
            history = out / 'history' / str(time.time_ns()); history.mkdir(parents=True)
            for p in published: p.rename(history / p.name)
    try:
        atomic_json(lock / 'owner.json', dict(pid=os.getpid(), allocation=allocation_id()))
        for sig in (signal.SIGTERM, signal.SIGINT): handlers[sig] = signal.signal(sig, interrupted)
        if (out / 'run.json').exists():
            if not args.resume or json.loads((out / 'run.json').read_text()) != signature:
                raise PipelineError('Existing run needs identical --resume; changes require a new output')
        else:
            if any(p != lock for p in out.iterdir()): raise PipelineError('Refusing nonempty output')
            atomic_json(out / 'run.json', signature); atomic_json(out / 'versions.json', versions)
        active = True; archive(); sig = digest(signature)
        (out / 'version-probes').mkdir(exist_ok=True)
        atomic_json(out / 'version-probes' / (str(time.time_ns()) + '.json'), probes)
        result = run_wgdi(out, items, cfg, sig, args.resume) if args.mode == 'wgdi' else run_soi(out, cfg, sig, args.resume)
        atomic_json(out / 'complete.json', dict(state='COMPLETE', signature=sig, evaluation_state='pending', **result))
        print(args.mode.upper() + '_COMPLETE: raw evidence/groups, suitability evaluation pending')
    except BaseException as exc:
        if active:
            archive(); atomic_json(out / ('failure-' + str(time.time_ns()) + '.json'), dict(error=str(exc)))
        raise
    finally:
        for sig, handler in handlers.items(): signal.signal(sig, handler)
        (lock / 'owner.json').unlink(missing_ok=True); lock.rmdir()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mode', choices=('wgdi', 'soi'), required=True)
    parser.add_argument('--manifest', type=Path)
    parser.add_argument('--config', type=Path, required=True)
    parser.add_argument('--output-dir', type=Path, required=True)
    parser.add_argument('--resume', action='store_true'); parser.add_argument('--allow-local', action='store_true')
    run(parser.parse_args())


if __name__ == '__main__':
    try: main()
    except (ValueError, OSError, subprocess.SubprocessError) as exc:
        print(f'ERROR: {exc}', file=sys.stderr); sys.exit(1)
