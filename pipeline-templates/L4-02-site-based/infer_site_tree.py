#!/usr/bin/env python3
"""Reviewed L3-03 nucleotide matrices to CASTER or PAUP* SVDquartets."""
from __future__ import annotations
import argparse
import csv
import json
from pathlib import Path
import re
import subprocess
import sys
import time

from Bio import Phylo, SeqIO

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from workflow_io import (PipelineError, atomic_json, digest, file_info,
                         output_hashes, read_tsv, sha256, stage, write_tsv)
from wga_runtime import Runtime, config_file, resolve, resources

FIELDS = {'schema_version', 'user_confirmed', 'matrix_dir', 'receipt_sha256',
          'sample_species', 'method', 'evidence', 'options', 'runtime_file',
          'tool_versions', 'version_probes', 'resources'}
EVIDENCE = {'invariant_sites', 'multiallelic_sites', 'multicopy_sites',
            'heterozygotes', 'phase', 'linkage', 'ascertainment_review'}
METHODS = {'caster-site', 'caster-pair', 'svdquartets'}


def require(test, message):
    if not test:
        raise PipelineError(message)


def positive(value):
    return type(value) is int and value > 0


def validate(cfg):
    require(cfg['user_confirmed'] is True, 'Confirm the complete analysis plan first')
    require(isinstance(cfg['method'], str) and cfg['method'] in METHODS, 'Choose a supported method')
    e = cfg['evidence']
    require(isinstance(e, dict) and set(e) == EVIDENCE
            and all(isinstance(v, str) and v.strip() for v in e.values()),
            'Document all site-retention, phase, linkage and ascertainment evidence')
    require(e['invariant_sites'] in {'retained', 'excluded', 'mixed'}, 'Resolve invariant-site retention')
    require(e['multiallelic_sites'] in {'retained', 'excluded', 'mixed'}, 'Resolve multiallelic-site retention')
    require(e['multicopy_sites'] == 'excluded', 'Single-copy evidence and multicopy exclusion are required')
    require(e['phase'] in {'haploid', 'phased', 'unphased'}, 'Resolve phase status')
    o = cfg['options']
    require(isinstance(o, dict), 'options must be an object')
    if cfg['method'].startswith('caster'):
        keys = {'seed', 'rounds', 'subsample', 'chunk', 'support'}
        keys |= {'ambiguity', 'length'} if cfg['method'] == 'caster-site' else {'objective', 'pairdist'}
        require(set(o) == keys, 'Explicit CASTER options required: '+str(sorted(keys)))
        require(all(positive(o[k]) for k in ('seed', 'rounds', 'chunk')), 'Positive seed, rounds and chunk required')
        require(type(o['subsample']) is int and o['subsample'] >= 0, 'Invalid subsample rounds')
        require(type(o['support']) is int and o['support'] in {0, 1, 2}, 'Invalid support output')
        if cfg['method'] == 'caster-site':
            require(type(o['ambiguity']) is int and o['ambiguity'] in {0, 1}, 'Choose ambiguity 0 or 1')
            require(o['length'] in {'SULength', 'CULength'}, 'Choose explicit branch-length units')
        else:
            require(e['phase'] in {'haploid', 'phased'}, 'CASTER-pair requires haploid or phased sequences')
            require(type(o['objective']) is int and o['objective'] in {1, 2, 3}, 'Invalid pair objective')
            require(type(o['pairdist']) is int and o['pairdist'] >= 0, 'Invalid pair distance')
    else:
        require(set(o) == {'seed', 'quartets', 'nquartets', 'bootstrap', 'nreps', 'ambiguity'},
                'Explicit SVDquartets options required')
        require(positive(o['seed']) and positive(o['nreps']), 'Positive seed and bootstrap replicates required')
        require(o['quartets'] in {'all', 'random'}, 'Choose all or random quartets')
        require((o['quartets'] == 'all' and o['nquartets'] is None)
                or (o['quartets'] == 'random' and positive(o['nquartets'])), 'Invalid quartet count')
        require(o['bootstrap'] in {'standard', 'multilocus'}, 'Choose site or multilocus bootstrap')
        require(o['ambiguity'] in {'missing', 'distribute'}, 'Choose ambiguity handling')


def inspect(cfg, base):
    root = resolve(cfg['matrix_dir'], base)
    receipt_path = root/'complete.json'
    require(sha256(receipt_path) == cfg['receipt_sha256'], 'Matrix receipt fingerprint differs')
    receipt = json.loads(receipt_path.read_text())
    require(receipt['outputs'] == output_hashes(root), 'L3-03 matrix release changed')
    result = receipt['result']
    require(result['status'] == 'matrix_ready' and result['kind'] in {'nt', 'cds'},
            'Use a completed L3-03 nucleotide matrix stage')
    sequences = {}
    with (root/'supermatrix.fasta').open(encoding='utf-8') as handle:
        records = list(SeqIO.parse(handle, 'fasta'))
    for record in records:
        seq = str(record.seq).upper()
        require(record.id not in sequences and seq and set(seq) <= set('ACGTRYSWKMBDHVN?-'),
                'Duplicate sample or invalid nucleotide encoding')
        require(set(seq) & set('ACGT'), 'Sample has no unambiguous nucleotide')
        sequences[record.id] = seq
    require(set(sequences) == set(result['samples']) and len(sequences) == len(result['samples'])
            and all(len(s) == result['columns'] for s in sequences.values()), 'Matrix dimensions differ from receipt')
    rows = read_tsv(root/'loci.tsv', ['locus', 'start1', 'end1', 'length', 'reference_sequence', 'start0', 'end0'])
    cursor, coords, names = 1, {}, set()
    for row in rows:
        a, b = int(row['start1']), int(row['end1'])
        require(a == cursor and b >= a and b-a+1 == int(row['length'])
                and row['locus'] not in names, 'Loci must uniquely tile the matrix without overlap')
        cursor = b+1
        names.add(row['locus'])
        if row['reference_sequence']:
            x, y = int(row['start0']), int(row['end0'])
            require(0 <= x < y, 'Invalid reference interval')
            coords.setdefault(row['reference_sequence'], []).append((x, y))
        else:
            require(not row['start0'] and not row['end0'], 'Incomplete reference coordinates')
    require(cursor-1 == result['columns'] and len(rows) == result['loci'], 'Locus dimensions differ')
    for intervals in coords.values():
        ordered = sorted(intervals)
        require(all(left[1] <= right[0] for left, right in zip(ordered, ordered[1:])),
                'Overlapping physical windows would duplicate evidence')
    mapping_path = resolve(cfg['sample_species'], base)
    mapping = {}
    for row in read_tsv(mapping_path, ['sample', 'species']):
        require(row['sample'] not in mapping and row['species']
                and not any(c in row['species'] for c in '\t\r\n'), 'Invalid or duplicate sample mapping')
        mapping[row['sample']] = row['species']
    require(set(mapping) == set(sequences) and len(set(mapping.values())) >= 4,
            'Map exactly the matrix samples to at least four species')
    require(cfg['evidence']['phase'] != 'phased'
            or not any(set(s) & set('RYSWKMBDHV') for s in sequences.values()),
            'Phased haplotype rows cannot contain unphased IUPAC genotypes')
    return root, sequences, rows, mapping, [file_info(receipt_path), file_info(mapping_path)]


def prepare(work, sequences, loci, mapping, cfg):
    sample_alias = {s: f't{i:07d}' for i, s in enumerate(sequences, 1)}
    species_alias = {s: f's{i:07d}' for i, s in enumerate(sorted(set(mapping.values())), 1)}
    write_tsv(work/'ids.tsv', ['sample', 'sample_alias', 'species', 'species_alias'],
              [dict(sample=s, sample_alias=a, species=mapping[s], species_alias=species_alias[mapping[s]])
               for s, a in sample_alias.items()])
    reverse = {a: s for s, a in species_alias.items()}
    if cfg['method'].startswith('caster'):
        folder = work/'loci'
        folder.mkdir()
        # Each FASTA is a separate locus. Never create site pairs across loci.
        paths = []
        for i, row in enumerate(loci, 1):
            path = folder/f'l{i:07d}.fa'
            a, b = int(row['start1'])-1, int(row['end1'])
            with path.open('w') as f:
                for sample, seq in sequences.items():
                    f.write('>'+sample_alias[sample]+'\n'+seq[a:b]+'\n')
            paths.append(path.relative_to(work).as_posix())
        (work/'loci.list').write_text('\n'.join(paths)+'\n')
        (work/'mapping.tsv').write_text(''.join(sample_alias[s]+'\t'+species_alias[mapping[s]]+'\n' for s in sequences))
        o = cfg['options']
        args = ['-f', 'list', '-i', str(work/'loci.list'), '-a', str(work/'mapping.tsv'),
                '-o', str(work/'inferred.nwk'), '-t', str(cfg['resources']['cpus']),
                '--seed', str(o['seed']), '-r', str(o['rounds']), '-s', str(o['subsample']),
                '--chunk', str(o['chunk']), '-u', str(o['support'])]
        for key in (('ambiguity', 'length') if cfg['method'] == 'caster-site' else ('objective', 'pairdist')):
            args += ['--'+key, str(o[key])]
        return args, reverse, [('inferred.nwk', 'newick', 'species_tree.nwk')]
    o = cfg['options']
    text = ['#NEXUS', 'begin data;', f'dimensions ntax={len(sequences)} nchar={len(next(iter(sequences.values())))};',
            'format datatype=dna missing=? gap=-;', 'matrix']
    text += [sample_alias[s]+' '+seq.replace('N', '?') for s, seq in sequences.items()]
    text += [';', 'end;', 'begin sets;']
    groups = []
    for species, alias in species_alias.items():
        groups.append(alias+': '+ ' '.join(sample_alias[s] for s in sequences if mapping[s] == species))
    text += ['taxpartition species = '+', '.join(groups)+';',
             'charpartition loci = '+', '.join(f'l{i}: {r["start1"]}-{r["end1"]}' for i, r in enumerate(loci, 1))+';', 'end;',
             'begin paup;', 'set autoclose=yes warnreset=no;',
             f'svdq taxpartition=species evalQuartets={o["quartets"]} preferAllQ=no '
             + (f'nquartets={o["nquartets"]} ' if o['quartets'] == 'random' else '')
             + f'seed={o["seed"]} nthreads={cfg["resources"]["cpus"]} ambigs={o["ambiguity"]} bootstrap=no;',
             'savetrees file=inferred.nex format=nexus replace=yes;',
             f'svdq bootstrap={o["bootstrap"]} loci=loci nreps={o["nreps"]} seed={o["seed"]} treefile=bootstrap.nex replace=yes;',
             'savetrees file=consensus.nex format=nexus replace=yes;', 'quit;', 'end;']
    (work/'analysis.nex').write_text('\n'.join(text)+'\n')
    return ['-n', str(work/'analysis.nex')], reverse, [('inferred.nex', 'nexus', 'species_tree.nwk'),
                                                        ('consensus.nex', 'nexus', 'bootstrap_consensus.nwk')]


def normalize(path, fmt, dest, reverse):
    trees = list(Phylo.parse(path, fmt))
    require(len(trees) == 1, 'Expected one inferred/consensus tree')
    tree = trees[0]
    tips = tree.get_terminals()
    require(len(tips) == len(reverse) and {t.name for t in tips} == set(reverse), 'Output species tips differ')
    for tip in tips:
        tip.name = reverse[tip.name]
    Phylo.write(tree, dest, 'newick')


def infer(cfg, base, output, resume=False, allow_local=False):
    validate(cfg)
    resources(cfg['resources'], output, allow_local)
    root, sequences, loci, mapping, inputs = inspect(cfg, base)
    tool = 'paup' if cfg['method'] == 'svdquartets' else cfg['method']
    runtime = Runtime(resolve(cfg['runtime_file'], base), cfg['tool_versions'], cfg['version_probes'], cfg['resources']['timeout_seconds'])
    inputs += runtime.track()+[file_info(Path(__file__))]
    inputs += [file_info(Path(__file__).resolve().parents[1]/p) for p in ('workflow_io.py', 'wga_runtime.py', 'execution_context.py')]
    signature = digest(dict(config=cfg, inputs=inputs))

    def action(work):
        started = time.monotonic()
        with runtime:
            runtime.preflight(work, [tool])
            args, reverse, outputs = prepare(work, sequences, loci, mapping, cfg)
            remaining = cfg['resources']['timeout_seconds']-(time.monotonic()-started)
            require(remaining > 0, 'Total inference timeout exceeded')
            runtime.launch([runtime.tool(tool), *args], work, 'inference', timeout=remaining)
            if tool == 'paup':
                log = (work/'inference.log').read_text(errors='replace')
                require(not re.search(r'(?im)^\s*(?:Error\b|ERROR\b|Unrecognized\b)', log), 'PAUP reported a command error')
                boots = list(Phylo.parse(work/'bootstrap.nex', 'nexus'))
                require(len(boots) == cfg['options']['nreps'], 'Incomplete SVDquartets bootstrap')
                require(all({t.name for t in b.get_terminals()} == set(reverse) for b in boots), 'Bootstrap species differ')
            for name, fmt, dest in outputs:
                normalize(work/name, fmt, work/dest, reverse)
            require([file_info(Path(i['path'])) for i in inputs] == inputs, 'Input or runtime changed during inference')
            require(json.loads((root/'complete.json').read_text())['outputs'] == output_hashes(root), 'Matrix changed during inference')
        result = dict(status='complete', method=cfg['method'], species=len(reverse), samples=len(sequences),
                      loci=len(loci), columns=len(next(iter(sequences.values()))), final_tree='species_tree.nwk',
                      support=('local_bootstrap' if cfg['options'].get('support', 0) else 'none') if tool != 'paup' else 'bootstrap_consensus.nwk',
                      evidence=cfg['evidence'], elapsed_seconds=time.monotonic()-started)
        atomic_json(work/'summary.json', result)
        return result
    return stage(output, signature, action, resume)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--config', type=Path, required=True)
    p.add_argument('--output-dir', type=Path, required=True)
    p.add_argument('--resume', action='store_true')
    p.add_argument('--allow-local', action='store_true')
    a = p.parse_args()
    try:
        print(json.dumps(infer(config_file(a.config, FIELDS), a.config.resolve().parent,
                               a.output_dir.resolve(), a.resume, a.allow_local)))
        return 0
    except (PipelineError, OSError, ValueError, KeyError, TypeError, subprocess.SubprocessError) as exc:
        print('ERROR: '+str(exc), file=sys.stderr)
        return 1


if __name__ == '__main__':
    raise SystemExit(main())
