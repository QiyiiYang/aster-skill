#!/usr/bin/env python3
"""Report-only nucleotide alignment statistics; never filter or publish tree readiness."""
from __future__ import annotations

import argparse
from collections import Counter
from contextlib import ExitStack
import csv
import gzip
import json
import math
from pathlib import Path
import re
import statistics
import subprocess
import sys

from Bio import SeqIO, __version__ as BIO_VERSION

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from workflow_io import PipelineError, atomic_json, digest, execute, file_info, read_tsv, stage
from execution_context import allocation_cpus, allocation_id, allocation_nodes

BASES = 'ACGT'
AMBIGUOUS = frozenset('RYSWKMBDHV')
UNKNOWN = frozenset('N?X')
ALLOWED = frozenset(BASES + '-') | AMBIGUOUS | UNKNOWN


def label(value):
    if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', value) or value in ('.', '..'):
        raise PipelineError(f'Unsafe/empty dataset or locus ID: {value}')
    return value


def resolve(value, base):
    path = Path(value)
    if not value.strip(): raise PipelineError('Empty input path')
    return (path if path.is_absolute() else base / path).resolve(strict=True)


def ratio(n, d):
    return n / d if d else None


def distribution(values):
    values = [x for x in values if x is not None]
    return dict(n=len(values), min=min(values) if values else None,
                median=statistics.median(values) if values else None,
                max=max(values) if values else None,
                mean=statistics.fmean(values) if values else None)


def longest_run(sequence, chars):
    current = longest = 0
    for char in sequence:
        current = current + 1 if char in chars else 0
        longest = max(longest, current)
    return longest


def sequence_stats(sequence):
    counts = Counter(sequence)
    length = len(sequence); acgt = sum(counts[b] for b in BASES)
    gap = counts['-']; unknown = sum(counts[b] for b in UNKNOWN)
    ambiguity = sum(counts[b] for b in AMBIGUOUS)
    return dict(alignment_span=length, acgt_bases=acgt, acgt_fraction=ratio(acgt, length),
                gap_bases=gap, gap_fraction=ratio(gap, length), n_bases=counts['N'],
                question_bases=counts['?'], x_bases=counts['X'], unknown_bases=unknown,
                unknown_fraction=ratio(unknown, length), iupac_bases=ambiguity,
                iupac_fraction=ratio(ambiguity, length),
                gap_unknown_fraction=ratio(gap + unknown, length),
                unresolved_fraction=ratio(length - acgt, length),
                longest_gap_unknown_run=longest_run(sequence, UNKNOWN | {'-'}),
                longest_unresolved_run=longest_run(sequence, ALLOWED - set(BASES)),
                gc_fraction=ratio(counts['G'] + counts['C'], acgt),
                **{'count_' + b: counts[b] for b in BASES},
                **{'freq_' + b: ratio(counts[b], acgt) for b in BASES})


def alignment(path, kind):
    with path.open(encoding='utf-8-sig') as handle:
        if not next((line for line in handle if line.strip()), '').startswith('>'):
            raise PipelineError(f'FASTA header required: {path}')
    with path.open(encoding='utf-8-sig') as handle:
        records = list(SeqIO.parse(handle, 'fasta'))
    ids = [r.id for r in records]
    if not records or len(ids) != len(set(ids)):
        raise PipelineError(f'Empty alignment or duplicate record IDs: {path}')
    sequences = [str(r.seq).upper() for r in records]
    if len({len(s) for s in sequences}) != 1 or not sequences[0]:
        raise PipelineError(f'Nonempty equal-length alignment required: {path}')
    for identifier, sequence in zip(ids, sequences):
        if set(sequence) - ALLOWED:
            raise PipelineError(f'Invalid nucleotide alphabet: {identifier}: {path}')
        if kind == 'cds' and (len(sequence) % 3 or any('-' in sequence[i:i+3] and sequence[i:i+3] != '---'
                                                    for i in range(0, len(sequence), 3))):
            raise PipelineError(f'CDS requires triplet columns/gaps: {identifier}: {path}')
    return ids, sequences


def column_coordinates(path, width):
    """BED rows concatenate original columns; never relabel or trim them."""
    if path is None: return None
    coordinates = []
    with path.open(encoding='utf-8-sig') as handle:
        for line in handle:
            if not line.strip() or line.startswith('#'): continue
            fields = line.rstrip().split('\t')
            if len(fields) != 3: raise PipelineError('Column BED requires chrom/start/end, no header')
            chrom, start, end = fields[0], int(fields[1]), int(fields[2])
            if not chrom or start < 0 or end <= start or end - start > width - len(coordinates):
                raise PipelineError('Column BED interval/length mismatch')
            coordinates.extend((chrom, i, i + 1) for i in range(start, end))
    if len(coordinates) != width or len(set(coordinates)) != width:
        raise PipelineError('Column BED must map every alignment column exactly once')
    return coordinates


def load_inputs(args):
    files = {}; entries = []; cohorts = {}; maps = {}
    def track(path):
        path = Path(path).resolve(strict=True)
        if str(path) not in files: files[str(path)] = file_info(path)
        return path
    listing = track(args.loci or args.evaluate_inputs)
    rows = read_tsv(listing, ['dataset_id', 'locus', 'path', 'sequence_kind'] if args.loci else
                    ['sequence_type', 'requires_mafft', 'evaluation_state', 'sequence_map', 'sample_map', 'alignment_state'])
    if args.loci and (args.samples is None or args.sequence_map is None):
        raise PipelineError('Direct manifests require explicit --samples and --sequence-map')
    if args.evaluate_inputs and (args.samples is not None or args.sequence_map is not None):
        raise PipelineError('Typed handoff supplies sample/sequence maps; do not override')
    for row in rows:
        if args.evaluate_inputs:
            if row['sequence_type'] != 'nucleotide' or row['requires_mafft'] != '0' or row['evaluation_state'] != 'pending':
                raise PipelineError('Require aligned, nucleotide, pending evaluation handoff')
            if row['alignment_state'] not in ('aligned', 'protein_guided_codon_aligned', 'reference_coordinate_unfiltered', 'reference_coordinate_masked', 'reference_coordinate_trimmed'):
                raise PipelineError('Unknown/unaligned input state')
        sample_path = track(args.samples if args.loci else resolve(row['sample_map'], listing.parent))
        map_path = track(args.sequence_map if args.loci else resolve(row['sequence_map'], listing.parent))
        key = (sample_path, map_path)
        if key not in maps:
            samples = [r['sample'] for r in read_tsv(sample_path, ['sample'])]
            if any(not s.strip() for s in samples) or len(set(samples)) != len(samples):
                raise PipelineError('Explicit unique nonempty sample cohort required')
            mapping = {}
            for r in read_tsv(map_path, ['record_id', 'sample']):
                mk = (r.get('dataset_id', ''), r.get('locus', ''), r['record_id'])
                if not r['record_id'] or r['sample'] not in samples or mk in mapping:
                    raise PipelineError('Duplicate/unknown sequence-to-sample mapping')
                mapping[mk] = r['sample']
            maps[key] = (samples, mapping)
        samples, mapping = maps[key]
        if args.loci or row.get('path'):
            expanded = [(row['dataset_id'], row['locus'], resolve(row['path'], listing.parent),
                         row['sequence_kind'] if args.loci else ('cds' if row['alignment_state'] == 'protein_guided_codon_aligned' else 'nt'),
                         resolve(row['column_map'], listing.parent) if row.get('column_map') else None)]
        else:
            if row['alignment_state'] != 'reference_coordinate_unfiltered':
                raise PipelineError('Only reference-window groups may use a window manifest')
            window_manifest = track(resolve(row['window_manifest'], listing.parent))
            folder = resolve(row['fasta_dir'], listing.parent)
            size = int(row['window_size']); dataset = row.get('dataset_id') or f'w{size}'
            windows = [r for r in read_tsv(window_manifest, ['window', 'size', 'alignment_file', 'column_map']) if int(r['size']) == size]
            if not windows or len(windows) != int(row['windows']): raise PipelineError('Window-group size/count mismatch')
            expanded = [(dataset, r['window'], resolve(r['alignment_file'], window_manifest.parent), 'nt',
                         resolve(r['column_map'], window_manifest.parent)) for r in windows]
            if any(p.parent != folder for _, _, p, _, _ in expanded):
                raise PipelineError('Window group paths disagree with fasta_dir')
        for dataset, locus, path, kind, bed in expanded:
            label(dataset); label(locus)
            if kind not in ('nt', 'cds'): raise PipelineError('Explicit nt/cds sequence kind required')
            if args.evaluate_inputs and row['alignment_state'] in ('reference_coordinate_unfiltered','reference_coordinate_masked','reference_coordinate_trimmed') and bed is None:
                raise PipelineError('Reference-aligned windows require column maps')
            if dataset in cohorts and cohorts[dataset] != samples: raise PipelineError('Dataset cohort changed across loci')
            cohorts[dataset] = samples
            track(path)
            if bed is not None: track(bed)
            entries.append(dict(dataset_id=dataset, locus=locus, path=path, sequence_kind=kind,
                                column_map=bed, samples=samples, mapping=mapping))
    keys = [(e['dataset_id'], e['locus']) for e in entries]
    if len(set(keys)) != len(keys): raise PipelineError('Duplicate dataset/locus')
    return sorted(entries, key=lambda e: (e['dataset_id'], e['locus'])), list(files.values())


def sample_ids(entry, ids):
    result = []
    for identifier in ids:
        possible = {entry['mapping'][key] for key in (
            (entry['dataset_id'], entry['locus'], identifier), ('', entry['locus'], identifier),
            (entry['dataset_id'], '', identifier), ('', '', identifier)) if key in entry['mapping']}
        if len(possible) != 1: raise PipelineError(f'Missing/conflicting sample mapping: {identifier}')
        result.append(possible.pop())
    return result


def summarize(entry, ids, sequences, samples, coordinates, sequence_writer, site_writer, sample_writer, pair_writer, pairwise):
    common = dict(dataset_id=entry['dataset_id'], locus=entry['locus'])
    width = len(sequences[0]); expected = len(entry['samples']); n = len(ids)
    rows = [sequence_stats(s) for s in sequences]
    for identifier, sample, row in zip(ids, samples, rows):
        sequence_writer.writerow(dict(**common, record_id=identifier, sample=sample, **row))
    observed = set(); sample_covered = {}
    for sample in entry['samples']:
        selected = [i for i, name in enumerate(samples) if name == sample]
        union = sum(any(sequences[i][p] in BASES for i in selected) for p in range(width))
        sample_covered[sample] = union
        if union: observed.add(sample)
        sample_writer.writerow(dict(**common, sample=sample, records=len(selected),
                                    records_with_acgt=sum(rows[i]['acgt_bases'] > 0 for i in selected),
                                    union_acgt_columns=union, union_acgt_fraction=union / width,
                                    observation_state='absent_record' if not selected else 'observed_acgt' if union else 'no_acgt'))
    state_hist = Counter(); coverage = []; patterns = set(); entropies = []; informative = 0
    for p, column in enumerate(zip(*sequences)):
        counts = Counter(c for c in column if c in BASES)
        states = len(counts); state_hist[states] += 1
        records_called = sum(counts.values())
        samples_called = len({samples[i] for i, c in enumerate(column) if c in BASES})
        coverage.append(samples_called)
        entropy = -sum((c / records_called) * math.log2(c / records_called) for c in counts.values()) if records_called else None
        if entropy is not None: entropies.append(entropy)
        pi = sum(count >= 2 for count in counts.values()) >= 2; informative += pi
        patterns.add(''.join(c if c in BASES else '?' for c in column))
        chrom, start, end = coordinates[p] if coordinates is not None else ('', '', '')
        site_writer.writerow(dict(**common, column1=p+1, chrom=chrom, start0=start, end0=end,
            records_with_acgt=records_called, samples_with_acgt=samples_called,
            sample_acgt_fraction=samples_called / expected, resolved_states=states,
            state_class='no_acgt' if not states else 'invariant' if states == 1 else f'{states}_state',
            parsimony_informative_records=int(pi), entropy_records=entropy,
            **{'count_' + b: counts[b] for b in BASES}))
    compositions = [[row['freq_' + b] for b in BASES] for row in rows if row['acgt_bases']]
    means = [statistics.fmean(v) for v in zip(*compositions)] if compositions else []
    rcfv = statistics.fmean(sum(abs(v - mean) for v, mean in zip(row, means)) for row in compositions) if compositions else None
    pair_values = []; overlaps = []; pairs_no_overlap = 0
    if pairwise == 'all':
        for i in range(n):
            for j in range(i+1, n):
                overlap = matches = 0
                for a, b in zip(sequences[i], sequences[j]):
                    if a in BASES and b in BASES:
                        overlap += 1; matches += a == b
                identity = ratio(matches, overlap)
                pair_writer.writerow(dict(**common, record_id_a=ids[i], record_id_b=ids[j],
                    sample_a=samples[i], sample_b=samples[j], overlap_acgt=overlap,
                    matching_acgt=matches, identity=identity))
                overlaps.append(overlap)
                if identity is None: pairs_no_overlap += 1
                else: pair_values.append(identity)
    total_acgt = sum(r['acgt_bases'] for r in rows)
    result = dict(**common, sequence_kind=entry['sequence_kind'], alignment_length=width,
        records=n, records_with_acgt=sum(r['acgt_bases'] > 0 for r in rows),
        expected_samples=expected, samples_with_records=len(set(samples)), samples_with_acgt=len(observed),
        sample_occupancy=len(observed) / expected, cells=n*width, acgt_cells=total_acgt,
        gap_cells=sum(r['gap_bases'] for r in rows), unknown_cells=sum(r['unknown_bases'] for r in rows),
        iupac_cells=sum(r['iupac_bases'] for r in rows), unresolved_fraction=1-total_acgt/(n*width),
        no_acgt_columns=state_hist[0], invariant_columns=state_hist[1], variable_columns=sum(state_hist[s] for s in (2,3,4)),
        biallelic_columns=state_hist[2], triallelic_columns=state_hist[3], tetraallelic_columns=state_hist[4],
        parsimony_informative_columns_records=informative, num_patterns_resolved= len(patterns),
        mean_entropy_records=statistics.fmean(entropies) if entropies else None,
        complete_sample_columns=sum(x == expected for x in coverage),
        gc_fraction=ratio(sum(r['count_G'] + r['count_C'] for r in rows), total_acgt),
        composition_records=len(compositions), rcfv_records=rcfv,
        nrcfv_records=rcfv * math.sqrt(width) / 400 if rcfv is not None else None,
        pairwise_mode=pairwise, pairs_without_overlap=pairs_no_overlap if pairwise == 'all' else None,
        evaluation_state='pending', statistics_state='complete')
    for name, values in [('sequence_acgt_bases', [r['acgt_bases'] for r in rows]),
                         ('sequence_gap_unknown_fraction', [r['gap_unknown_fraction'] for r in rows]),
                         ('sequence_unresolved_fraction', [r['unresolved_fraction'] for r in rows]),
                         ('sequence_gc_fraction', [r['gc_fraction'] for r in rows]),
                         ('column_samples_with_acgt', coverage), ('pair_identity', pair_values), ('pair_overlap', overlaps)]:
        result.update({name + '_' + k: v for k, v in distribution(values).items()})
    result.update({'record_mean_freq_' + b: means[i] if means else None for i, b in enumerate(BASES)})
    return result


def writer(stack, path, fields, compressed=False):
    handle = stack.enter_context(gzip.open(path, 'wt', encoding='utf-8', newline='') if compressed else
                                 path.open('w', encoding='utf-8', newline=''))
    output = csv.DictWriter(handle, fieldnames=fields, delimiter='\t', lineterminator='\n')
    output.writeheader(); return output


def amas_check(entry, ids, sequences, report, work, script, timeout):
    folder = work / 'amas' / entry['dataset_id'] / entry['locus']; folder.mkdir(parents=True)
    # External tools operate only on a normalized copy within the new output stage.
    source = folder / 'alignment.fasta'
    source.write_text(''.join(f'>r{i}\n{sequence}\n' for i, sequence in enumerate(sequences)), encoding='utf-8')
    execute([sys.executable, '-B', str(script), 'summary', '-i', str(source), '-f', 'fasta', '-d', 'dna',
             '-e', '-s', '-c', '1', '-o', str(folder/'summary.tsv')], folder, 'amas', timeout)
    summary = read_tsv(folder/'summary.tsv', ['No_of_taxa','Alignment_length','Total_matrix_cells',
                                          'No_variable_sites','Parsimony_informative_sites'])[0]
    for native, ours in [('No_of_taxa','records'),('Alignment_length','alignment_length'),
                         ('Total_matrix_cells','cells'),('No_variable_sites','variable_columns'),
                         ('Parsimony_informative_sites','parsimony_informative_columns_records')]:
        if int(summary[native]) != report[ours]: raise PipelineError(f'AMAS cross-check differs: {native}')
    atomic_json(folder/'record_ids.json', {f'r{i}': identifier for i, identifier in enumerate(ids)})


def run(args):
    if args.timeout < 1: raise PipelineError('Positive timeout required')
    if allocation_nodes() != 1 or allocation_cpus() is not None and allocation_cpus() < 1:
        raise PipelineError('Statistics uses one CPU on one node')
    if not allocation_id() and not args.allow_local: raise PipelineError('Use compute allocation; --allow-local for small tests')
    entries, inputs = load_inputs(args); output = args.output_dir.resolve()
    if any(output == Path(item['path']) or output in Path(item['path']).parents for item in inputs):
        raise PipelineError('Outputs must not contain source inputs')
    if bool(args.amas_script) != bool(args.amas_sha256): raise PipelineError('AMAS requires absolute script path and pinned SHA256')
    if args.amas_script:
        if not args.amas_script.is_absolute(): raise PipelineError('AMAS path must be execution-host absolute')
        info = file_info(args.amas_script)
        if info['sha256'] != args.amas_sha256: raise PipelineError('AMAS script hash differs')
        inputs.append(info)
    code = [file_info(Path(__file__)), file_info(Path(__file__).resolve().parents[1]/'workflow_io.py'),
            file_info(Path(__file__).resolve().parents[1]/'execution_context.py')]
    plan = dict(mode='statistics_only', metric_schema_version=1, signal_unit='sequence_record',
                coverage_unit='distinct_manifest_sample', filtering=False, pairwise=args.pairwise, biopython=BIO_VERSION,
                python=sys.version, timeout=args.timeout, threads=1, evaluation_state='pending',
                amas_script=str(args.amas_script) if args.amas_script else None, amas_sha256=args.amas_sha256)
    signature = digest(dict(inputs=inputs, code=code, plan=plan, output=str(output)))
    def action(work):
        atomic_json(work/'statistics_plan.json', dict(plan=plan, inputs=inputs, code=code))
        common = ['dataset_id','locus']
        with ExitStack() as stack:
            sw = writer(stack, work/'sequence_metrics.tsv', common+['record_id','sample']+list(sequence_stats('A')))
            cw = writer(stack, work/'column_metrics.tsv.gz', common+['column1','chrom','start0','end0',
                'records_with_acgt','samples_with_acgt','sample_acgt_fraction','resolved_states','state_class',
                'parsimony_informative_records','entropy_records']+['count_'+b for b in BASES], True)
            aw = writer(stack, work/'sample_locus_metrics.tsv', common+['sample','records','records_with_acgt',
                'union_acgt_columns','union_acgt_fraction','observation_state'])
            pw = writer(stack, work/'pairwise_metrics.tsv.gz', common+['record_id_a','record_id_b','sample_a','sample_b',
                'overlap_acgt','matching_acgt','identity'], True) if args.pairwise == 'all' else None
            lw = None; count = 0
            for entry in entries:
                ids, sequences = alignment(entry['path'], entry['sequence_kind'])
                samples = sample_ids(entry, ids)
                coordinates = column_coordinates(entry['column_map'], len(sequences[0]))
                report = summarize(entry, ids, sequences, samples, coordinates, sw, cw, aw, pw, args.pairwise)
                if args.amas_script: amas_check(entry, ids, sequences, report, work, args.amas_script, args.timeout)
                if lw is None: lw = writer(stack, work/'locus_metrics.tsv', list(report))
                lw.writerow(report); count += 1
        for item in inputs + code:
            if file_info(item['path']) != item: raise PipelineError('Input/tool/code changed during statistics')
        return dict(status='STATISTICS_COMPLETE_PENDING_EVALUATION', loci=count,
                    datasets=len({e['dataset_id'] for e in entries}), filtering=False,
                    evaluation_state='pending', tree_ready=False)
    return stage(output, signature, action, args.resume)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--loci', type=Path, help='TSV dataset_id/locus/path/sequence_kind, optional column_map BED')
    group.add_argument('--evaluate-inputs', type=Path, help='L3-01 aligned or L2-04 reference-window pending handoff')
    parser.add_argument('--samples', type=Path)
    parser.add_argument('--sequence-map', type=Path)
    parser.add_argument('--pairwise', choices=('none','all'), default='none')
    parser.add_argument('--amas-script', type=Path)
    parser.add_argument('--amas-sha256')
    parser.add_argument('--timeout', type=int, default=86400)
    parser.add_argument('--output-dir', required=True, type=Path)
    parser.add_argument('--resume', action='store_true')
    parser.add_argument('--allow-local', action='store_true')
    try: result = run(parser.parse_args())
    except (OSError, ValueError, KeyError, csv.Error, subprocess.SubprocessError) as exc: parser.exit(1, f'ERROR: {exc}\n')
    print(json.dumps(result, sort_keys=True))


if __name__ == '__main__': main()
