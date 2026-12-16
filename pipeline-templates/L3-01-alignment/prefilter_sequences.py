#!/usr/bin/env python3
"""Explicit nucleotide length screen before alignment; not a suitability evaluator."""
from __future__ import annotations

import argparse
from collections import Counter
from contextlib import ExitStack
import csv
import json
from pathlib import Path
import re
import sys

from Bio import SeqIO, __version__ as BIO_VERSION

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from workflow_io import PipelineError, atomic_json, digest, file_info, read_tsv, stage

IUPAC = frozenset('ACGTRYSWKMBDHV')
ALLOWED = IUPAC | frozenset('N-?X')


def effective_length(sequence, basis):
    if basis not in ('acgt', 'iupac'):
        raise PipelineError('Explicit acgt or iupac length basis required')
    bases = frozenset('ACGT') if basis == 'acgt' else IUPAC
    return sum(base.upper() in bases for base in sequence)


def table_writer(stack, path, fields):
    handle = stack.enter_context(path.open('w', encoding='utf-8', newline=''))
    writer = csv.DictWriter(handle, fields, delimiter='\t', lineterminator='\n')
    writer.writeheader()
    return writer


def write_fasta(path, records):
    with path.open('w', encoding='utf-8') as handle:
        for record in records:
            handle.write('>' + record.description + '\n')
            sequence = str(record.seq)
            for start in range(0, len(sequence), 60):
                handle.write(sequence[start:start + 60] + '\n')


def load_locus(path):
    with path.open(encoding='utf-8-sig') as handle:
        first = next((line for line in handle if line.strip()), '')
    if not first.startswith('>'):
        raise PipelineError(f'FASTA header required: {path}')
    with path.open(encoding='utf-8-sig') as handle:
        records = list(SeqIO.parse(handle, 'fasta'))
    identifiers = [record.id for record in records]
    if not records or len(set(identifiers)) != len(identifiers):
        raise PipelineError(f'Empty locus or duplicate sequence IDs: {path}')
    for record in records:
        if not record.seq or set(str(record.seq).upper()) - ALLOWED:
            raise PipelineError(f'Empty/invalid nucleotide sequence {record.id}: {path}')
    return records


def run(args):
    if args.min_length not in (200, 300) or args.length_basis not in ('acgt', 'iupac'):
        raise PipelineError('Explicit 200/300 bp threshold and length basis required')
    listing, sample_file, mapping_file = (getattr(args, key).resolve(strict=True)
                                         for key in ('loci', 'samples', 'sequence_map'))
    output = args.output_dir.resolve()
    samples = [row['sample'].strip() for row in read_tsv(sample_file, ['sample'])]
    if any(not name for name in samples) or len(samples) != len(set(samples)):
        raise PipelineError('Samples must be explicit, nonempty and unique')
    expected = set(samples)
    loci, used_paths, used_loci = [], set(), set()
    for row in read_tsv(listing, ['locus', 'path']):
        locus = row['locus']
        if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', locus):
            raise PipelineError('Locus IDs must be safe unique filename stems')
        path = Path(row['path'])
        path = (path if path.is_absolute() else listing.parent / path).resolve(strict=True)
        if locus in used_loci or path in used_paths:
            raise PipelineError('Repeated locus ID or source path')
        used_paths.add(path)
        used_loci.add(locus)
        loci.append(dict(locus=locus, path=path))
    known_loci = {row['locus'] for row in loci}
    sample_of = {}
    for row in read_tsv(mapping_file, ['record_id', 'sample']):
        scope = row.get('locus', '')
        key = (scope, row['record_id'])
        if (not row['record_id'] or row['sample'] not in expected
                or scope and scope not in known_loci
                or key in sample_of and sample_of[key] != row['sample']):
            raise PipelineError('Invalid/inconsistent record-to-sample map or analysis cohort')
        sample_of[key] = row['sample']
    inputs = [file_info(path) for path in (listing, sample_file, mapping_file)]
    inputs.extend(file_info(row['path']) for row in loci)
    code = [file_info(Path(__file__)), file_info(Path(__file__).resolve().parents[1] / 'workflow_io.py')]
    plan = dict(min_length=args.min_length, length_basis=args.length_basis,
                min_distinct_samples=4, sequence_type='nucleotide',
                phase='before_alignment', evaluation_state='pending', biopython=BIO_VERSION)
    signature = digest(dict(inputs=inputs, code=code, plan=plan, output=str(output)))

    def action(work):
        for folder in ('per_locus', 'excluded_sequences', 'excluded_loci'):
            (work / folder).mkdir()
        atomic_json(work / 'prefilter_plan.json', dict(**plan, inputs=inputs, code=code))
        counts = {name: Counter() for name in samples}
        kept_loci = kept_records = 0
        with ExitStack() as stack:
            decisions = table_writer(stack, work / 'sequence_decisions.tsv',
                ['locus', 'record_id', 'sample', 'raw_length', 'effective_length',
                 'length_pass', 'status', 'reason'])
            reports = table_writer(stack, work / 'locus_report.tsv',
                ['locus', 'input_records', 'input_samples', 'length_pass_records',
                 'length_pass_samples', 'status', 'reason'])
            retained_map = table_writer(stack, work / 'sequence_map.tsv', ['locus', 'record_id', 'sample'])
            handoff = table_writer(stack, work / 'alignment_inputs.tsv',
                ['locus', 'path', 'sequence_type', 'requires_mafft', 'prefilter_state',
                 'evaluation_state', 'sequence_map', 'sample_map'])
            for row in loci:
                locus = row['locus']
                records = load_locus(row['path'])
                selected, short, measures = [], [], []
                for record in records:
                    sample = sample_of.get((locus, record.id), sample_of.get(('', record.id)))
                    if sample is None:
                        raise PipelineError(f'Sequence missing from explicit sample map: {locus}/{record.id}')
                    if (locus, record.id) in sample_of and ('', record.id) in sample_of and sample_of[(locus, record.id)] != sample_of[('', record.id)]:
                        raise PipelineError(f'Conflicting local/global sample map: {locus}/{record.id}')
                    length = effective_length(str(record.seq), args.length_basis)
                    passed = length >= args.min_length
                    (selected if passed else short).append(record)
                    measures.append((record, sample, length, passed))
                represented = {sample for _, sample, _, passed in measures if passed}
                retained = len(represented) >= 4
                reason = '' if retained else 'retained_distinct_samples_lt_4'
                if short:
                    write_fasta(work / 'excluded_sequences' / (locus + '.fasta'), short)
                if retained:
                    write_fasta(work / 'per_locus' / (locus + '.fasta'), selected)
                    kept_loci += 1
                    kept_records += len(selected)
                    handoff.writerow(dict(locus=locus, path=str(output / 'per_locus' / (locus + '.fasta')),
                        sequence_type='nucleotide', requires_mafft=1, prefilter_state='passed_length_only',
                        evaluation_state='pending', sequence_map=str(output / 'sequence_map.tsv'),
                        sample_map=str(output / 'sample_map.tsv')))
                else:
                    write_fasta(work / 'excluded_loci' / (locus + '.fasta'), selected)
                for record, sample, length, passed in measures:
                    status = 'retained' if retained and passed else 'excluded_sequence' if not passed else 'excluded_locus'
                    why = f'effective_length_lt_{args.min_length}' if not passed else reason
                    decisions.writerow(dict(locus=locus, record_id=record.id, sample=sample,
                        raw_length=len(record.seq), effective_length=length, length_pass=int(passed),
                        status=status, reason=why))
                    counts[sample]['input_records'] += 1
                    counts[sample]['short_records'] += int(not passed)
                    counts[sample]['retained_records'] += int(retained and passed)
                    if retained and passed:
                        retained_map.writerow(dict(locus=locus, record_id=record.id, sample=sample))
                reports.writerow(dict(locus=locus, input_records=len(records),
                    input_samples=len({item[1] for item in measures}), length_pass_records=len(selected),
                    length_pass_samples=len(represented), status='retained' if retained else 'excluded', reason=reason))
            sample_report = table_writer(stack, work / 'sample_report.tsv',
                ['sample', 'input_records', 'short_records', 'retained_records'])
            sample_map = table_writer(stack, work / 'sample_map.tsv', ['sample'])
            for sample in samples:
                sample_map.writerow(dict(sample=sample))
                sample_report.writerow(dict(sample=sample, **{key: counts[sample][key]
                    for key in ('input_records', 'short_records', 'retained_records')}))
        for item in inputs + code:
            if file_info(item['path']) != item:
                raise PipelineError('Input/code changed during prefilter; use new output')
        return dict(status='LENGTH_PREFILTER_COMPLETE' if kept_loci else 'STOP_NO_LOCI_SURVIVED',
                    input_loci=len(loci), retained_loci=kept_loci, retained_records=kept_records,
                    **plan)

    return stage(output, signature, action, args.resume)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--loci', type=Path, required=True, help='TSV: locus/path; unaligned nucleotide FASTA')
    parser.add_argument('--samples', type=Path, required=True, help='TSV: sample; explicit analysis cohort')
    parser.add_argument('--sequence-map', type=Path, required=True, help='TSV: record_id/sample; optional locus scope')
    parser.add_argument('--min-length', type=int, choices=(200, 300), required=True)
    parser.add_argument('--length-basis', choices=('acgt', 'iupac'), required=True,
                        help='acgt counts resolved bases; iupac also counts RYSWKMBDHV; both exclude N/-/?/X')
    parser.add_argument('--output-dir', type=Path, required=True)
    parser.add_argument('--resume', action='store_true')
    args = parser.parse_args()
    try:
        result = run(args)
    except (ValueError, OSError) as exc:
        parser.exit(1, f'ERROR: {exc}\n')
    print(json.dumps(result, sort_keys=True))
    return 0 if result['retained_loci'] else 2


if __name__ == '__main__':
    raise SystemExit(main())
