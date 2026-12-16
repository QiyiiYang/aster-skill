#!/usr/bin/env python3
"""Validate per-locus FASTA alignments and separate accepted/rejected files."""

from __future__ import annotations

import argparse
import csv
import shutil
from pathlib import Path


SUFFIXES = {".fa", ".faa", ".fasta", ".fna"}


def parse_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    header: str | None = None
    sequence: list[str] = []
    with path.open(encoding="utf-8") as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(sequence)))
                header, sequence = line[1:].split()[0], []
            elif header is None:
                raise ValueError("sequence before FASTA header")
            else:
                sequence.append(line)
    if header is not None:
        records.append((header, "".join(sequence)))
    return records


def failure_reason(records: list[tuple[str, str]], min_length: int, min_taxa: int, sample_of=None, sequence_type='nt') -> str | None:
    if not records:
        return "empty_or_malformed_fasta"
    identifiers = [identifier for identifier, _ in records]
    if len(set(identifiers)) != len(identifiers):
        return "duplicate_sequence_id"
    lengths = {len(sequence) for _, sequence in records}
    if len(lengths) != 1:
        return "unequal_alignment_lengths"
    if min(lengths) < min_length:
        return f"length_lt_{min_length}"
    if sequence_type=='nt' and any("*" in sequence for _, sequence in records):
        return "asterisk"
    if sample_of is not None and any(identifier not in sample_of for identifier,_ in records):
        return 'sequence_missing_from_sample_map'
    missing='-?NX' if sequence_type=='nt' else '-?X'
    observed = len({sample_of[identifier] if sample_of is not None else identifier
                    for identifier,sequence in records if any(base.upper() not in missing for base in sequence)})
    if observed < min_taxa:
        return f"taxa_lt_{min_taxa}"
    return None


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--min-length", type=int, required=True)
    parser.add_argument("--total-taxa", type=int, required=True)
    parser.add_argument("--min-occupancy", type=int, required=True)
    parser.add_argument('--sequence-map',type=Path,help='TSV record_id/sample mapping for copy-aware taxon occupancy')
    parser.add_argument('--sequence-type',choices=('nt','aa'),help='Default aa for .faa, otherwise nt; declare ambiguous suffixes explicitly')
    args = parser.parse_args()
    if args.output.exists():
        raise SystemExit(f"ERROR: output already exists: {args.output}")
    if args.min_length < 1 or args.total_taxa < 1 or not 1 <= args.min_occupancy <= 100:
        raise SystemExit("ERROR: invalid length, taxon count, or occupancy")
    files = sorted(path for path in args.input.iterdir() if path.suffix.lower() in SUFFIXES)
    if not files:
        raise SystemExit(f"ERROR: no FASTA files in {args.input}")
    min_taxa = (args.total_taxa * args.min_occupancy + 99) // 100
    sample_of=None
    if args.sequence_map:
        with args.sequence_map.open(encoding='utf-8-sig',newline='') as handle:
            reader=csv.DictReader(handle,delimiter='\t')
            if not {'record_id','sample'}<=set(reader.fieldnames or []):
                raise SystemExit('ERROR: sequence map needs record_id and sample')
            sample_of={}
            for row in reader:
                if not row.get('record_id') or not row.get('sample') or row['record_id'] in sample_of and sample_of[row['record_id']]!=row['sample']:
                    raise SystemExit('ERROR: invalid/inconsistent sequence-to-sample map')
                sample_of[row['record_id']]=row['sample']
        if not sample_of or len(set(sample_of.values()))>args.total_taxa:
            raise SystemExit('ERROR: sequence map conflicts with total-taxa')
    rejected = args.output / "rejected"
    rejected.mkdir(parents=True)
    accepted_count = rejected_count = 0
    with (args.output / "filter_report.tsv").open("w", encoding="utf-8", newline="\n") as report:
        report.write("locus\tstatus\treason\n")
        for source in files:
            try:
                kind=args.sequence_type or ('aa' if source.suffix.lower()=='.faa' else 'nt')
                reason = failure_reason(parse_fasta(source), args.min_length, min_taxa,sample_of,kind)
            except (OSError, ValueError) as exc:
                reason = f"parse_error:{exc}"
            destination = rejected / source.name if reason else args.output / source.name
            shutil.copy2(source, destination)
            report.write(f"{source.name}\t{'rejected' if reason else 'accepted'}\t{reason or ''}\n")
            if reason:
                rejected_count += 1
            else:
                accepted_count += 1
    print(f"ALIGNMENT_FILTER_OK\taccepted={accepted_count}\trejected={rejected_count}\tmin_taxa={min_taxa}")
    return 0 if accepted_count else 1


if __name__ == "__main__":
    raise SystemExit(main())
