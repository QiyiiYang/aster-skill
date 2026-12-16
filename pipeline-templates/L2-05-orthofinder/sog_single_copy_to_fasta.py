#!/usr/bin/env python3
"""Legacy protein-only SOG diagnostic; formal CDS handoff uses export_sog_cds.py."""
import argparse
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from workflow_io import PipelineError, digest, file_info, sha256, stage, write_tsv
from orthofinder_inputs import safe, sequences, write_fasta
from synteny_io import parse_groups


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--groups', type=Path, required=True)
    parser.add_argument('--proteomes', type=Path, required=True)
    parser.add_argument('--expected-taxa', required=True)
    parser.add_argument('--min-loci', type=int, help='Confirmed dataset-specific minimum; omit only for diagnostic extraction')
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--resume', action='store_true')
    args = parser.parse_args()
    taxa = args.expected_taxa.split(',')
    if len(taxa) < 2 or len(set(taxa)) != len(taxa) or any(not s or '|' in s for s in taxa):
        raise PipelineError('At least two unique safe expected analysis units are required')
    for taxon in taxa: safe(taxon, 'sample')
    if args.min_loci is not None and args.min_loci < 1: raise PipelineError('min-loci must be positive')
    proteins = {}; files = sorted(p for p in args.proteomes.iterdir() if p.suffix.lower() in ('.fa', '.faa', '.fasta') and p.is_file())
    if not files: raise PipelineError('No protein FASTA files')
    for path in files:
        for identifier, sequence in sequences(path, protein=True).items():
            if identifier in proteins or identifier.count('|') != 1 or not sequence:
                raise PipelineError('Distinct once-namespaced normalized protein IDs required')
            proteins[identifier] = sequence
    groups = list(parse_groups(args.groups, proteins))
    accepted = []; decisions = []; tip_map = []
    for name, genes in groups:
        units = [g.split('|', 1)[0] for g in genes]
        reason = 'accepted'
        if set(units) - set(taxa): reason = 'outside_expected_taxa'
        elif len(units) != len(set(units)): reason = 'multiple_copies'
        elif set(units) != set(taxa): reason = 'missing_taxa'
        decisions.append(dict(sog=name, copies=len(genes), represented_taxa=len(set(units)), decision=reason))
        if reason == 'accepted':
            accepted.append((name, sorted(genes, key=lambda g: taxa.index(g.split('|')[0]))))
            tip_map.extend(dict(sog=name, id=g, sample=g.split('|')[0]) for g in genes)
    state = 'blocked_unconfirmed_criterion' if args.min_loci is None else ('blocked_insufficient' if len(accepted) < args.min_loci else 'pending')
    output = args.output.resolve()
    inputs = [args.groups.resolve(), *[p.resolve() for p in files]]
    if any(p == output or output in p.parents for p in inputs): raise PipelineError('Inputs must remain outside output')
    def action(work):
        for name, genes in accepted: write_fasta(work / (name + '.faa'), [(g, proteins[g]) for g in genes])
        write_tsv(work / 'group_decisions.tsv', ['sog', 'copies', 'represented_taxa', 'decision'], decisions)
        write_tsv(work / 'gene_tip_map.tsv', ['sog', 'id', 'sample'], tip_map)
        write_tsv(work / 'evaluate_inputs.tsv', ['dataset_id', 'locus', 'path', 'sequence_type', 'requires_mafft', 'evaluation_state', 'tip_map'], [])
        return dict(accepted=len(accepted), examined=len(groups), taxa=taxa, min_loci=args.min_loci,
                    criterion_state=state, evaluation_state='blocked_requires_CDS',
                    next_entry='export_sog_cds.py', sequence_use='orthology_diagnostic_only')
    sig = digest(dict(inputs=[file_info(p) for p in inputs], taxa=taxa, min_loci=args.min_loci,
                      code=sha256(__file__), io=sha256(Path(__file__).with_name('synteny_io.py'))))
    result = stage(output, sig, action, args.resume)
    print('SOG_SINGLE_COPY_EXPORTED', result)
    if not accepted: raise SystemExit(1)


if __name__ == '__main__':
    try: main()
    except (ValueError, OSError) as exc:
        print(f'ERROR: {exc}', file=sys.stderr); sys.exit(1)
