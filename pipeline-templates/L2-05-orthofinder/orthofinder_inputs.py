"""Explicit gene/transcript representatives shared by genome and RNA entries."""
from __future__ import annotations

from collections import defaultdict
from pathlib import Path
import re
import sys

from Bio import SeqIO
from Bio.Seq import Seq

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from workflow_io import PipelineError, file_info, read_tsv, sha256, write_tsv


def safe(value, label='identifier'):
    if not isinstance(value, str) or not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.|+-]*', value):
        raise PipelineError(f'Unsafe {label}: {value!r}; provide an explicit ID mapping')
    return value


def location(value, base):
    if not value:
        raise PipelineError('Required input path is missing')
    path = Path(value)
    return (path if path.is_absolute() else base / path).resolve(strict=True)


def sequences(path, protein=False):
    result = {}
    alphabet = set('ACDEFGHIKLMNPQRSTVWYBXZJUO*' if protein else 'ACGTRYSWKMBDHVN')
    with Path(path).open() as handle:
        for rec in SeqIO.parse(handle, 'fasta'):
            safe(rec.id)
            seq = str(rec.seq).upper()
            if rec.id in result or not seq or set(seq) - alphabet:
                raise PipelineError(f'Invalid/duplicate FASTA record {rec.id}: {path}')
            result[rec.id] = seq
    if not result:
        raise PipelineError(f'Empty FASTA: {path}')
    return result


def indexed(path, fields):
    rows = read_tsv(path, fields)
    result = {}
    for row in rows:
        sample = row['sample']
        if sample in result:
            raise PipelineError(f'Duplicate sample in {path}: {sample}')
        result[sample] = row
    return result


def load_samples(manifest, entry, cfg):
    rows = read_tsv(manifest, ('sample', 'taxon', 'protein_fasta', 'cds_fasta', 'transcript_map', 'genetic_code'))
    samples = set()
    evidence = {}
    source_tables = {}
    if entry == 'rna':
        required = {'rna_inputs', 'rna_results', 'busco_assessment'}
        if required - set(cfg):
            raise PipelineError('RNA entry requires rna_inputs, rna_results and busco_assessment')
        for name, fields in (
            ('rna_inputs', ('sample', 'protein_fasta', 'screen_policy', 'screening')),
            ('rna_results', ('sample', 'proteins', 'cds', 'transcripts', 'screening', 'screen_policy')),
            ('busco_assessment', ('sample', 'protein_fasta')),
        ):
            path = Path(cfg[name])
            evidence[name] = file_info(path)
            source_tables[name] = (path.parent, indexed(path, fields))
    normalized = []
    for row in rows:
        sample = safe(row['sample'], 'sample')
        if '|' in sample or sample in samples:
            raise PipelineError('Sample labels must be unique and cannot contain |')
        samples.add(sample)
        if not row['taxon'].strip():
            raise PipelineError('Explicit biological taxon labels are required; individuals are not merged')
        try:
            code = int(row['genetic_code'])
        except ValueError as exc:
            raise PipelineError('Explicit numeric genetic_code required per sample') from exc
        item = dict(sample=sample, taxon=row['taxon'], genetic_code=code, sources={})
        for key in ('protein_fasta', 'cds_fasta', 'transcript_map', 'transcripts_fasta', 'id_map', 'clusters', 'screening'):
            if row.get(key):
                item['sources'][key] = file_info(location(row[key], manifest.parent))
        if {'protein_fasta', 'cds_fasta', 'transcript_map'} - set(item['sources']):
            raise PipelineError(f'{sample}: protein_fasta/cds_fasta/transcript_map paths are required')
        if entry == 'rna':
            needed = {'transcripts_fasta', 'id_map', 'clusters', 'screening'}
            if needed - set(item['sources']):
                raise PipelineError(f'RNA sample {sample} requires transcripts_fasta/id_map/clusters/screening')
            selected = {}
            for name, (base, table) in source_tables.items():
                if sample not in table:
                    raise PipelineError(f'Sample {sample} missing from {name}')
                selected[name] = (base, table[sample])
            comparisons = [('rna_inputs', 'protein_fasta', 'protein_fasta'),
                           ('rna_inputs', 'screening', 'screening'),
                           ('rna_results', 'proteins', 'protein_fasta'),
                           ('rna_results', 'cds', 'cds_fasta'),
                           ('rna_results', 'transcripts', 'transcripts_fasta'),
                           ('rna_results', 'screening', 'screening'),
                           ('busco_assessment', 'protein_fasta', 'protein_fasta')]
            for name, column, key in comparisons:
                base, record = selected[name]
                actual = location(record[column], base)
                if sha256(actual) != item['sources'][key]['sha256']:
                    raise PipelineError(f'{sample}: {name}/{column} differs from selected {key}')
            policy = selected['rna_inputs'][1]['screen_policy']
            if not policy or policy != selected['rna_results'][1]['screen_policy']:
                raise PipelineError('RNA screening policies differ or are missing')
            item['screen_policy'] = policy
            item['busco_assessment'] = selected['busco_assessment'][1]
            proteins = sequences(item['sources']['protein_fasta']['path'], protein=True)
            ids = read_tsv(item['sources']['id_map']['path'], ('id', 'original_id'))
            id_mapping = {r['id']: r['original_id'] for r in ids}
            if len(id_mapping) != len(ids) or not set(proteins) <= set(id_mapping) or any(
                key != sample + '|' + value for key, value in id_mapping.items()):
                raise PipelineError('RNA id_map must preserve one sample prefix and cover the final protein set')
            clusters = read_tsv(item['sources']['clusters']['path'], ('original_id', 'representative_id'))
            if len({r['original_id'] for r in clusters}) != len(clusters) or not set(id_mapping.values()) <= {r['representative_id'] for r in clusters}:
                raise PipelineError('RNA cluster membership disagrees with the retained ID map')
            screening = read_tsv(item['sources']['screening']['path'], ('id', 'retained'))
            screened_ids = {r['id'] for r in screening if r['retained'].lower() in ('true', '1')}
            if len({r['id'] for r in screening}) != len(screening) or screened_ids != set(proteins):
                raise PipelineError('RNA screening evidence differs from the final retained protein set')
        normalized.append(item)
    if len(samples) < 2:
        raise PipelineError('OrthoFinder requires at least two selected analysis units')
    return normalized, evidence


def representative_inputs(sample, tie_policy):
    """Choose the longest coding representative; preserve all supplied stop symbols."""
    src = sample['sources']
    proteins = sequences(src['protein_fasta']['path'], protein=True)
    cds = sequences(src['cds_fasta']['path'])
    mapping = read_tsv(src['transcript_map']['path'],
                       ('gene_id', 'transcript_id', 'protein_id', 'cds_id', 'transcript_length'))
    transcripts = sequences(src['transcripts_fasta']['path']) if 'transcripts_fasta' in src else None
    by_gene = defaultdict(list)
    observed = {k: set() for k in ('protein_id', 'cds_id', 'transcript_id')}
    for row in mapping:
        for key in ('gene_id', 'transcript_id', 'protein_id', 'cds_id'):
            safe(row[key], key)
        for key in observed:
            if row[key] in observed[key]:
                raise PipelineError(f'Ambiguous/repeated {key}: {row[key]}; supply a one-to-one transcript/product mapping')
            observed[key].add(row[key])
        try:
            length = int(row['transcript_length']) if row['transcript_length'] else None
        except ValueError as exc:
            raise PipelineError('transcript_length must be a positive integer') from exc
        if (length is not None and length <= 0) or (transcripts is not None and
                           len(transcripts.get(row['transcript_id'], '')) != length):
            raise PipelineError('Missing transcript or transcript length disagrees with supplied FASTA')
        if row['protein_id'] not in proteins or row['cds_id'] not in cds:
            raise PipelineError('Transcript map refers to missing protein/CDS IDs')
        row = dict(row, transcript_length=length,
                   protein_length=len(proteins[row['protein_id']].removesuffix('*')),
                   cds_length=len(cds[row['cds_id']]))
        by_gene[row['gene_id']].append(row)
    if observed['protein_id'] != set(proteins) or observed['cds_id'] != set(cds):
        raise PipelineError('Transcript map must cover exactly the supplied final protein/CDS sets')
    chosen = []
    decisions = []
    sample_id = sample['sample']
    for gene, candidates in sorted(by_gene.items()):
        longest = max(r['protein_length'] for r in candidates)
        ties = [r for r in candidates if r['protein_length'] == longest]
        if len(ties) > 1 and tie_policy == 'error':
            raise PipelineError(f'Equal longest proteins for {sample_id}/{gene}; confirm a tie policy')
        selected = min(ties, key=lambda r: r['transcript_id'])
        for row in candidates:
            decisions.append(dict(sample=sample_id, **row, selected=int(row == selected),
                                  reason='longest_protein' if row == selected else 'alternative_isoform'))
        raw_id = selected['protein_id']
        if '|' in raw_id and (not raw_id.startswith(sample_id + '|') or raw_id.count('|') != 1):
            raise PipelineError(f'Ambiguous sample namespace: {raw_id}; provide explicit remapped inputs')
        identifier = raw_id if raw_id.startswith(sample_id + '|') else sample_id + '|' + raw_id
        protein = proteins[raw_id]
        nucleotide = cds[selected['cds_id']]
        if selected['transcript_length'] is not None and len(nucleotide) > selected['transcript_length']:
            raise PipelineError(f'CDS is longer than its transcript: {raw_id}')
        if len(nucleotide) % 3:
            raise PipelineError(f'Selected CDS is not in frame: {raw_id}')
        try:
            translated = str(Seq(nucleotide).translate(table=sample['genetic_code']))
        except (ValueError, KeyError) as exc:
            raise PipelineError(f'Invalid genetic code/CDS for {raw_id}') from exc
        # A supplied annotation protein may omit its final marker. Comparison
        # normalizes that convention only; neither actual output is stripped.
        if translated.removesuffix('*') != protein.removesuffix('*'):
            raise PipelineError(f'Selected CDS/protein translation mismatch: {raw_id}')
        core = translated[:-1] if translated.endswith('*') else translated
        selected = dict(selected, internal_stop_count=core.count('*'),
                        internal_stop_positions=','.join(str(i+1) for i,aa in enumerate(core) if aa=='*'),
                        protein_terminal_stop=int(protein.endswith('*')),cds_terminal_stop=int(translated.endswith('*')))
        chosen.append(dict(id=identifier, protein=protein, cds=nucleotide,
                           sample=sample_id, taxon=sample['taxon'], **selected))
    return chosen, decisions


def write_fasta(path, records):
    with Path(path).open('w', encoding='utf-8') as handle:
        for name, seq in records:
            handle.write(f'>{name}\n{seq}\n')


def prepare(samples, tie_policy, work):
    (work / 'proteomes').mkdir()
    (work / 'cds').mkdir()
    (work / 'evidence').mkdir()
    from contextlib import ExitStack
    from orthofinder_store import tsv_writer
    summary, genes = [], 0
    with ExitStack() as stack:
        reps_writer = choices_writer = None
        for sample in samples:
            selected, decisions = representative_inputs(sample, tie_policy)
            name = sample['sample']
            write_fasta(work / 'proteomes' / (name + '.fa'), ((r['id'], r['protein']) for r in selected))
            write_fasta(work / 'cds' / (name + '.fa'), ((r['id'], r['cds']) for r in selected))
            representatives = ({k: v for k, v in r.items() if k not in ('protein', 'cds')} for r in selected)
            for row in representatives:
                if reps_writer is None:
                    reps_writer = stack.enter_context(tsv_writer(work / 'representatives.tsv', list(row)))
                    choices_writer = stack.enter_context(tsv_writer(work / 'representative_decisions.tsv', list(decisions[0])))
                reps_writer.writerow(row)
                genes += 1
            choices_writer.writerows(decisions)
            # Retain original evidence, one analysis unit at a time.
            import shutil
            for key in ('transcript_map', 'id_map', 'clusters', 'screening'):
                if key in sample['sources']:
                    shutil.copyfile(sample['sources'][key]['path'], work / 'evidence' / (name + '.' + key + '.tsv'))
            summary.append(dict(sample=name, taxon=sample['taxon'], input_proteins=len(decisions),
                                selected_genes=len(selected),
                                busco_scope='source_before_representative_selection' if 'busco_assessment' in sample else 'not_supplied',
                                busco_reassessment_needed=int('busco_assessment' in sample and len(decisions) != len(selected))))
            del selected, decisions
    write_tsv(work / 'input_summary.tsv', list(summary[0]), summary)
    return dict(samples=len(samples), genes=genes)
