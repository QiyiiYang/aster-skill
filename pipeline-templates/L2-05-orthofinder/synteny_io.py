"""Validated WGDI coordinates, collinearity blocks and OrthoFinder pair adapters."""
from collections import defaultdict
import csv
import gzip
import itertools
from pathlib import Path
import re
import sqlite3
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from workflow_io import PipelineError, file_info, read_tsv, write_tsv
from orthofinder_inputs import location, safe, sequences, write_fasta


def namespace(sample, identifier):
    safe(sample, 'sample'); safe(identifier)
    if '|' in sample:
        raise PipelineError('Sample labels cannot contain |')
    if '|' in identifier:
        if identifier.count('|') != 1 or not identifier.startswith(sample + '|'):
            raise PipelineError(f'Ambiguous namespace: {sample}/{identifier}')
        return identifier
    return sample + '|' + identifier


def samples(manifest):
    rows = read_tsv(manifest, ('sample', 'protein_fasta', 'gff', 'len_file'))
    seen = set(); result = []
    for row in rows:
        sample = safe(row['sample'], 'sample')
        if sample in seen or '|' in sample:
            raise PipelineError('Unique safe sample labels required')
        seen.add(sample)
        files = {key: file_info(location(row[key], manifest.parent))
                 for key in ('protein_fasta', 'gff', 'len_file')}
        if row.get('coordinate_map'):
            files['coordinate_map'] = file_info(location(row['coordinate_map'], manifest.parent))
        result.append(dict(sample=sample, files=files))
    if len(result) < 2:
        raise PipelineError('At least two analysis units required')
    return result


def normalized(sample, subset_policy):
    name = sample['sample']; files = sample['files']
    raw_proteins = sequences(files['protein_fasta']['path'], protein=True)
    proteins = {}
    for identifier, seq in raw_proteins.items():
        new = namespace(name, identifier)
        if new in proteins or not seq:
            raise PipelineError('Require distinct, valid representative proteins; no implicit filtering')
        proteins[new] = seq
    length_by_chr = {}
    for raw in Path(files['len_file']['path']).read_text().splitlines():
        if not raw.strip() or raw.startswith('#'):
            continue
        fields = raw.split()
        if len(fields) not in (2, 3):
            raise PipelineError('lens input needs chromosome, bp length and optional gene count; not a FASTA .fai')
        chrom = namespace(name, fields[0]); length = int(fields[1])
        if chrom in length_by_chr or length < 1 or (len(fields) == 3 and int(fields[2]) < 0):
            raise PipelineError('Invalid/duplicate lens chromosome or length')
        length_by_chr[chrom] = length
    if not length_by_chr:
        raise PipelineError('Empty lens input')
    coordinate_map = None
    if 'coordinate_map' in files:
        mapping = read_tsv(files['coordinate_map']['path'], ('coordinate_id', 'protein_id'))
        coordinate_map = {r['coordinate_id']: namespace(name, r['protein_id']) for r in mapping}
        if len(coordinate_map) != len(mapping) or set(coordinate_map.values()) != set(proteins) or len(set(coordinate_map.values())) != len(mapping):
            raise PipelineError('coordinate_map must be a bijection from selected coordinate IDs to representative proteins')
    coordinates = {}; omitted = []
    for raw in Path(files['gff']['path']).read_text().splitlines():
        if not raw.strip() or raw.startswith('#'):
            continue
        fields = raw.split()
        if len(fields) not in (6, 7):
            raise PipelineError('WGDI coordinates require 6/7 columns (chr, ID, start, end, strand, order[, ID]); raw GFF3 is not this format')
        chrom, source_id, start, end, strand, old_order = fields[:6]
        chrom = namespace(name, chrom); safe(source_id)
        start, end, old_order = int(start), int(end), int(old_order)
        if chrom not in length_by_chr or not 1 <= start <= end <= length_by_chr[chrom] or strand not in ('+', '-'):
            raise PipelineError('Coordinate/strand disagrees with the declared chromosome lengths')
        identifier = coordinate_map.get(source_id) if coordinate_map is not None else namespace(name, source_id)
        if identifier not in proteins:
            if subset_policy != 'protein_matched':
                raise PipelineError(f'Coordinate is outside the protein set: {source_id}; confirm subset policy or supply a map')
            omitted.append(dict(sample=name, source_id=source_id, reason='outside_explicit_protein_set'))
            continue
        if identifier in coordinates:
            raise PipelineError(f'Multiple coordinates for representative protein: {identifier}')
        coordinates[identifier] = dict(chrom=chrom, id=identifier, start=start, end=end, strand=strand,
                                       source_id=source_id, source_original=fields[6] if len(fields) == 7 else source_id,
                                       source_order=old_order)
    if set(coordinates) != set(proteins):
        raise PipelineError('Every representative protein needs exactly one coordinate')
    by_chr = defaultdict(list)
    for rec in coordinates.values():
        by_chr[rec['chrom']].append(rec)
    ordered = []
    for chrom in sorted(by_chr):
        for index, rec in enumerate(sorted(by_chr[chrom], key=lambda r: (r['start'], r['end'], r['id'])), 1):
            ordered.append(dict(rec, order=index))
    return proteins, ordered, length_by_chr, omitted


def prepare(samples, subset_policy, work):
    mappings, omissions, summary = [], [], []
    for sample in samples:
        name = sample['sample']
        proteins, records, lengths, skipped = normalized(sample, subset_policy)
        write_fasta(work / (name + '.fa'), sorted(proteins.items()))
        with (work / (name + '.gff')).open('w') as handle:
            for row in records:
                handle.write('\t'.join(str(row[k]) for k in ('chrom', 'id', 'start', 'end', 'strand', 'order')) + '\t' + row['source_original'] + '\n')
        counts = defaultdict(int)
        for row in records:
            counts[row['chrom']] += 1
            mappings.append(dict(sample=name, **row))
        with (work / (name + '.lens')).open('w') as handle:
            for chrom in sorted(counts):
                handle.write(f'{chrom}\t{lengths[chrom]}\t{counts[chrom]}\n')
        omissions.extend(skipped)
        summary.append(dict(sample=name, proteins=len(proteins), chromosomes=len(counts), omitted_coordinates=len(skipped)))
    write_tsv(work / 'coordinate_map.tsv', ['sample', 'chrom', 'id', 'start', 'end', 'strand', 'source_id', 'source_original', 'source_order', 'order'], mappings)
    write_tsv(work / 'omitted_coordinates.tsv', ['sample', 'source_id', 'reason'], omissions)
    write_tsv(work / 'sample_summary.tsv', ['sample', 'proteins', 'chromosomes', 'omitted_coordinates'], summary)
    return dict(samples=len(samples), genes=len(mappings))


def text_open(path):
    return gzip.open(path, 'rt') if str(path).endswith('.gz') else Path(path).open()


def blocks(path, genes):
    """Read the WGDI block dialect (also retained by soi filter)."""
    header = None; pairs = []
    def record():
        if not pairs or len(pairs) != int(re.search(r'\bN=(\d+)\b', header).group(1)):
            raise PipelineError('Empty block or incorrect declared N in collinearity')
        return header, list(pairs)
    with text_open(path) as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith('# Alignment'):
                if header is not None:
                    yield record()
                if not re.search(r'\bN=\d+\b', line):
                    raise PipelineError('Malformed WGDI block header')
                header, pairs = line, []
            elif line.startswith('#'):
                continue
            else:
                row = line.split()
                if header is None or len(row) != 5 or row[0] not in genes or row[2] not in genes:
                    raise PipelineError('Unsupported collinearity format or unknown gene ID')
                if int(row[1]) < 1 or int(row[3]) < 1 or row[4] not in ('1', '-1'):
                    raise PipelineError('Invalid WGDI gene order/strand')
                pairs.append(row)
        if header is not None:
            yield record()


def parse_groups(path, genes):
    found, used = set(), set()
    for raw in Path(path).read_text().splitlines():
        if not raw.strip():
            continue
        if ':' not in raw:
            raise PipelineError('Malformed SOG row; expected group: gene gene ...')
        group, members = raw.split(':', 1); safe(group, 'SOG ID')
        members = members.split()
        if group in found or not members or len(set(members)) != len(members) or set(members) & used or set(members) - set(genes):
            raise PipelineError('Duplicate SOG/gene membership or missing protein IDs')
        found.add(group); used.update(members)
        yield group, members


def orthology_files(result):
    modern = sorted((result / 'Orthologs').glob('*.tsv.gz')) + sorted((result / 'Orthologs').glob('*.tsv'))
    if modern:
        return modern
    for directory in ('Orthologs', 'Orthologues'):
        files = sorted((result / directory).glob('*/*__v__*.tsv')) + sorted((result / directory).glob('*/*__v__*.tsv.gz'))
        if files:
            return files
    raise PipelineError('No supported native OrthoFinder ortholog tables; never substitute orthogroup membership for ortholog pairs')


def orthology_pairs(result, proteins, work, include_inparalogs):
    """Normalize modern compressed/per-pair native orthology to SOI's pair API."""
    for required in ('Orthogroups/Orthogroups.tsv', 'Species_Tree/SpeciesTree_rooted.txt', 'WorkingDirectory/SequenceIDs.txt'):
        file_info(result / required)
    ids = {}
    for line in (result / 'WorkingDirectory/SequenceIDs.txt').read_text().splitlines():
        if ': ' not in line:
            raise PipelineError('Malformed OrthoFinder SequenceIDs')
        internal, external = line.split(': ', 1)
        if internal in ids:
            raise PipelineError('Duplicate internal OrthoFinder ID')
        ids[internal] = external.strip()
    if len(set(ids.values())) != len(ids) or set(ids.values()) != set(proteins):
        raise PipelineError('WGDI and OrthoFinder must use the same representative protein ID set')
    native_sequences = {}
    for path in sorted((result / 'WorkingDirectory').glob('Species*.fa')):
        for internal, seq in sequences(path, protein=True).items():
            if internal not in ids or internal in native_sequences:
                raise PipelineError('Unexpected/duplicate native OrthoFinder protein')
            native_sequences[internal] = seq
    if set(native_sequences) != set(ids) or any(native_sequences[key] != proteins[ids[key]] for key in ids):
        raise PipelineError('OrthoFinder and WGDI representative protein sequences differ')
    known = set(proteins)
    db = sqlite3.connect(work / 'orthology.sqlite')
    try:
        db.execute('create table pairs (a text,b text,primary key(a,b))')
        for path in orthology_files(result):
            with text_open(path) as handle:
                reader = csv.reader(handle, delimiter='\t'); header = next(reader, [])
                combined = len(header) == 4 and header[0] == 'Orthogroup' and header[1] == 'Species' and header[3] == 'Orthologs'
                if not combined and (len(header) != 3 or header[0] != 'Orthogroup'):
                    raise PipelineError(f'Unknown native ortholog table header: {path}')
                for row in reader:
                    if len(row) != len(header):
                        raise PipelineError('Malformed ortholog table row')
                    left, right = row[-2:]
                    left = [v.strip() for v in left.split(',') if v.strip()]
                    right = [v.strip() for v in right.split(',') if v.strip()]
                    if not left or not right or set(left + right) - known or len(set(left)) != len(left) or len(set(right)) != len(right):
                        raise PipelineError('Empty, unknown or repeated native ortholog members')
                    left_taxon = header[2] if combined else header[1]
                    right_taxon = row[1] if combined else header[2]
                    if left_taxon == right_taxon or any(not g.startswith(left_taxon + '|') for g in left) or any(not g.startswith(right_taxon + '|') for g in right):
                        raise PipelineError('Native ortholog species columns disagree with namespaced genes')
                    pairs = itertools.product(left, right)
                    if include_inparalogs:
                        pairs = itertools.chain(pairs, itertools.combinations(left, 2), itertools.combinations(right, 2))
                    db.executemany('insert or ignore into pairs values (?,?)', (tuple(sorted(p)) for p in pairs))
        db.commit()
        count = db.execute('select count(*) from pairs').fetchone()[0]
        if not count:
            raise PipelineError('No orthology pairs recovered; refuse a silent zero-OI analysis')
        with (work / 'orthology.pairs.tsv').open('w') as handle:
            for left, right in db.execute('select a,b from pairs order by a,b'):
                handle.write(left + '\t' + right + '\n')
        return dict(pairs=count, include_inparalogs=include_inparalogs)
    finally:
        db.close()
