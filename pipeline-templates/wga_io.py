"""Strict s-row MAF parsing, disk-backed coordinate reuse and lossless WGA maps."""
from __future__ import annotations

from collections import Counter, OrderedDict
from dataclasses import dataclass
import csv
import gzip
from pathlib import Path
import re
import sqlite3

from workflow_io import PipelineError, atomic_json

DNA = frozenset('ACGTRYSWKMBDHVNacgtryswkmbdhvn-')
NAME = re.compile(r'[A-Za-z][A-Za-z0-9_-]*\Z')
NONGAP = re.compile(r'[^-]+')


def sample_names(path):
    from workflow_io import read_tsv
    rows = read_tsv(path, ['sample'])
    names = [r['sample'] for r in rows]
    if len(set(names)) != len(names) or any(not NAME.fullmatch(n) for n in names):
        raise PipelineError('Unique sample names must match [A-Za-z][A-Za-z0-9_-]* (MAF uses sample.contig)')
    return names


def text_input(path):
    return gzip.open(path, 'rt', encoding='ascii') if str(path).endswith('.gz') else Path(path).open(encoding='ascii')


@dataclass(frozen=True)
class Row:
    source: str
    start: int
    size: int
    strand: str
    total: int
    text: str

    @property
    def sample(self): return self.source.split('.', 1)[0]

    @property
    def contig(self): return self.source.split('.', 1)[1]

    @property
    def forward(self): return self.start if self.strand == '+' else self.total - self.start - self.size


@dataclass(frozen=True)
class Block:
    ordinal: int
    attributes: str
    rows: tuple

    @property
    def width(self): return len(self.rows[0].text)


def maf_blocks(path, reference, samples):
    """Validate single-homolog MAF; ancillary i/e/q records need an explicit adapter."""
    cohort = set(samples)
    if reference not in cohort:
        raise PipelineError('Reference must be in the explicit sample cohort')
    rows = []; attributes = None; ordinal = 0; source_sizes = {}; header = False

    def finish():
        nonlocal ordinal
        if attributes is None: return None
        if not rows: raise PipelineError('Empty MAF block')
        if rows[0].sample != reference or rows[0].strand != '+':
            raise PipelineError('Every block must start with a forward-strand reference row')
        if len({r.sample for r in rows}) != len(rows):
            raise PipelineError('At most one row per sample per block, including different contigs')
        if len({len(r.text) for r in rows}) != 1 or not rows[0].text:
            raise PipelineError('MAF rows must have the same nonzero alignment width')
        ordinal += 1
        return Block(ordinal, attributes, tuple(rows))

    with text_input(path) as handle:
        for number, line in enumerate(handle, 1):
            fields = line.split()
            if not fields: continue
            if fields[0].startswith('#'):
                if fields[0]=='##maf' and 'version=1' in fields[1:]: header = True
                continue
            if not header: raise PipelineError('MAF version=1 header required')
            if fields[0] == 'a':
                block = finish()
                if block is not None: yield block
                attributes = line.strip()[1:].strip(); rows = []
            elif fields[0] == 's':
                if attributes is None or len(fields) != 7:
                    raise PipelineError(f'Malformed MAF row at line {number}')
                _, source, start, size, strand, total, text = fields
                if '.' not in source or not source.split('.', 1)[1] or source.split('.', 1)[0] not in cohort:
                    raise PipelineError(f'Unknown sample/invalid source: {source}')
                try: start, size, total = int(start), int(size), int(total)
                except ValueError as exc: raise PipelineError('Noninteger MAF coordinates') from exc
                if strand not in ('+', '-') or not 0 <= start <= start + size <= total or total <= 0:
                    raise PipelineError(f'Invalid MAF coordinate/strand: {source}')
                if set(text) - DNA or len(text) - text.count('-') != size:
                    raise PipelineError(f'Invalid MAF DNA/size: {source}')
                if source in source_sizes and source_sizes[source] != total:
                    raise PipelineError(f'Inconsistent source length: {source}')
                source_sizes[source] = total
                rows.append(Row(source, start, size, strand, total, text))
            else:
                raise PipelineError(f'Unsupported MAF record {fields[0]!r}; supply s-row-only single MAF')
        block = finish()
        if block is not None: yield block
    if not ordinal: raise PipelineError('MAF has no nonempty alignment blocks')


def coordinate_audit(path, reference, samples, database, bed):
    """Index intervals on disk; calculate the union covered >=2 times on either strand."""
    database = Path(database)
    if database.exists(): raise PipelineError('Coordinate audit database must be new')
    connection = sqlite3.connect(database)
    connection.execute('PRAGMA temp_store=FILE')
    connection.execute('CREATE TABLE spans(source TEXT, start INTEGER, end INTEGER)')
    blocks = columns = 0; stats = {s: Counter() for s in samples}; contigs = Counter()
    try:
        for block in maf_blocks(path, reference, samples):
            blocks += 1; columns += block.width; contigs[block.rows[0].contig] += block.width
            present = {r.sample: r for r in block.rows}
            for sample in samples:
                if sample not in present: stats[sample]['-'] += block.width; continue
                row = present[sample]; stats[sample].update(row.text.upper())
                if row.size:
                    connection.execute('INSERT INTO spans VALUES(?,?,?)', (row.source, row.forward, row.forward + row.size))
            if blocks % 10000 == 0: connection.commit()
        connection.execute('CREATE INDEX spans_order ON spans(source,start,end)'); connection.commit()
        reused = Counter(); intervals = 0; current = None; frontier = -1; pending = None
        with gzip.open(bed, 'wt') as output:
            def flush():
                nonlocal intervals
                if pending is not None:
                    output.write(f'{current}\t{pending[0]}\t{pending[1]}\n')
                    reused[current.split('.', 1)[0]] += pending[1] - pending[0]; intervals += 1
            for source, start, end in connection.execute('SELECT source,start,end FROM spans ORDER BY source,start,end'):
                if source != current:
                    flush(); current = source; frontier = -1; pending = None
                if start < frontier:
                    overlap = (start, min(end, frontier))
                    if pending is not None and overlap[0] <= pending[1]:
                        pending = (pending[0], max(pending[1], overlap[1]))
                    else: flush(); pending = overlap
                frontier = max(frontier, end)
            flush()
        per_sample = {}
        for sample, counts in stats.items():
            acgt = sum(counts[x] for x in 'ACGT')
            per_sample[sample] = dict(acgt=acgt, n=counts['N'], gap=counts['-'],
                                      iupac=sum(counts[x] for x in 'RYSWKMBDHV'),
                                      gap_n_fraction=(counts['-'] + counts['N']) / columns,
                                      reused_unique_bp=reused[sample])
        query = sum(n for s, n in reused.items() if s != reference)
        return dict(blocks=blocks, alignment_columns=columns, reference=reference,
                    reference_sequences=dict(contigs), per_sample=per_sample,
                    query_reused_unique_bp=query, reference_reused_unique_bp=reused[reference],
                    reused_intervals=intervals, coordinate_convention='original forward, 0-based half-open',
                    evaluation_state='pending')
    finally: connection.close()


class AppendFiles:
    """Bound file descriptors while writing sample/contig sequence spools."""
    def __init__(self): self.files = OrderedDict()
    def write(self, path, value):
        if path not in self.files:
            if len(self.files) >= 32: self.files.popitem(last=False)[1].close()
            self.files[path] = path.open('a', encoding='ascii')
        self.files.move_to_end(path); self.files[path].write(value)
    def close(self):
        for handle in self.files.values(): handle.close()
        self.files.clear()


def convert_maf(path, reference, samples, sequences, work, final, dataset):
    """Stream contig FASTAs and RLE maps; never fill unaligned physical intervals."""
    work, final = Path(work), Path(final)
    fasta_dir = work/'alignments'; fasta_dir.mkdir()
    spool = work/'sequence_spools'; spool.mkdir()
    units = {name: dict(locus=f'unit{i:06d}', columns=0, blocks=0, last_end=-1, left=None, pending=[])
             for i, name in enumerate(sequences, 1)}
    writer = AppendFiles(); observed = set()
    fields = ['locus','sample','alignment_start0','alignment_end0','genome_sequence','genome_start0','genome_end0','strand','source_block']
    try:
        with gzip.open(work/'genome_maps.tsv.gz','wt') as maps, gzip.open(work/'block_maps.tsv.gz','wt') as blocks, gzip.open(work/'reference_gap_anchors.tsv.gz','wt') as anchors:
            mw = csv.writer(maps, delimiter='\t',lineterminator='\n'); mw.writerow(fields)
            bw = csv.writer(blocks,delimiter='\t',lineterminator='\n')
            bw.writerow(['locus','source_block','alignment_start0','alignment_end0','source_attributes'])
            aw = csv.writer(anchors,delimiter='\t',lineterminator='\n')
            aw.writerow(['locus','alignment_start0','alignment_end0','reference_sequence','left_reference_pos0','right_reference_pos0'])
            for block in maf_blocks(path, reference, samples):
                ref = block.rows[0]; observed.add(ref.contig)
                if ref.contig not in units: continue
                unit = units[ref.contig]; offset = unit['columns']; locus = unit['locus']
                unit['reference_bp'] = ref.total
                if ref.start < unit['last_end']: raise PipelineError('Reference blocks overlap or are out of physical order')
                unit['last_end'] = ref.start + ref.size
                present = {r.sample:r for r in block.rows}
                for sample in samples:
                    writer.write(spool/f'{locus}.{sample}', present[sample].text if sample in present else '-'*block.width)
                for row in block.rows:
                    used = 0
                    for run in NONGAP.finditer(row.text):
                        size = run.end()-run.start()
                        start = row.start+used if row.strand=='+' else row.total-row.start-used-size
                        mw.writerow([locus,row.sample,offset+run.start(),offset+run.end(),row.contig,start,start+size,row.strand,block.ordinal]); used += size
                    if used != row.size: raise PipelineError('RLE map failed ungapped-base conservation')
                # Track anchors across block boundaries without inventing coordinates for reference gaps.
                used = 0
                for run in re.finditer(r'-+|[^-]+', ref.text):
                    if ref.text[run.start()] == '-':
                        unit['pending'].append((offset+run.start(),offset+run.end(),unit['left']))
                    else:
                        first = ref.start+used
                        for a,b,left in unit['pending']: aw.writerow([locus,a,b,ref.contig,'' if left is None else left,first])
                        unit['pending'].clear(); used += run.end()-run.start(); unit['left']=ref.start+used-1
                bw.writerow([locus,block.ordinal,offset,offset+block.width,block.attributes])
                unit['columns'] += block.width; unit['blocks'] += 1
            for name, unit in units.items():
                for a,b,left in unit['pending']: aw.writerow([unit['locus'],a,b,name,'' if left is None else left,''])
    finally: writer.close()
    absent = set(sequences)-observed
    if absent: raise PipelineError(f'Selected reference sequences absent from MAF: {sorted(absent)}')
    from workflow_io import write_tsv
    alignments=[]; mapping=[]
    for name, unit in units.items():
        locus=unit['locus']
        if not unit['columns']: raise PipelineError('Selected reference sequence has no alignment columns')
        with (fasta_dir/f'{locus}.fasta').open('w') as output:
            for sample in samples:
                source=spool/f'{locus}.{sample}'
                if source.stat().st_size != unit['columns']: raise PipelineError('FASTA spool width mismatch')
                output.write('>'+sample+'\n')
                with source.open() as inp:
                    while chunk:=inp.read(80): output.write(chunk+'\n')
                source.unlink()  # owned, derived spool; all content is now in verified FASTA
                mapping.append(dict(locus=locus,record_id=sample,sample=sample))
        alignments.append(dict(dataset_id=dataset,locus=locus,path=str(final/'alignments'/f'{locus}.fasta'),
                               reference_sequence=name,alignment_columns=unit['columns'],source_blocks=unit['blocks']))
    spool.rmdir()
    write_tsv(work/'alignment_inputs.tsv',list(alignments[0]),alignments)
    write_tsv(work/'reference_lengths.tsv',['locus','reference_sequence','reference_bp'],
              [dict(locus=u['locus'],reference_sequence=name,reference_bp=u['reference_bp'])
               for name,u in units.items()])
    write_tsv(work/'sample_map.tsv',['sample'],[dict(sample=s) for s in samples])
    write_tsv(work/'sequence_map.tsv',['locus','record_id','sample'],mapping)
    # Explicit external-WGA statistics entry; no fake one-coordinate-per-column BED.
    write_tsv(work/'statistics_inputs.tsv',['dataset_id','locus','path','sequence_kind'],
              [dict(dataset_id=dataset,locus=r['locus'],path=r['path'],sequence_kind='nt') for r in alignments])
    atomic_json(work/'coordinate_contract.json',dict(reference=reference,coordinate_convention='original forward, 0-based half-open',
                maps='genome_maps.tsv.gz',reference_gaps='reference_gap_anchors.tsv.gz',
                unaligned_physical_intervals_filled=False,characters_preserved=True,wLCS=False,
                evaluation_state='pending',tree_ready=False))
    return dict(alignments=len(alignments),alignment_columns=sum(u['columns'] for u in units.values()),
                excluded_reference_sequences=sorted(observed-set(sequences)),evaluation_state='pending',tree_ready=False)
