"""RNA read-manifest and FASTQ validation shared by L1 QC and L2 assembly."""
from contextlib import contextmanager
import gzip
from itertools import zip_longest
from pathlib import Path
import re
from Bio.SeqIO.QualityIO import FastqGeneralIterator
from workflow_io import PipelineError, file_info, read_tsv
DNA=set('ACGTRYSWKMBDHVN')
Q20=bytes(int(x>=53) for x in range(256))
Q30=bytes(int(x>=63) for x in range(256))

@contextmanager
def fasta_stream(path):
    p = Path(path)
    with p.open('rb') as probe:
        compressed = probe.read(2)==b'\x1f\x8b'
    with (gzip.open(p,'rt') if compressed else p.open()) as f:
        yield f


def fastq_iter(path):
    with fasta_stream(path) as f:
        yield from FastqGeneralIterator(f)


def read_metrics(paths):
    stats = dict(reads=0,bases=0,gc_bases=0,q20_bases=0,q30_bases=0)
    for records in zip_longest(*(fastq_iter(p) for p in paths)):
        if any(r is None for r in records):
            raise PipelineError('Paired FASTQ record counts differ')
        ids = []
        for mate,(title,seq,qual) in enumerate(records,1):
            pieces = title.split()
            name = pieces[0]
            if len(paths)==2:
                if re.search(r'/[12]$',name):
                    if not name.endswith('/'+str(mate)):
                        raise PipelineError('FASTQ mate direction differs from manifest')
                    name = name[:-2]
                if len(pieces)>1 and re.match(r'^[12]:',pieces[1]) and not pieces[1].startswith(str(mate)+':'):
                    raise PipelineError('Illumina mate direction differs from manifest')
            ids.append(name)
            seq = seq.upper()
            if not seq or not set(seq)<=DNA or any(ord(q)<33 or ord(q)>126 for q in qual):
                raise PipelineError('Invalid FASTQ sequence/quality')
            stats['reads'] += 1; stats['bases'] += len(seq)
            stats['gc_bases'] += seq.count('G')+seq.count('C')
            scores = qual.encode('ascii')
            stats['q20_bases'] += scores.translate(Q20).count(1)
            stats['q30_bases'] += scores.translate(Q30).count(1)
        if len(set(ids))!=1:
            raise PipelineError('Paired FASTQ identifiers differ')
    if not stats['reads']:
        raise PipelineError('Empty FASTQ input/output')
    for key in ('gc','q20','q30'):
        stats[key+'_fraction'] = stats[key+'_bases']/stats['bases']
    return stats


def load_samples(path, out):
    rows = read_tsv(path,('sample','data_type','layout','r1','r2'))
    seen = set()
    for r in rows:
        if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*',r['sample']) or r['sample'] in seen:
            raise PipelineError('Sample IDs must be unique safe ASCII labels')
        seen.add(r['sample'])
        if r['data_type'].lower() not in ('rna-seq','rna_seq'):
            raise PipelineError('Only confirmed RNA-seq samples can enter this pipeline; WGS is not accepted')
        if r['layout'] not in ('paired','single') or (r['layout']=='single' and r['r2']):
            raise PipelineError('Use layout=paired/single; single-end r2 must be empty')
        strand = r.get('strandedness','')
        if strand not in (('', 'RF','FR') if r['layout']=='paired' else ('','F','R')):
            raise PipelineError('Strandedness must match layout; empty means unstranded')
        r['strandedness'] = strand
        sources = []
        for key in (('r1','r2') if r['layout']=='paired' else ('r1',)):
            if not r[key]: raise PipelineError(f'Missing {key}: {r["sample"]}')
            p = Path(r[key]); p = (p if p.is_absolute() else path.parent/p).resolve(strict=True)
            if p==out or out in p.parents:
                raise PipelineError('Raw inputs must stay outside the output directory')
            sources.append(file_info(p))
        if len({s['path'] for s in sources})!=len(sources):
            raise PipelineError('R1 and R2 must be different files')
        r['sources'] = sources
    return rows
