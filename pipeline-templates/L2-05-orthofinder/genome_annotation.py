"""Strict, disk-backed GFF3 hierarchy and strand/phase-aware sequence extraction.

Canonical gene -> transcript -> exon/CDS models are supported. Unsupported
annotation exceptions are reported, never repaired or inferred from ID suffixes.
"""
from __future__ import annotations
import gzip,json,re,sqlite3
from pathlib import Path
from urllib.parse import unquote
from Bio.Data import CodonTable
from Bio.Seq import Seq
from workflow_io import PipelineError

ALIASES={'SO:0000704':'gene','SO:0000234':'mRNA','SO:0000147':'exon','SO:0000316':'CDS','pseudogene':'gene'}
RNA={'mRNA','transcript','primary_transcript','ncRNA','lncRNA','lnc_RNA','tRNA','rRNA','snRNA','snoRNA','miRNA','antisense_RNA'}
DNA=set('ACGTRYSWKMBDHVN')


def text_open(path):
    return gzip.open(path,'rt',encoding='utf-8') if str(path).endswith('.gz') else Path(path).open(encoding='utf-8')


def decoded(value):
    if re.search(r'%(?![0-9A-Fa-f]{2})',value):raise PipelineError('Malformed percent escape in GFF3')
    value=unquote(value,errors='strict')
    if not value or any(ord(c)<32 or ord(c)==127 for c in value):raise PipelineError('Empty/control-character annotation identifier/value')
    return value


def attributes(text):
    if text=='.':return {}
    result={}
    for field in text.rstrip(';').split(';'):
        key,sep,value=field.partition('=')
        if not sep or not key or not value or key in result:raise PipelineError('Require unique GFF3 key=value attributes; GTF/GFF2 is not supported')
        result[key]=[decoded(v) for v in value.split(',')]
    return result


def parse_gff(path,database,lengths):
    db=sqlite3.connect(database);db.row_factory=sqlite3.Row
    db.executescript('''CREATE TABLE features(line INTEGER PRIMARY KEY,id TEXT,kind TEXT,seqid TEXT,
        start INTEGER,end INTEGER,strand TEXT,phase TEXT,attrs TEXT);
        CREATE TABLE ids(id TEXT PRIMARY KEY,kind TEXT,seqid TEXT,strand TEXT,parents TEXT);
        CREATE TABLE parents(line INTEGER,parent TEXT);
        CREATE INDEX parent_index ON parents(parent);
        CREATE INDEX parent_line ON parents(line);
        CREATE INDEX feature_id ON features(id);
        CREATE INDEX feature_kind ON features(kind,seqid,start);''')
    with text_open(path) as handle:
        for number,line in enumerate(handle,1):
            if line.startswith('##FASTA'):break
            if not line.strip() or line.startswith('#'):continue
            f=line.rstrip('\r\n').split('\t')
            if len(f)!=9:raise PipelineError(f'GFF3 needs nine tab-separated columns at line {number}')
            chrom=decoded(f[0]);kind=ALIASES.get(f[2],f[2]);start,end=int(f[3]),int(f[4]);attrs=attributes(f[8])
            if f[2]=='pseudogene':attrs.setdefault('pseudo',['true'])
            if chrom not in lengths or not 1<=start<=end<=lengths[chrom]:raise PipelineError(f'Annotation/FASTA coordinate mismatch at line {number}')
            ident=attrs.get('ID',[None])
            if len(ident)!=1:raise PipelineError('One feature ID required')
            ident=ident[0];parents=attrs.get('Parent',[])
            if len(parents)!=len(set(parents)):raise PipelineError('Repeated Parent relationship')
            if kind in ('gene',*RNA) and ident is None:raise PipelineError(f'Gene/transcript ID missing at line {number}')
            if kind=='CDS' and f[7] not in ('0','1','2'):raise PipelineError(f'Explicit CDS phase required at line {number}')
            if kind in ('CDS','exon') and not parents:raise PipelineError(f'Parent missing at line {number}')
            if ident is not None:
                old=db.execute('SELECT * FROM ids WHERE id=?',(ident,)).fetchone()
                definition=(kind,chrom,f[6],json.dumps(sorted(parents)))
                if old:
                    if kind not in ('CDS','exon') or tuple(old)[1:]!=definition:
                        raise PipelineError(f'Ambiguous/repeated feature ID {ident}')
                else:db.execute('INSERT INTO ids VALUES(?,?,?,?,?)',(ident,*definition))
            db.execute('INSERT INTO features VALUES(?,?,?,?,?,?,?,?,?)',
                       (number,ident,kind,chrom,start,end,f[6],f[7],json.dumps(attrs)))
            db.executemany('INSERT INTO parents VALUES(?,?)',[(number,p) for p in parents])
    orphan=db.execute('SELECT p.parent FROM parents p LEFT JOIN ids i ON i.id=p.parent WHERE i.id IS NULL LIMIT 1').fetchone()
    if orphan:raise PipelineError('Unknown GFF3 Parent: '+orphan[0])
    if not db.execute("SELECT 1 FROM features WHERE kind='gene' LIMIT 1").fetchone():raise PipelineError('No explicit gene features in GFF3')
    db.commit();return db


def children(db,parent):
    return [dict(r) for r in db.execute('SELECT f.* FROM parents p JOIN features f ON f.line=p.line WHERE p.parent=? ORDER BY f.start,f.end,f.line',(parent,))]


def parent_ids(db,feature):
    return [r[0] for r in db.execute('SELECT parent FROM parents WHERE line=? ORDER BY parent',(feature['line'],))]


def intervals(parts,label):
    ordered=sorted(parts,key=lambda p:(p['start'],p['end']))
    for i,p in enumerate(ordered):
        if i and p['start']<=ordered[i-1]['end']:raise PipelineError('Overlapping/duplicate '+label+' segments; annotation exception needs resolution')
    return ordered


def transcripts(db,gene):
    found=[]
    for child in children(db,gene['id']):
        if child['kind'] in ('CDS','exon'):raise PipelineError('Direct gene→exon/CDS model lacks an explicit transcript hierarchy')
        parts=children(db,child['id']) if child['id'] else []
        if child['kind'] not in RNA and not any(p['kind'] in ('CDS','exon') for p in parts):continue
        if parent_ids(db,child)!=[gene['id']]:raise PipelineError('Transcript needs exactly one explicit gene parent')
        exons=intervals([p for p in parts if p['kind']=='exon'],'exon')
        cds=intervals([p for p in parts if p['kind']=='CDS'],'CDS')
        if gene['strand'] not in ('+','-') or child['strand']!=gene['strand'] or child['seqid']!=gene['seqid']:
            raise PipelineError('Gene/transcript strand or chromosome mismatch')
        if not gene['start']<=child['start']<=child['end']<=gene['end']:raise PipelineError('Transcript outside the declared gene span')
        for p in exons+cds:
            if p['strand']!=child['strand'] or p['seqid']!=child['seqid'] or not child['start']<=p['start']<=p['end']<=child['end']:
                raise PipelineError('Segment chromosome/strand/bounds disagree with transcript')
        for p in cds:
            if exons and not any(e['start']<=p['start']<=p['end']<=e['end'] for e in exons):raise PipelineError('CDS segment is not contained in an exon')
        found.append(dict(feature=child,exons=exons,cds=cds,cds_length=sum(p['end']-p['start']+1 for p in cds),
                          transcript_length=sum(p['end']-p['start']+1 for p in exons) if exons else None))
    if not found:raise PipelineError('Gene has no supported explicit transcripts')
    return found


def splice(sequence,parts,strand):
    order=sorted(parts,key=lambda p:p['start'],reverse=strand=='-')
    result=[]
    for p in order:
        piece=sequence[p['start']-1:p['end']]
        result.append(str(piece.reverse_complement() if strand=='-' else piece))
    return ''.join(result).upper()


def selected_sequences(model,gene,sequence,code):
    feature=model['feature'];segments=model['cds'];strand=feature['strand']
    if not segments:raise PipelineError('Selected coding representative has no CDS; shorter isoform will not be substituted')
    table=CodonTable.unambiguous_dna_by_id[code]
    if set(table.stop_codons)&set(table.forward_table):raise PipelineError('Context-dependent genetic code needs a separate adapter')
    protein_ids=set();phase_rows=[];length=0;exceptions=[]
    for part in [gene,feature,*segments]:
        attrs=json.loads(part['attrs'])
        for key in ('exception','transl_except'):
            if key in attrs:exceptions.append(dict(source_line=part['line'],attribute=key,values=attrs[key]))
        if any(k in attrs for k in ('start_range','end_range','ribosomal_slippage')) or any(
                str(v).lower()=='true' for k in ('partial','pseudo') for v in attrs.get(k,[])):
            raise PipelineError('Partial/pseudo/exceptional annotation requires explicit resolution')
        if 'transl_table' in attrs and attrs['transl_table']!=[str(code)]:raise PipelineError('Annotation transl_table disagrees with confirmed genetic code')
        protein_ids.update(attrs.get('protein_id',[]))
    if len(protein_ids)>1:raise PipelineError('Multiple protein products within one selected transcript')
    for part in sorted(segments,key=lambda p:p['start'],reverse=strand=='-'):
        expected=(3-length%3)%3
        if int(part['phase'])!=expected:raise PipelineError(f'CDS phase mismatch: line {part["line"]}, expected {expected}; no phase trimming/repair')
        phase_rows.append(dict(start=part['start'],end=part['end'],phase=int(part['phase']),source_line=part['line']))
        length+=part['end']-part['start']+1
    mrna=splice(sequence,model['exons'],strand) if model['exons'] else None
    cds=splice(sequence,segments,strand)
    if (mrna is not None and set(mrna)-DNA) or set(cds)-DNA:raise PipelineError('Unsupported genomic nucleotide in selected sequence')
    if len(cds)%3:raise PipelineError('Selected CDS length is not divisible by three')
    protein=str(Seq(cds).translate(table=code));terminal=protein.endswith('*')
    if not protein:raise PipelineError('Selected CDS has an empty translation')
    internal=[i+1 for i,aa in enumerate(protein) if aa=='*' and not (terminal and i==len(protein)-1)]
    return mrna,cds,protein,dict(terminal_stop=terminal,internal_stop_positions=internal,
        annotation_translation_exceptions=exceptions,ambiguous_amino_acids=protein.count('X'),
        start_is_table_start=cds[:3] in table.start_codons,phase_segments=phase_rows,
        source_protein_ids=sorted(protein_ids),source_cds_ids=sorted({p['id'] for p in segments if p['id']}))
