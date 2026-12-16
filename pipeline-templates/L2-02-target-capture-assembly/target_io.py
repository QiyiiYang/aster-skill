"""Validated QC inputs, explicit reference loci and unaligned L3 exports."""
from collections import Counter, defaultdict
from pathlib import Path
import re
import sys
from Bio import SeqIO

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from workflow_io import PipelineError, read_tsv, write_tsv
from read_handoff import label, qc_sample, samples

DNA=set('ACGTRYSWKMBDHVN')

def fasta(path,protein=False):
    seen=set(); count=0
    with Path(path).open(encoding='utf-8') as handle:
        first=next((line for line in handle if line.strip()),'')
        if not first.startswith('>'): raise PipelineError(f'FASTA header required: {path}')
        handle.seek(0)
        for rec in SeqIO.parse(handle,'fasta'):
            seq=str(rec.seq)
            alphabet=set('ACDEFGHIKLMNPQRSTVWYBXZJUO') if protein else DNA
            if not rec.id or rec.id in seen or not seq or not set(seq.upper())<=alphabet:
                raise PipelineError(f'Invalid/duplicate/empty FASTA record: {path}: {rec.id}')
            if not protein and not set(seq.upper())&set('ACGT'):
                raise PipelineError(f'No resolved bases: {path}: {rec.id}')
            seen.add(rec.id); count+=1
            yield rec.id,seq,rec.description
    if not count: raise PipelineError(f'Empty FASTA: {path}')






def references(path,kind,rule,map_path=None):
    mapping={}
    if map_path:
        rows=read_tsv(map_path,('reference_id','locus'))
        for r in rows:
            if r['reference_id'] in mapping: raise PipelineError('Duplicate reference ID in locus map')
            mapping[r['reference_id']]=label(r['locus'],'locus')
    records=[]; used=set()
    for number,(name,seq,_) in enumerate(fasta(path,kind=='protein'),1):
        if map_path and name not in mapping: raise PipelineError(f'Reference absent from locus map: {name}')
        locus=mapping.get(name,name.rsplit('-',1)[-1] if rule=='last-hyphen' else name)
        label(locus,'locus'); used.add(name)
        records.append(dict(original_id=name,id=f'ref{number:06d}-{locus}',locus=locus,sequence=seq))
    if map_path and used!=set(mapping): raise PipelineError('Locus map has IDs absent from reference FASTA')
    return records


def write_prepared(work,rows,refs):
    fields=['sample','taxon','data_type','layout','r1','r2','qc_report','qc_status']
    write_tsv(work/'sample_list.tsv',fields,[{key:r.get(key,'unspecified' if key=='data_type' else 'paired') for key in fields} for r in rows])
    write_tsv(work/'probe_map.tsv',['reference_id','original_id','locus'],[
        dict(reference_id=r['id'],original_id=r['original_id'],locus=r['locus']) for r in refs])
    (work/'probes_split').mkdir()
    with (work/'reference.fa').open('w') as merged:
        for rec in refs:
            text=f'>{rec["id"]}\n{rec["sequence"]}\n'; merged.write(text)
            with (work/'probes_split'/(rec['locus']+'.fasta')).open('a') as split: split.write(text)
    return dict(samples=len(rows),loci=len({r['locus'] for r in refs}),references=len(refs))


def native_captus(root,sample,modes,loci):
    for base,filename in (('cds','NUC_coding_NT.fna'),('supercontig','NUC_genes.fna')):
        selected=[m for m in modes if m.removesuffix('_family')==base]
        if not selected: continue
        files=list(root.glob(f'{sample}__captus-ext/01_coding_NUC/{filename}'))
        if len(files)!=1: raise PipelineError(f'Expected one CAPTUS {filename} for {sample}')
        grouped=defaultdict(dict)
        for identifier,seq,desc in fasta(files[0]):
            prefix=sample+'__'
            if not identifier.startswith(prefix): raise PipelineError('CAPTUS returned another sample')
            bits=identifier[len(prefix):].split('__'); locus=bits[0]
            if locus not in loci or len(bits)>2: raise PipelineError('Unexpected CAPTUS locus/header')
            hit=re.search(r'\[hit=(\d+)\]',desc)
            rank=int(bits[1]) if len(bits)==2 and bits[1].isdigit() else int(hit[1]) if hit else 0
            if len(bits)==2 and (not bits[1].isdigit() or (hit and int(hit[1])!=rank)):
                raise PipelineError('CAPTUS header/hit ranks disagree')
            if rank in grouped[locus]: raise PipelineError('Duplicate CAPTUS copy rank')
            grouped[locus][rank]=(identifier,seq)
        for mode in selected:
            for locus,copies in sorted(grouped.items()):
                if not mode.endswith('_family') and 0 not in copies: raise PipelineError('CAPTUS primary rank 00 is absent')
                chosen=sorted(copies) if mode.endswith('_family') else [0]
                for rank in chosen:
                    identifier,seq=copies[rank]
                    yield dict(mode=mode,locus=locus,original_id=identifier,sequence=seq,source=str(files[0].relative_to(root)))


def native_hybpiper(root,sample,modes,loci):
    for mode in modes:
        folder=root/mode
        files=sorted(p for p in folder.iterdir() if p.suffix.lower() in ('.fasta','.fa','.fna')) if folder.is_dir() else []
        if not files: raise PipelineError(f'Missing HybPiper export: {mode}')
        for path in files:
            suffix='_paralogs_all' if mode=='cds_family' and path.stem.endswith('_paralogs_all') else ''
            locus=path.stem.removesuffix(suffix) if suffix else path.stem
            if locus not in loci: raise PipelineError(f'Unknown HybPiper locus: {locus}')
            for identifier,seq,_ in fasta(path):
                valid=identifier==sample or (mode.endswith('_family') and identifier.startswith(sample+'.') and
                    (identifier[len(sample)+1:]=='main' or identifier[len(sample)+1:].isdigit()))
                if not valid: raise PipelineError(f'Unknown HybPiper sample/copy ID: {identifier}')
                yield dict(mode=mode,locus=locus,original_id=identifier,sequence=seq,source=str(path.relative_to(root)))


def native_gm(root,modes,loci):
    for report in root.rglob('failed_samples.tsv'):
        lines=[s for s in report.read_text().splitlines() if s.strip()]
        if len(lines)>1: raise PipelineError(f'GeneMiner2 reported failed samples: {report}')
    folders=[root] if root.name=='contigs_all' else list(root.rglob('contigs_all'))
    if len(folders)!=1: raise PipelineError('Expected exactly one GeneMiner2 contigs_all directory per sample')
    files=sorted(p for p in folders[0].iterdir() if p.suffix.lower() in ('.fa','.fna','.fasta'))
    if not files: raise PipelineError('GeneMiner2 returned zero recovered contigs')
    for path in files:
        if path.stem not in loci: raise PipelineError(f'Unknown GeneMiner2 locus: {path.stem}')
        for identifier,seq,_ in fasta(path):
            for mode in modes:
                yield dict(mode=mode,locus=path.stem,original_id=identifier,sequence=seq,source=str(path.relative_to(root)))


def normalize_sample(work,sample,records,modes):
    counts=Counter(); seen=set(); table=[]
    (work/'normalized').mkdir()
    for rec in records:
        key=(rec['mode'],rec['locus']); counts[key]+=1
        unique=(*key,rec['original_id'])
        if unique in seen: raise PipelineError('Duplicate candidate across native files')
        seen.add(unique)
        if not rec['mode'].endswith('_family') and counts[key]>1:
            raise PipelineError('Multiple candidates in one-per-sample mode; choose a family mode or review explicitly')
        identifier=f'{sample}|{rec["locus"]}|copy{counts[key]:03d}'
        with (work/'normalized'/(rec['mode']+'.fasta')).open('a') as f:
            f.write(f'>{identifier}\n{rec["sequence"]}\n')
        table.append(dict(mode=rec['mode'],locus=rec['locus'],normalized_id=identifier,
                          original_id=rec['original_id'],source=rec['source'],copy=counts[key]))
    if any(not any(key[0]==mode for key in counts) for mode in modes):
        raise PipelineError('A requested mode recovered no sequences for this sample')
    write_tsv(work/'sequence_map.tsv',['mode','locus','normalized_id','original_id','source','copy'],table)
    return {mode:sum(n for (m,_),n in counts.items() if m==mode) for mode in modes}


def export_loci(work,rows,sample_root,modes,loci,native_roots=None,cancel_event=None):
    mapping=[]; occupancy=Counter(); summaries=[]; handles=set()
    for row in rows:
        sample=row['sample']; native=sample_root/sample
        meta=read_tsv(native/'sequence_map.tsv',('mode','locus','normalized_id','original_id','source','copy'))
        by_id={(r['mode'],r['normalized_id']):r for r in meta}
        for mode in modes:
            directory=work/'per_locus'/mode; directory.mkdir(parents=True,exist_ok=True)
            for identifier,seq,_ in fasta(native/'normalized'/(mode+'.fasta')):
                if cancel_event is not None and cancel_event.is_set(): raise PipelineError('Target export cancelled')
                rec=by_id[(mode,identifier)]; locus=rec['locus']
                output_id=identifier if mode.endswith('_family') else sample
                key=(mode,locus,output_id)
                if key in handles: raise PipelineError('Duplicate public sequence ID in a locus')
                handles.add(key); occupancy[(sample,mode,locus)]+=1
                with (directory/(locus+'.fasta')).open('a') as f: f.write(f'>{output_id}\n{seq}\n')
                mapping.append(dict(mode=mode,locus=locus,record_id=output_id,sample=sample,taxon=row['taxon'],
                    copy=rec['copy'],original_id=rec['original_id'],
                    native_file=str((native_roots[sample] if native_roots else native/'native')/rec['source'])))
    fields=['mode','locus','record_id','sample','taxon','copy','original_id','native_file']
    write_tsv(work/'sequence_map.tsv',fields,mapping)
    write_tsv(work/'sample_map.tsv',['sample','taxon'],[dict(sample=r['sample'],taxon=r['taxon']) for r in rows])
    write_tsv(work/'gene_to_sample.tsv',['gene','sample','taxon'],[
        dict(gene=gene,sample=sample,taxon=taxon) for gene,sample,taxon in sorted({(r['record_id'],r['sample'],r['taxon']) for r in mapping})])
    write_tsv(work/'occupancy.tsv',['sample','mode','locus','copies','status'],[
        dict(sample=r['sample'],mode=m,locus=l,copies=occupancy[(r['sample'],m,l)],
             status='recovered' if occupancy[(r['sample'],m,l)] else 'not_recovered') for r in rows for m in modes for l in sorted(loci)])
    for mode in modes:
        for locus in sorted(loci):
            present={r['sample'] for r in rows if occupancy[(r['sample'],mode,locus)]}
            if present: summaries.append(dict(mode=mode,locus=locus,taxa=len(present),expected_taxa=len(rows),
                copies=sum(occupancy[(r['sample'],mode,locus)] for r in rows),sequence_type='nucleotide',
                copy_state='multiple_candidates' if mode.endswith('_family') else 'one_per_sample'))
    write_tsv(work/'loci.tsv',['mode','locus','taxa','expected_taxa','copies','sequence_type','copy_state'],summaries)
    return dict(loci=len(summaries),sequences=len(mapping),samples=len(rows))

