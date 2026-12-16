"""Reference-coordinate masks, conservative sequence recovery and window exports."""
from bisect import bisect_right
from collections import Counter,defaultdict
import gzip
from itertools import groupby
import math
from pathlib import Path
import re
from Bio import SeqIO
from workflow_io import PipelineError, atomic_json, write_tsv

DNA=set('ACGTRYSWKMBDHVN')
CALLED=set('ACGTRYSWKMBDHV')


def safe(value):
    if not isinstance(value,str) or not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*',value):
        raise PipelineError(f'Unsafe sample/contig label: {value}')
    return value


def fasta_records(path):
    opener=gzip.open if str(path).endswith('.gz') else open
    seen=set()
    with opener(path,'rt') as handle:
        if not next((line for line in handle if line.strip()),'').startswith('>'):
            raise PipelineError(f'FASTA header required: {path}')
        handle.seek(0)
        for rec in SeqIO.parse(handle,'fasta'):
            seq=str(rec.seq).upper()
            if rec.id in seen or not seq or not set(seq)<=DNA: raise PipelineError('Duplicate/empty/invalid reference-coordinate FASTA')
            seen.add(rec.id); yield rec.id,seq
    if not seen: raise PipelineError('Empty FASTA')


def reference_lengths(path):
    return {safe(name):len(seq) for name,seq in fasta_records(path)}


def merged(intervals):
    result=[]
    for a,b in sorted(intervals):
        if result and a<=result[-1][1]: result[-1]=(result[-1][0],max(b,result[-1][1]))
        else: result.append((a,b))
    return result


def bed(path,lengths):
    values=defaultdict(list)
    if path:
        for line in Path(path).read_text().splitlines():
            if not line.strip() or line.startswith(('#','track','browser')): continue
            fields=line.split()
            if len(fields)<3 or fields[0] not in lengths: raise PipelineError('BED uses unknown contig/invalid columns')
            a,b=map(int,fields[1:3])
            if not 0<=a<b<=lengths[fields[0]]: raise PipelineError('BED interval out of reference bounds')
            values[fields[0]].append((a,b))
    return {c:merged(ranges) for c,ranges in values.items()}


def contains(intervals,pos):
    i=bisect_right(intervals,(pos,float('inf')))-1
    return i>=0 and intervals[i][0]<=pos<intervals[i][1]


def subtract(regions,excluded):
    result={}
    for c,ranges in regions.items():
        pieces=[]; removed=excluded.get(c,[]); j=0
        for a,b in ranges:
            while j<len(removed) and removed[j][1]<=a: j+=1
            start=a; k=j
            while k<len(removed) and removed[k][0]<b:
                x,y=removed[k]
                if x>start: pieces.append((start,min(x,b)))
                start=max(start,y); k+=1
            if start<b: pieces.append((start,b))
        result[c]=pieces
    return result


def write_bed(path,regions):
    with Path(path).open('w') as handle:
        for chrom,ranges in regions.items():
            for a,b in ranges: handle.write(f'{chrom}\t{a}\t{b}\n')


def runs(positions):
    start=previous=None
    for pos in positions:
        if previous is not None and pos!=previous+1:
            yield start,previous+1; start=None
        if start is None: start=pos
        previous=pos
    if start is not None: yield start,previous+1


def depth_rows(path,lengths,cancel=None):
    names=list(lengths); index=0; expected=1
    with gzip.open(path,'rt') as handle:
        for line in handle:
            fields=line.split()
            if len(fields)!=3: raise PipelineError('Expected one sample in samtools depth')
            c,p,d=fields[0],int(fields[1]),int(fields[2])
            if cancel is not None and cancel.is_set(): raise PipelineError('Depth scan cancelled')
            if index>=len(names) or c!=names[index] or p!=expected or d<0:
                raise PipelineError('Depth stream is incomplete, duplicated or not in reference order')
            yield c,p-1,d
            expected+=1
            if expected>lengths[c]: index+=1; expected=1
    if index!=len(names): raise PipelineError('Depth stream omitted reference positions/contigs')


def coverage(work,lengths,analysis,excluded,cfg,cancel=None):
    histogram=Counter(); total=0
    for chrom,pos,depth in depth_rows(work/'depth.tsv.gz',lengths,cancel):
        if contains(analysis.get(chrom,[]),pos) and not contains(excluded.get(chrom,[]),pos):
            histogram[depth]+=1; total+=1
    if not total or not sum(n for d,n in histogram.items() if d): raise PipelineError('No covered bases in selected analysis regions')
    positive=sum(n for d,n in histogram.items() if d); target=math.ceil(positive*cfg['depth_max_quantile'])
    cumulative=0; quantile=0
    for d,n in sorted(histogram.items()):
        if not d: continue
        cumulative+=n
        if cumulative>=target: quantile=d; break
    maximum=cfg['max_depth'] or quantile
    if maximum<cfg['min_depth'] or maximum>=cfg['pileup_max_depth']:
        raise PipelineError('Depth range is empty or reaches pileup cap; configure depths before calling')
    callable_regions=defaultdict(list); starts={}; last={}; called=0
    for chrom,pos,depth in depth_rows(work/'depth.tsv.gz',lengths,cancel):
        good=cfg['min_depth']<=depth<=maximum and contains(analysis.get(chrom,[]),pos) and not contains(excluded.get(chrom,[]),pos)
        if good:
            called+=1
            if chrom not in starts: starts[chrom]=pos
            last[chrom]=pos
        elif chrom in starts:
            callable_regions[chrom].append((starts.pop(chrom),last[chrom]+1))
    for chrom,a in starts.items(): callable_regions[chrom].append((a,last[chrom]+1))
    write_bed(work/'coverage.callable.bed',callable_regions)
    report=dict(analysis_bases=total,covered_bases=positive,depth_callable_bases=called,
        depth_callable_fraction=called/total,min_depth=cfg['min_depth'],max_depth=maximum,
        nonzero_depth_quantile=quantile,histogram=dict(sorted(histogram.items())))
    atomic_json(work/'coverage.json',report)
    if not called or called/total<cfg['min_sample_callable_fraction']: raise PipelineError('Sample has insufficient callable coverage; review sample explicitly')
    return dict(callable_regions),report


def write_fasta(handle,name,seq):
    handle.write('>'+name+'\n')
    for start in range(0,len(seq),60): handle.write(seq[start:start+60]+'\n')


def genotypes(work,reference,lengths,selected,callable_regions,cfg,cancel=None):
    """Only explicit, high-confidence genotypes can replace initially unknown bases."""
    reference_index=SeqIO.index(str(reference),'fasta')
    masks=defaultdict(list); heterozygous=defaultdict(list); stats=Counter(); order={c:i for i,c in enumerate(lengths)}
    def records(handle):
        previous=(-1,-1)
        for line in handle:
            if cancel is not None and cancel.is_set(): raise PipelineError('Genotype recovery cancelled')
            fields=line.rstrip('\n').split('\t')
            if len(fields)!=9: raise PipelineError('bcftools query must contain exactly one sample, GT/GQ/DP and QUAL')
            c,p=fields[:2]; pos=int(p)-1
            if c not in lengths or not 0<=pos<lengths[c] or (order[c],pos)<=previous:
                raise PipelineError('Calls are duplicated, unordered or outside reference')
            previous=(order[c],pos)
            yield fields
    def sequences():
        with gzip.open(work/'calls.tsv.gz','rt') as handle:
            groups=iter(groupby(records(handle),lambda f:f[0])); current=next(groups,None)
            for c in lengths:
                group=iter(())
                if current is not None and current[0]==c: group=current[1]
                if c not in selected:
                    for _ in group: pass
                else:
                    data=bytearray(b'N'*lengths[c]); refseq=str(reference_index[c].seq).upper()
                    for fields in group:
                        _,p,ref,alt,flt,gt,gq,dp,qual=fields; pos=int(p)-1
                        if refseq[pos:pos+len(ref)]!=ref.upper(): raise PipelineError('VCF REF does not match selected reference')
                        real_alts=[a for a in alt.split(',') if a not in ('.','*','<*>','<NON_REF>')]
                        if len(ref)!=1 or any(len(a)!=1 or a not in 'ACGT' for a in real_alts):
                            masks[c].append((max(0,pos-cfg['indel_padding']),min(lengths[c],pos+len(ref)+cfg['indel_padding'])))
                            stats['indel_or_complex_records']+=1; continue
                        if not contains(callable_regions.get(c,[]),pos): continue
                        # Single-sample mcall omits GQ on nonvariant REF records.
                        # Its QUAL then measures confidence in that REF call.
                        # Never substitute variant-site QUAL for a sample GQ.
                        ref_qual=gq=='.' and alt=='.' and gt in ('0/0','0|0')
                        quality=qual if ref_qual else gq
                        if flt not in ('.','PASS') or '.' in (quality,dp) or not math.isfinite(float(quality)) or float(quality)<cfg['min_gq'] or not cfg['min_depth']<=int(dp)<=cfg['effective_max_depth']:
                            stats['low_confidence']+=1; continue
                        indices=gt.replace('|','/').split('/')
                        if len(indices)!=2 or any(i=='.' for i in indices): stats['missing_genotype']+=1; continue
                        alleles=[ref,*alt.split(',')]
                        try:
                            if any(not i.isdigit() for i in indices): raise ValueError('nonnegative indices required')
                            bases=[alleles[int(i)].upper() for i in indices]
                        except (ValueError,IndexError) as exc: raise PipelineError('Invalid genotype allele index') from exc
                        if any(b not in 'ACGT' or len(b)!=1 for b in bases): continue
                        if bases[0]!=bases[1]:
                            heterozygous[c].append((pos,pos+1)); stats['heterozygous_genotypes_masked']+=1
                            continue
                        value=bases[0]
                        data[pos]=ord(value); stats['accepted_genotypes']+=1
                        if ref_qual: stats['reference_qual_accepted']+=1
                    for a,b in merged(masks[c]): data[a:b]=b'N'*(b-a)
                    yield c,data
                if current is not None and current[0]==c: current=next(groups,None)
            if current is not None: raise PipelineError('Calls contain unexpected contigs')
    try: result=save_sequences(work,selected,lengths,sequences(),stats)
    finally: reference_index.close()
    write_bed(work/'indel.mask.bed',{c:merged(v) for c,v in masks.items()})
    write_bed(work/'heterozygous.mask.bed',{c:merged(v) for c,v in heterozygous.items()})
    return result


def save_sequences(work,selected,lengths,sequences,stats):
    regions={}; total=0; effective=0
    path=work/'sequence.fa'
    seen=[]
    with path.open('w') as handle:
        for chrom,data in sequences:
            seen.append(chrom); seq=data.decode()
            regions[chrom]=list(runs(i for i,b in enumerate(seq) if b in CALLED))
            effective+=sum(b-a for a,b in regions[chrom]); total+=len(seq)
            write_fasta(handle,chrom,seq)
    if seen!=list(selected): raise PipelineError('Sequence recovery omitted/reordered selected contigs')
    if not effective: raise PipelineError('No callable sequence survived genotype/sequence recovery')
    write_bed(work/'sequence.callable.bed',regions)
    return dict(called_bases=effective,reference_span=total,counts=dict(stats))


def window_specs(lengths,selected,cfg):
    result=[]
    for size in cfg['window_sizes']:
        for number,chrom in enumerate(selected):
            for start in range(0,lengths[chrom]-size+1,cfg['window_step']):
                result.append(dict(window=f'c{number+1}_{start+1}_{start+size}_w{size}',chrom=chrom,
                    start=start,end=start+size,size=size,region=f'{chrom}:{start+1}-{start+size}'))
    if not result: raise PipelineError('No full windows fit selected contigs')
    return result


def export_windows(work,rows,sample_root,prepared,cfg,final_root,cancel):
    """Export every window/individual/column; suitability decisions belong to L3-02."""
    specs=prepared['windows']; by_region={r['region']:r for r in specs}
    reports=[]; sample_reports=[]; manifest=[]; groups=[]
    site_path=work/'window_sites.tsv.gz'
    with gzip.open(site_path,'wt') as sites:
        sites.write('window\tchrom\tpos1\texpected_samples\tcalled_samples\tresolved_states\n')
        for size in cfg['window_sizes']:
            (work/'per_window'/f'w{size}').mkdir(parents=True)
        for row in rows:
            path=sample_root/row['sample']/'windows.fa'; seen=set()
            with path.open() as handle:
                for rec in SeqIO.parse(handle,'fasta'):
                    if cancel.is_set(): raise PipelineError('Window extraction cancelled')
                    if rec.id not in by_region or rec.id in seen: raise PipelineError('Unexpected/duplicate extracted window')
                    seen.add(rec.id); spec=by_region[rec.id]; seq=str(rec.seq).upper()
                    if len(seq)!=spec['size'] or not set(seq)<=set('ACGTN'): raise PipelineError('Window length/alphabet mismatch; homozygous recovery requires A/C/G/T/N')
                    output=work/'per_window'/f'w{spec["size"]}'/(spec['window']+'.fasta')
                    with output.open('a') as target: write_fasta(target,row['sample'],seq)
            if seen!=set(by_region): raise PipelineError('Sample omitted expected windows')
        for size in cfg['window_sizes']:
            relative=Path('per_window')/f'w{size}'; group_specs=[s for s in specs if s['size']==size]
            for spec in group_specs:
                if cancel.is_set(): raise PipelineError('Window statistics cancelled')
                fasta=relative/(spec['window']+'.fasta'); columns=relative/(spec['window']+'.columns.bed')
                with (work/fasta).open() as source: records={r.id:str(r.seq).upper() for r in SeqIO.parse(source,'fasta')}
                if set(records)!={r['sample'] for r in rows}: raise PipelineError('Window cohort differs from manifest')
                observed=0
                for name,seq in records.items():
                    called=sum(b in 'ACGT' for b in seq); observed+=called>0
                    sample_reports.append(dict(window=spec['window'],sample=name,called_bases=called,called_fraction=called/size))
                variants=informative=triallelic=any_data=complete=0
                for i in range(size):
                    if cancel.is_set(): raise PipelineError('Window site statistics cancelled')
                    called=sum(seq[i] in 'ACGT' for seq in records.values())
                    states=Counter(seq[i] for seq in records.values() if seq[i] in 'ACGT')
                    any_data+=called>0; complete+=called==len(rows)
                    variants+=len(states)>1; informative+=sum(n>=2 for n in states.values())>=2; triallelic+=len(states)>=3
                    sites.write(f'{spec["window"]}\t{spec["chrom"]}\t{spec["start"]+i+1}\t{len(rows)}\t{called}\t'+','.join(sorted(states))+'\n')
                # N masks preserve reference coordinates and all original columns.
                (work/columns).write_text(f'{spec["chrom"]}\t{spec["start"]}\t{spec["end"]}\n')
                reports.append(dict(**{k:spec[k] for k in ('window','chrom','start','end','size')},
                    expected_taxa=len(rows),samples_with_data=observed,columns_with_data=any_data,complete_columns=complete,
                    variant_sites=variants,informative_sites=informative,triallelic_sites=triallelic,evaluation_state='pending'))
                manifest.append(dict(**{k:spec[k] for k in ('window','chrom','start','end','size')},
                    alignment_file=str(final_root/fasta),column_map=str(final_root/columns),expected_taxa=len(rows),evaluation_state='pending'))
            groups.append(dict(window_size=size,windows=len(group_specs),fasta_dir=str(final_root/relative),
                window_manifest=str(final_root/'window_manifest.tsv'),sequence_map=str(final_root/'sequence_map.tsv'),
                sample_map=str(final_root/'sample_map.tsv'),window_report=str(final_root/'window_stats.tsv'),
                sample_report=str(final_root/'window_samples.tsv'),site_report=str(final_root/'window_sites.tsv.gz'),
                sequence_type='nucleotide',SEQUENCE_TYPE='nt',copy_state='one_per_sample',expected_taxa=len(rows),
                alignment_state='reference_coordinate_unfiltered',requires_mafft=0,representation='homozygous_genotype',
                ascertainment='all_callable_site_classes',evaluation_state='pending',heterozygote_policy='mask_sample_genotype',
                copy_policy='user_evidence_mask',next_module='L3-02-sequence-evaluate',gene_tree_entry='blocked_pending_L3-02-sequence-evaluate'))
    write_tsv(work/'window_stats.tsv',list(reports[0]),reports)
    write_tsv(work/'window_samples.tsv',list(sample_reports[0]),sample_reports)
    write_tsv(work/'window_manifest.tsv',list(manifest[0]),manifest)
    write_tsv(work/'evaluate_inputs.tsv',list(groups[0]),groups)
    write_tsv(work/'sample_map.tsv',['sample','taxon'],[{k:r[k] for k in ('sample','taxon')} for r in rows])
    write_tsv(work/'sequence_map.tsv',['record_id','sample'],[dict(record_id=r['sample'],sample=r['sample']) for r in rows])
    return dict(groups=groups,windows=len(reports),evaluation_state='pending')
