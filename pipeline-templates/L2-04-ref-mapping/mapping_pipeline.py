#!/usr/bin/env python3
"""Explicit-reference mapping, callable sequences and reference-coordinate window handoff."""
import argparse
import json
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
import sys
import threading
import time
from Bio import __version__ as BIO_VERSION

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from workflow_io import PipelineError, atomic_json, digest, file_info, read_tsv, sha256, stage
from execution_context import allocation_id, allocation_cpus, allocation_memory_mb, allocation_nodes
from read_handoff import samples as qc_samples
from mapping_process import pipeline
from mapping_io import (safe, reference_lengths, bed, merged, write_bed, coverage,
    genotypes, window_specs, export_windows, subtract)


DEFAULTS=dict(threads=4,sort_memory_mb=512,timeout=86400,min_mapq=30,min_baseq=20,
    min_depth=3,max_depth=0,depth_max_quantile=0.99,pileup_max_depth=10000,
    min_gq=20,indel_padding=5,min_sample_callable_fraction=0.1,only_proper_pairs=False,
    mask_bed='',analysis_bed='',include_contigs=[])
REQUIRED={'reference','input_kind','mark_duplicates','window_sizes','window_step','tools','copy_evidence'}
EVALUATION_KEYS={'window_sample_callable_fraction','site_occupancy_pct','window_taxon_occupancy_pct',
    'min_window_taxa','min_alignment_length','min_informative_sites'}
REMOVED_BRANCH_KEYS={'gl_enabled','gl_model','gl_site_occupancy_pct','min_gl_sites','distance_enabled',
    'distance_site_occupancy_pct','distance_block_bp','distance_bootstraps'}


def config(path):
    raw=json.loads(path.read_text(encoding='utf-8-sig'))
    if isinstance(raw,dict) and REMOVED_BRANCH_KEYS&set(raw):
        raise PipelineError('ANGSD likelihood/distance branches were removed; delete obsolete config keys: '+', '.join(sorted(REMOVED_BRANCH_KEYS&set(raw))))
    if isinstance(raw,dict) and {'representation','seeds'}&set(raw):
        raise PipelineError('Three recovery modes and random seeds were removed: delete representation/seeds and any ANGSD tool; the only route is all-site homozygous genotype recovery')
    if isinstance(raw,dict) and EVALUATION_KEYS&set(raw):
        raise PipelineError('Window evaluation/filter parameters moved to L3-02-sequence-evaluate; remove these from L2-04 config: '+', '.join(sorted(EVALUATION_KEYS&set(raw))))
    if isinstance(raw,dict) and 'copy_evidence' not in raw:
        raise PipelineError('Explicit copy_evidence required: user-supplied exclude_bed or single_copy_bed, reference_sha256 and description; depth/MAPQ are not copy-number evidence')
    if not isinstance(raw,dict) or REQUIRED-set(raw) or set(raw)-set(DEFAULTS)-REQUIRED:
        raise PipelineError('Config requires reference/input_kind/duplicate policy/windows/tools/copy_evidence; unknown keys rejected')
    cfg=dict(DEFAULTS,**raw)
    evidence=cfg['copy_evidence']
    if not isinstance(evidence,dict) or set(evidence)!={'kind','bed','reference_sha256','description'}:
        raise PipelineError('copy_evidence requires exactly kind/bed/reference_sha256/description')
    if evidence['kind'] not in ('exclude_bed','single_copy_bed'):
        raise PipelineError('copy_evidence.kind must be exclude_bed or single_copy_bed')
    if not isinstance(evidence['description'],str) or not evidence['description'].strip():
        raise PipelineError('Record user-supplied copy evidence provenance and scope')
    if not isinstance(evidence['reference_sha256'],str) or not re.fullmatch(r'[a-fA-F0-9]{64}',evidence['reference_sha256']):
        raise PipelineError('copy_evidence.reference_sha256 must identify the exact reference')
    if not isinstance(evidence['bed'],str) or not evidence['bed']:
        raise PipelineError('Explicit copy-evidence BED file required')
    evidence=dict(evidence)
    p=Path(evidence['bed']); evidence['bed']=str((p if p.is_absolute() else path.parent/p).resolve(strict=True))
    cfg['copy_evidence']=evidence
    if cfg['input_kind'] not in ('fastq','bam'):
        raise PipelineError('input_kind must be fastq/bam')
    for key in ('mark_duplicates','only_proper_pairs'):
        if type(cfg[key]) is not bool: raise PipelineError(f'{key} must be boolean')
    integers=('threads','sort_memory_mb','timeout','min_mapq','min_baseq','min_depth','max_depth',
        'pileup_max_depth','min_gq','indel_padding','window_step')
    for key in integers:
        if type(cfg[key]) is not int or cfg[key]<0: raise PipelineError(f'Invalid integer {key}')
    if cfg['threads']<2 or min(cfg[k] for k in ('sort_memory_mb','timeout','min_depth','window_step'))<1:
        raise PipelineError('Positive resource/depth/window parameters required; threads >= 2')
    for key in ('depth_max_quantile','min_sample_callable_fraction'):
        if type(cfg[key]) not in (float,int) or not 0<cfg[key]<=1: raise PipelineError(f'Invalid fraction {key}')
    for key in ('window_sizes',):
        values=cfg[key]
        if not isinstance(values,list) or not values or any(type(v) is not int or v<1 for v in values) or len(set(values))!=len(values):
            raise PipelineError(f'{key} requires distinct positive integers')
    if cfg['max_depth'] and not cfg['min_depth']<=cfg['max_depth']<cfg['pileup_max_depth']:
        raise PipelineError('max_depth must be >= min_depth and below pileup cap')
    for key in ('reference','analysis_bed','mask_bed'):
        if cfg[key]:
            p=Path(cfg[key]); cfg[key]=str((p if p.is_absolute() else path.parent/p).resolve(strict=True))
    if not cfg['analysis_bed'] and not cfg['include_contigs']: raise PipelineError('Explicit include_contigs or analysis_bed required')
    if not isinstance(cfg['include_contigs'],list) or any(not isinstance(c,str) for c in cfg['include_contigs']) or len(set(cfg['include_contigs']))!=len(cfg['include_contigs']):
        raise PipelineError('include_contigs must be a unique list')
    if str(cfg['reference']).endswith('.gz'): raise PipelineError('Provide an uncompressed explicit reference FASTA')
    return cfg


def toolchain(cfg,base):
    required={'samtools','bcftools'}
    if cfg['input_kind']=='fastq': required.add('bwa')
    if not isinstance(cfg['tools'],dict) or set(cfg['tools'])!=required: raise PipelineError(f'Tools must match this branch: {sorted(required)}')
    commands={}; evidence={}; inputs=[]
    for name in sorted(required):
        spec=cfg['tools'][name]
        if not isinstance(spec,dict) or set(spec)!={'command','version'}: raise PipelineError('Tool specification requires command and version')
        args=spec['command']; args=[args] if isinstance(args,str) else args
        if not isinstance(args,list) or not args or any(not isinstance(s,str) or not s or '\x00' in s for s in args): raise PipelineError('Invalid argv command prefix')
        args=list(args)
        if '/' in args[0] and not Path(args[0]).is_absolute(): args[0]=str(base/args[0])
        resolved=shutil.which(args[0])
        if not resolved: raise PipelineError(f'Executable not found: {args[0]}')
        args[0]=str(Path(resolved).resolve()); inputs.append(file_info(args[0]))
        for i,arg in enumerate(args[1:],1):
            candidate=Path(arg); candidate=candidate if candidate.is_absolute() else base/candidate
            if candidate.is_file(): args[i]=str(candidate.resolve()); inputs.append(file_info(args[i]))
        probe=args+([] if name=='bwa' else ['--version'])
        p=subprocess.run(probe,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=30,stdin=subprocess.DEVNULL)
        version=spec['version']; output=p.stdout.decode(errors='replace')
        if not isinstance(version,str) or not re.fullmatch(r'\d+(?:\.\d+){1,3}',version) or not re.search(r'(?<![\d.])'+re.escape(version)+r'(?![\d.])',output):
            raise PipelineError(f'{name} does not match pinned version')
        if p.returncode and name!='bwa': raise PipelineError(f'{name} version probe failed')
        commands[name]=args; evidence[name]=dict(command=args,expected_version=version,probe=output,exit_code=p.returncode)
    gzip=shutil.which('gzip')
    if not gzip: raise PipelineError('gzip utility required')
    commands['gzip']=[str(Path(gzip).resolve())]; inputs.append(file_info(gzip))
    return commands,evidence,inputs


def manifest(path,cfg,reference_hash):
    rows=qc_samples(path) if cfg['input_kind']=='fastq' else read_tsv(path,('sample','bam','reference_sha256'))
    seen=set(); used=set()
    for row in rows:
        safe(row['sample']); row['taxon']=safe(row.get('taxon') or row['sample'])
        if row['sample'] in seen: raise PipelineError('Duplicate sample')
        seen.add(row['sample'])
        if row.get('ploidy','2')!='2' or row.get('pooled','no')!='no': raise PipelineError('Initial mapping route accepts unpooled diploid individuals only')
        if row.get('data_type')=='target-capture' and not cfg['analysis_bed']: raise PipelineError('Target capture requires explicit analysis_bed')
        if cfg['input_kind']=='bam':
            if row['reference_sha256']!=reference_hash: raise PipelineError('BAM reference SHA256 differs from supplied reference')
            p=Path(row['bam']); p=(p if p.is_absolute() else path.parent/p).resolve(strict=True)
            if p.suffix!='.bam' or p in used: raise PipelineError('Require distinct BAM inputs')
            used.add(p); row['bam']=str(p); row['files']={'bam':file_info(p)}
        if row.get('mask_bed'):
            p=Path(row['mask_bed']); p=(p if p.is_absolute() else path.parent/p).resolve(strict=True)
            row['mask_bed']=str(p); row['files']['mask_bed']=file_info(p)
    return rows


def check_header(path,lengths,sample):
    sequence=[]; sample_names=[]
    for line in path.read_text().splitlines():
        parts=line.split('\t')
        if parts[0] not in ('@SQ','@RG'): continue
        tags=dict(s.split(':',1) for s in parts[1:])
        if parts[0]=='@SQ': sequence.append((tags.get('SN'),int(tags.get('LN','0'))))
        else: sample_names.append(tags.get('SM'))
    if sequence!=list(lengths.items()) or not sample_names or set(sample_names)!={sample}:
        raise PipelineError('BAM dictionary/order/length or read-group SM differs from reference/sample')


def verify(inputs):
    for info in inputs:
        if file_info(info['path'])!=info: raise PipelineError(f'Input changed during run: {info["path"]}')


def one_sample(work,row,cfg,prepared,tools,cancel):
    def cmd(name,args): return tools[name]+list(map(str,args))
    def run(name,args,stem,output=None): pipeline([cmd(name,args)],work,stem,cfg['timeout'],cancel,output)
    t=cfg['threads']-1; reference=prepared/'reference.fa'; lengths=reference_lengths(reference)
    if cfg['input_kind']=='bam':
        run('samtools',['quickcheck','-v',row['bam']],'input_quickcheck')
        run('samtools',['view','-H',row['bam']],'input_header',work/'input.header.sam'); check_header(work/'input.header.sam',lengths,row['sample'])
        source=row['bam']
    else:
        order='-n' if cfg['mark_duplicates'] else None
        args=['sort','-@','0','-m',f'{cfg["sort_memory_mb"]}M','-o','mapped.bam']+([order] if order else [])+['-']
        pipeline([cmd('bwa',['mem','-t',max(1,cfg['threads']-2),'-R',f'@RG\\tID:{row["sample"]}\\tSM:{row["sample"]}',reference,row['r1'],row['r2']]),cmd('samtools',args)],
            work,'map',cfg['timeout'],cancel)
        source=work/'mapped.bam'
    if cfg['mark_duplicates']:
        run('samtools',['sort','-n','-@',t,'-m',f'{cfg["sort_memory_mb"]}M','-o','names.bam',source],'namesort')
        run('samtools',['fixmate','-m','-@',t,'names.bam','fixmate.bam'],'fixmate'); source=work/'fixmate.bam'
    run('samtools',['sort','-@',t,'-m',f'{cfg["sort_memory_mb"]}M','-o','coordinate.bam',source],'coordinatesort')
    source=work/'coordinate.bam'
    if cfg['mark_duplicates']:
        run('samtools',['markdup','-s','-@',t,source,'marked.bam'],'markdup'); source=work/'marked.bam'
    flags=['-f','2'] if cfg['only_proper_pairs'] else []
    run('samtools',['view','-b','-q',cfg['min_mapq'],'-F','3844',*flags,'-o','filtered.bam',source],'filter')
    run('samtools',['quickcheck','-v','filtered.bam'],'quickcheck')
    run('samtools',['view','-H','filtered.bam'],'header',work/'header.sam'); check_header(work/'header.sam',lengths,row['sample'])
    run('samtools',['index','-c','filtered.bam'],'index')
    run('samtools',['flagstat','filtered.bam'],'flagstat',work/'flagstat.txt')
    pipeline([cmd('samtools',['depth','-aa','-s','-q',cfg['min_baseq'],'-Q',cfg['min_mapq'],'filtered.bam']),tools['gzip']+['-c']],
        work,'depth',cfg['timeout'],cancel,work/'depth.tsv.gz')
    analysis=bed(prepared/'analysis.bed',lengths); excluded=bed(prepared/'mask.bed',lengths)
    for c,ranges in bed(row.get('mask_bed'),lengths).items(): excluded[c]=merged(excluded.get(c,[])+ranges)
    callable_regions,report=coverage(work,lengths,analysis,excluded,cfg,cancel)
    selected=list(analysis); local=dict(cfg,effective_max_depth=report['max_depth'])
    # No -v/--variants-only, biallelic restriction, or MAF selection.
    pipeline([cmd('bcftools',['mpileup','-Ou','-f',reference,'-q',cfg['min_mapq'],'-Q',cfg['min_baseq'],
        '-d',cfg['pileup_max_depth'],'-B','-a','FORMAT/DP,FORMAT/AD','filtered.bam']),
        cmd('bcftools',['call','-m','-f','GQ','--ploidy','2','-Ob','-o','raw.all_sites.bcf'])],work,'call',cfg['timeout'],cancel)
    run('bcftools',['norm','-f',reference,'-Ob','-o','all_sites.bcf','raw.all_sites.bcf'],'normalize')
    run('bcftools',['index','all_sites.bcf'],'bcfindex')
    run('bcftools',['query','-l','all_sites.bcf'],'samples',work/'vcf.samples.txt')
    if (work/'vcf.samples.txt').read_text().splitlines()!=[row['sample']]: raise PipelineError('BCF sample identity differs')
    pipeline([cmd('bcftools',['query','-f','%CHROM\t%POS\t%REF\t%ALT\t%FILTER[\t%GT\t%GQ\t%DP]\t%QUAL\n','all_sites.bcf']),tools['gzip']+['-c']],work,'query',cfg['timeout'],cancel,work/'calls.tsv.gz')
    result=genotypes(work,reference,lengths,selected,callable_regions,local,cancel)
    run('samtools',['faidx','sequence.fa'],'sequence_faidx')
    run('samtools',['faidx','-r',prepared/'windows.regions.txt','sequence.fa'],'windows',work/'windows.fa')
    verify(list(row['files'].values()))
    return dict(sample=row['sample'],coverage=report,sequence=result,representation='homozygous_genotype',
                heterozygote_policy='mask_sample_genotype',copy_evidence=cfg['copy_evidence'])


def archive(out):
    paths=[out/n for n in ('complete.json','evaluate_inputs.tsv','l3_inputs.tsv','failure.json') if (out/n).exists()]
    if paths:
        history=out/'history'/str(time.time_ns()); history.mkdir(parents=True)
        for p in paths: p.rename(history/p.name)


def run(a):
    if os.name!='posix': raise PipelineError('Run this pipeline under Linux/WSL')
    if not allocation_id() and not a.allow_local: raise PipelineError('Use an allocated compute job; --allow-local only for small tests')
    if allocation_nodes()!=1: raise PipelineError('This worker requires a single compute node')
    config_path=a.config.resolve(strict=True); listing=a.samples.resolve(strict=True); cfg=config(config_path)
    if allocation_cpus() and cfg['threads']>allocation_cpus(): raise PipelineError('Threads exceed allocation')
    if allocation_memory_mb() and cfg['sort_memory_mb']*cfg['threads']+1024>allocation_memory_mb(): raise PipelineError('Sort memory and overhead exceed allocation')
    ref=file_info(cfg['reference']); lengths=reference_lengths(cfg['reference'])
    if cfg['copy_evidence']['reference_sha256'].lower()!=ref['sha256']:
        raise PipelineError('Copy evidence reference SHA256 differs from supplied reference')
    analysis=bed(cfg['analysis_bed'],lengths)
    requested=cfg['include_contigs'] or list(analysis)
    if any(c not in lengths for c in requested): raise PipelineError('Explicit contigs absent from reference')
    selected=[c for c in lengths if c in requested]
    analysis={c:analysis.get(c,[]) if cfg['analysis_bed'] else [(0,lengths[c])] for c in selected}
    analysis={c:v for c,v in analysis.items() if v}
    if not analysis: raise PipelineError('Analysis selection is empty')
    global_mask=bed(cfg['mask_bed'],lengths)
    copy_bed=bed(cfg['copy_evidence']['bed'],lengths)
    if cfg['copy_evidence']['kind']=='single_copy_bed':
        if not copy_bed: raise PipelineError('Single-copy evidence BED must contain explicit intervals')
        copy_excluded=subtract(analysis,copy_bed)
    else:
        copy_excluded=copy_bed
    for c,ranges in copy_excluded.items():global_mask[c]=merged(global_mask.get(c,[])+ranges)
    windows=window_specs(lengths,list(analysis),cfg)
    rows=manifest(listing,cfg,ref['sha256']); tools,versions,tool_inputs=toolchain(cfg,config_path.parent)
    inputs=[file_info(config_path),file_info(listing),ref,*tool_inputs]
    inputs += [file_info(cfg[k]) for k in ('analysis_bed','mask_bed') if cfg[k]]
    inputs.append(file_info(cfg['copy_evidence']['bed']))
    inputs += [info for row in rows for info in row['files'].values()]
    out=a.output_dir.resolve()
    if any(Path(i['path'])==out or out in Path(i['path']).parents for i in inputs): raise PipelineError('Inputs must remain outside output directory')
    module=Path(__file__).parent
    sig=dict(config=cfg,inputs=inputs,rows=rows,versions=versions,python=sys.version,biopython=BIO_VERSION,
        code={str(p.relative_to(module.parent)):sha256(p) for p in list(module.glob('*.py'))+[module.parent/'workflow_io.py',module.parent/'read_handoff.py',module.parent/'rna_reads.py',module.parent/'execution_context.py']})
    out.mkdir(parents=True,exist_ok=True); lock=out/'.mapping.lock'
    try: lock.mkdir()
    except FileExistsError as exc: raise PipelineError('Mapping lock exists; inspect owner before removing') from exc
    cancel=threading.Event(); active=False
    handlers={s:signal.signal(s,lambda *_:cancel.set()) for s in (signal.SIGTERM,signal.SIGINT)}
    try:
        atomic_json(lock/'owner.json',dict(pid=os.getpid(),allocation=allocation_id()))
        if (out/'run.json').exists():
            if not a.resume or json.loads((out/'run.json').read_text())!=sig: raise PipelineError('Existing run differs or requires --resume; use a new output')
        else:
            if any(p.name!='.mapping.lock' for p in out.iterdir()): raise PipelineError('Refusing nonempty output without a run signature')
            atomic_json(out/'run.json',sig); atomic_json(out/'versions.json',versions)
        active=True; archive(out); key=digest(sig)
        def prepare(work):
            shutil.copyfile(cfg['reference'],work/'reference.fa'); write_bed(work/'analysis.bed',analysis); write_bed(work/'mask.bed',global_mask)
            write_bed(work/'copy.exclude.bed',copy_excluded)
            shutil.copyfile(cfg['copy_evidence']['bed'],work/'copy.evidence.bed')
            atomic_json(work/'copy.evidence.json',dict(**cfg['copy_evidence'],reference_sha256_verified=True,
                        policy='exclude_evidence_multicopy_or_outside_singlecopy',heterozygote_policy='mask_sample_genotype'))
            (work/'windows.regions.txt').write_text(''.join(r['region']+'\n' for r in windows))
            pipeline([tools['samtools']+['faidx','reference.fa']],work,'faidx',cfg['timeout'],cancel)
            if cfg['input_kind']=='fastq': pipeline([tools['bwa']+['index','reference.fa']],work,'bwa_index',cfg['timeout'],cancel)
            return dict(lengths=lengths,selected=list(analysis),windows=windows)
        prepared=stage(out/'prepared',key,prepare,a.resume)
        for row in rows:
            if cancel.is_set(): raise PipelineError('Mapping task cancelled')
            stage(out/'samples'/row['sample'],digest([key,row['sample']]),lambda w,r=row:one_sample(w,r,cfg,out/'prepared',tools,cancel),a.resume)
        stage(out/'dataset',key,lambda w:export_windows(w,rows,out/'samples',prepared,cfg,out/'dataset',cancel),a.resume)
        verify(inputs)
        if cancel.is_set(): raise PipelineError('Cancelled before publication')
        shutil.copyfile(out/'dataset/evaluate_inputs.tsv',out/'evaluate_inputs.tsv.pending')
        (out/'evaluate_inputs.tsv.pending').replace(out/'evaluate_inputs.tsv')
        if cancel.is_set(): raise PipelineError('Cancelled during handoff publication')
        atomic_json(out/'complete.json',dict(status='COMPLETE',signature=key,scope='reference_coordinate_windows_unfiltered',
            evaluation_state='pending',next_module='L3-02-sequence-evaluate',evaluate_inputs_sha256=sha256(out/'evaluate_inputs.tsv')))
        print('MAPPING_COMPLETE: unfiltered coordinate windows; pending L3-02-sequence-evaluate',flush=True)
    except BaseException as exc:
        if active:
            archive(out); atomic_json(out/'failure.json',dict(error=str(exc)))
        raise
    finally:
        for s,h in handlers.items(): signal.signal(s,h)
        (lock/'owner.json').unlink(missing_ok=True); lock.rmdir()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--samples',required=True,type=Path); p.add_argument('--config',required=True,type=Path)
    p.add_argument('--output-dir',required=True,type=Path); p.add_argument('--resume',action='store_true')
    p.add_argument('--allow-local',action='store_true'); run(p.parse_args())


if __name__=='__main__':
    try: main()
    except (ValueError,OSError,subprocess.SubprocessError) as exc:
        print(f'ERROR: {exc}',file=sys.stderr); sys.exit(1)
