#!/usr/bin/env python3
"""L1 RNA FASTQ validation and BBDuk cleaning; publish reads for WASTER or L2."""
from __future__ import annotations
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
from Bio import __version__ as BIO_VERSION

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from workflow_io import (PipelineError, atomic_json, digest, execute, file_info,
                         sha256, stage, write_tsv)
from rna_reads import load_samples, read_metrics
from execution_context import allocation_id, allocation_cpus, allocation_memory_mb

DEFAULTS=dict(threads=4,bbduk_heap_gb=2,trimq=10,min_read_length=36,timeout_seconds=172800)


def load_config(path):
    raw=json.loads(path.read_text(encoding='utf-8-sig'))
    if not isinstance(raw,dict) or set(raw)-set(DEFAULTS)-{'bbduk','adapters','resource_files'}:
        raise PipelineError('QC config accepts only bbduk/adapters, resource_files and QC parameters')
    cfg={**DEFAULTS,**raw}
    for key in DEFAULTS:
        if type(cfg[key]) is not int or cfg[key]<(0 if key=='trimq' else 1):
            raise PipelineError(f'Invalid integer QC parameter: {key}')
    if cfg['trimq']>41: raise PipelineError('trimq must be between 0 and 41')
    value=cfg.get('bbduk'); prefix=[value] if isinstance(value,str) else value
    if not isinstance(prefix,list) or not prefix or not all(isinstance(v,str) and v for v in prefix):
        raise PipelineError('bbduk needs an executable path or argv prefix')
    first=shutil.which(prefix[0])
    if not first:
        candidate=Path(prefix[0]); candidate=(path.parent/candidate).resolve(strict=True) if not candidate.is_absolute() else candidate.resolve(strict=True)
        if not os.access(candidate,os.X_OK): raise PipelineError('BBDuk is not executable')
        first=str(candidate)
    cfg['bbduk']=[str(Path(first).resolve()),*prefix[1:]]
    def resolve(value):
        p=Path(value); return (p if p.is_absolute() else path.parent/p).resolve(strict=True)
    if not isinstance(cfg.get('adapters'),str): raise PipelineError('QC config requires adapters FASTA')
    cfg['adapters']=str(resolve(cfg['adapters']))
    resources=cfg.get('resource_files',[])
    if not isinstance(resources,list): raise PipelineError('resource_files must be a list')
    files=dict(adapters=file_info(cfg['adapters']),
        tool_files=[file_info(v) for v in cfg['bbduk'] if Path(v).is_file()],
        resources=[file_info(resolve(v)) for v in resources])
    return cfg,files


def run(args):
    if not allocation_id() and not args.allow_local:
        raise PipelineError('Run within SLURM; --allow-local is only for reviewed small tests')
    config=args.config.resolve(strict=True); cfg,files=load_config(config)
    if allocation_cpus() and cfg['threads']>allocation_cpus():
        raise PipelineError('QC threads exceed allocation')
    allocated=allocation_memory_mb()
    if allocated and cfg['bbduk_heap_gb']*1024>allocated:
        raise PipelineError('BBDuk heap exceeds allocation; leave overhead when requesting memory')
    out=args.output_dir.resolve()
    if any(c.isspace() for c in str(out)): raise PipelineError('Use a whitespace-free QC output directory')
    manifest=args.samples.resolve(strict=True); samples=load_samples(manifest,out)
    signature=dict(scope='L1_RNA_QC',config=cfg,config_file=file_info(config),
        manifest=file_info(manifest),samples=samples,references=files,script=sha256(__file__),
        shared_io=sha256(Path(__file__).resolve().parents[1]/'workflow_io.py'),
        rna_reads=sha256(Path(__file__).resolve().parents[1]/'rna_reads.py'),
        execution_context=sha256(Path(__file__).resolve().parents[1]/'execution_context.py'),
        python=sys.version,biopython=BIO_VERSION,path=os.environ.get('PATH',''))
    out.mkdir(parents=True,exist_ok=True); lock=out/'.rna-qc.lock'
    try: lock.mkdir()
    except FileExistsError as exc: raise PipelineError('QC lock exists; inspect before removing') from exc
    try:
        atomic_json(lock/'owner.json',dict(pid=os.getpid()))
        if (out/'run.json').exists():
            if not args.resume or json.loads((out/'run.json').read_text())!=signature:
                raise PipelineError('Existing QC run differs or requires --resume')
        else:
            if any(p.name!='.rna-qc.lock' for p in out.iterdir()): raise PipelineError('Refusing nonempty QC output')
            version=subprocess.run(cfg['bbduk']+['--version'],stdin=subprocess.DEVNULL,
                stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=min(cfg['timeout_seconds'],30),check=False)
            atomic_json(out/'version.json',dict(returncode=version.returncode,output=version.stdout.decode(errors='replace')))
            atomic_json(out/'run.json',signature)
        published=[out/n for n in ('complete.json','cleaned_reads.tsv','summary.tsv') if (out/n).exists()]
        if published:
            history=out/'history'/str(time.time_ns()); history.mkdir(parents=True)
            for p in published: p.rename(history/p.name)
        sig=digest(signature); handoff=[]; summary=[]
        for sample in samples:
            dest=out/'samples'/sample['sample']/'01_qc'
            def qc(work):
                paths=[Path(s['path']) for s in sample['sources']]; before=read_metrics(paths)
                names=['clean_R1.fq.gz']+(['clean_R2.fq.gz'] if sample['layout']=='paired' else [])
                prefix=cfg['bbduk']
                if Path(prefix[0]).name.lower() in ('java','java.exe'):
                    if any(v.startswith('-Xmx') for v in prefix): raise PipelineError('Omit prefix -Xmx; bbduk_heap_gb controls it')
                    prefix=[prefix[0],f'-Xmx{cfg["bbduk_heap_gb"]}g',*prefix[1:]]
                else: prefix=prefix+[f'-Xmx{cfg["bbduk_heap_gb"]}g']
                command=prefix+[f'in1={paths[0]}',f'out1={work/names[0]}',f'ref={cfg["adapters"]}',
                    'ktrim=r','k=23','mink=11','hdist=1','qtrim=rl',f'trimq={cfg["trimq"]}',
                    f'minlen={cfg["min_read_length"]}',f'threads={cfg["threads"]}','overwrite=f']
                if sample['layout']=='paired': command += [f'in2={paths[1]}',f'out2={work/names[1]}','tpe=t','tbo=t']
                execute(command,work,'bbduk',cfg['timeout_seconds'])
                after=read_metrics([work/n for n in names])
                if after['reads']>before['reads'] or after['bases']>before['bases']:
                    raise PipelineError('BBDuk output exceeds input counts')
                for info in sample['sources']:
                    if file_info(info['path'])!=info: raise PipelineError('Raw input changed during QC')
                result=dict(before=before,after=after,read_retention=after['reads']/before['reads'])
                atomic_json(work/'qc.json',result); return result
            result=stage(dest,digest([sig,sample['sample']]),qc,args.resume)
            handoff.append(dict(sample=sample['sample'],data_type='rna-seq',layout=sample['layout'],
                r1=str(dest/'clean_R1.fq.gz'),r2=str(dest/'clean_R2.fq.gz') if sample['layout']=='paired' else '',
                strandedness=sample['strandedness'],qc_report=str(dest/'qc.json')))
            summary.append(dict(sample=sample['sample'],reads_before=result['before']['reads'],
                reads_after=result['after']['reads'],q20_after=result['after']['q20_fraction'],
                q30_after=result['after']['q30_fraction'],read_retention=result['read_retention']))
        write_tsv(out/'cleaned_reads.tsv',list(handoff[0]),handoff)
        write_tsv(out/'summary.tsv',list(summary[0]),summary)
        atomic_json(out/'complete.json',dict(status='COMPLETE',scope='L1_RNA_QC',signature=sig,
            cleaned_reads_sha256=sha256(out/'cleaned_reads.tsv'),summary_sha256=sha256(out/'summary.tsv')))
        print('RNA_QC_COMPLETE: cleaned_reads.tsv for WASTER or L2 assembly',flush=True)
    finally:
        (lock/'owner.json').unlink(missing_ok=True); lock.rmdir()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--samples',type=Path,required=True); p.add_argument('--config',type=Path,required=True)
    p.add_argument('--output-dir',type=Path,required=True); p.add_argument('--resume',action='store_true')
    p.add_argument('--allow-local',action='store_true'); run(p.parse_args())


if __name__=='__main__':
    try: main()
    except (ValueError,OSError,subprocess.SubprocessError) as exc:
        print(f'ERROR: {exc}',file=sys.stderr); sys.exit(1)
