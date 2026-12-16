#!/usr/bin/env python3
"""Manifest-driven offline BUSCO runs and validated single-copy marker export."""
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
from Bio.Data import CodonTable

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from workflow_io import PipelineError, atomic_json, digest, execute, file_info, sha256, stage
from execution_context import allocation_id, allocation_cpus
from busco_marker_io import collect, iter_fasta, inspect_sample, lineage_info, manifest, verify_sources


def signature():
    module=Path(__file__).resolve().parent
    return dict(code={name:sha256(module/name) for name in
        ('busco_markers.py','busco_marker_io.py','validate_busco.py')},
        shared_io=sha256(module.parent/'workflow_io.py'),
        execution_context=sha256(module.parent/'execution_context.py'),
        python=sys.version,biopython=BIO_VERSION,path=os.environ.get('PATH',''))


def archive(out):
    previous=[out/name for name in ('complete.json','l3_inputs.tsv','assessment.tsv','busco_results.tsv','failure.json') if (out/name).exists()]
    if previous:
        folder=out/'history'/str(time.time_ns()); folder.mkdir(parents=True)
        for path in previous: path.rename(folder/path.name)


def probe(binary,a):
    evidence={}
    for name in ('version','help'):
        p=subprocess.run([binary,'--'+name],stdin=subprocess.DEVNULL,stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,timeout=min(a.timeout,30))
        text=p.stdout.decode(errors='replace')
        if p.returncode: raise PipelineError(f'BUSCO {name} probe failed')
        evidence[name]=text
    if not re.fullmatch(r'\d+(?:\.\d+){1,3}',a.expected_version) or not re.search(
        r'(?<![\d.])'+re.escape(a.expected_version)+r'(?![\d.])',evidence['version']):
        raise PipelineError('BUSCO does not match pinned expected-version')
    required=['--offline','--out_path','--cpu']
    if a.predictor!='default': required+=['--'+a.predictor]
    if a.busco_config: required+=['--config']
    if any(flag not in evidence['help'] for flag in required): raise PipelineError('BUSCO CLI lacks required options')
    return evidence


def run(a):
    if not allocation_id() and not a.allow_local:
        raise PipelineError('Run BUSCO within an allocated compute job; --allow-local is for small tests')
    if a.threads<1 or a.timeout<=0 or a.genetic_code not in CodonTable.unambiguous_dna_by_id:
        raise PipelineError('Invalid threads, timeout or genetic code')
    if allocation_cpus() and a.threads>allocation_cpus(): raise PipelineError('BUSCO threads exceed allocation')
    binary=shutil.which(a.busco)
    if not binary: raise PipelineError('BUSCO executable not found')
    binary=str(Path(binary).resolve())
    listing=a.manifest.resolve(strict=True); rows=manifest(listing,'run',a.mode)
    if a.predictor!='default' and any(r['mode']!='genome' for r in rows):
        raise PipelineError('Explicit metaeuk/augustus predictor selection is limited to genome rows')
    out=a.output_dir.resolve()
    if any(c.isspace() for c in str(out)): raise PipelineError('Use a whitespace-free output directory')
    lineage=lineage_info(a.lineage)
    paths=[Path(row[key]) for row in rows for key in ('input_fasta','protein_fasta','cds_fasta') if row.get(key)]
    paths+=[listing,Path(lineage['path'])]
    if any(p==out or out in p.parents for p in paths): raise PipelineError('Inputs and lineage must stay outside output')
    for row in rows:
        for _ in iter_fasta(row['input_fasta'],row['mode']=='proteins'): pass
    config=a.busco_config or os.environ.get('BUSCO_CONFIG_FILE')
    config=file_info(config) if config else None
    if config: a.busco_config=config['path']
    versions=probe(binary,a)
    sig=signature(); sig.update(manifest=file_info(listing),rows=rows,lineage=lineage,
        busco=file_info(binary),versions=versions,threads=a.threads,timeout=a.timeout,
        sequence_type=a.sequence_type,genetic_code=a.genetic_code,predictor=a.predictor,busco_config=config,
        resources=[file_info(p) for p in a.resource_file],
        augustus_config=os.environ.get('AUGUSTUS_CONFIG_PATH',''))
    out.mkdir(parents=True,exist_ok=True); lock=out/'.markers.lock'
    try: lock.mkdir()
    except FileExistsError as exc: raise PipelineError('BUSCO marker worker lock exists; inspect owner before removing') from exc
    cancel=threading.Event(); active=False
    handlers={s:signal.signal(s,lambda _signum,_frame:cancel.set()) for s in (signal.SIGTERM,signal.SIGINT)}
    try:
        atomic_json(lock/'owner.json',dict(pid=os.getpid(),allocation=allocation_id()))
        if (out/'run.json').exists():
            if not a.resume or json.loads((out/'run.json').read_text())!=sig:
                raise PipelineError('Existing BUSCO marker run differs or requires --resume; use a new output')
        else:
            if any(p.name!='.markers.lock' for p in out.iterdir()): raise PipelineError('Refusing ambiguous nonempty BUSCO output')
            atomic_json(out/'run.json',sig); atomic_json(out/'versions.json',versions)
        archive(out); active=True; key=digest(sig); results=[]
        for row in rows:
            if cancel.is_set(): raise PipelineError('BUSCO marker task cancelled')
            def action(work):
                # Canonical wrapping is produced into the stage; source headers and sequences remain unchanged.
                source=work/'input.fasta'
                with source.open('w') as handle:
                    for identifier,seq in iter_fasta(row['input_fasta'],row['mode']=='proteins'):
                        handle.write('>'+identifier+'\n')
                        for start in range(0,len(seq),60): handle.write(seq[start:start+60]+'\n')
                verify_sources([row])
                command=[binary,'-i',str(source),'-m',row['mode'],'-l',lineage['path'],'--offline',
                    '--out_path',str(work),'-o','busco','--cpu',str(a.threads)]
                if a.predictor!='default': command+=['--'+a.predictor]
                if a.busco_config: command+=['--config',a.busco_config]
                execute(command,work,'busco',a.timeout,cancel_event=cancel)
                current={**row,'busco_dir':str(work/'busco')}
                if row['mode']=='proteins': current['protein_fasta']=row['input_fasta']
                inspected=inspect_sample(current,lineage,a.genetic_code)
                verify_sources([row])
                atomic_json(work/'assessment.json',inspected['stats'])
                return inspected['stats']
            stage(out/'samples'/row['sample'],digest([key,row['sample']]),action,a.resume)
            current={**row,'busco_dir':str(out/'samples'/row['sample']/'busco')}
            if row['mode']=='proteins': current['protein_fasta']=row['input_fasta']
            results.append(current)
        stage(out/'dataset',key,lambda work:collect(work,results,lineage,a.sequence_type,
            out/'dataset',a.genetic_code,cancel),a.resume)
        for name in ('assessment.tsv','busco_results.tsv','l3_inputs.tsv'):
            if cancel.is_set(): raise PipelineError('BUSCO task cancelled before publishing')
            pending=out/(name+'.pending'); shutil.copyfile(out/'dataset'/name,pending); pending.replace(out/name)
        if cancel.is_set(): raise PipelineError('BUSCO task cancelled before completion')
        atomic_json(out/'complete.json',dict(status='COMPLETE',scope='BUSCO_single_copy_markers',signature=key,
            expected_samples=len(rows),dataset_sha256=sha256(out/'dataset/complete.json'),l3_inputs_sha256=sha256(out/'l3_inputs.tsv')))
        print('BUSCO_MARKERS_COMPLETE',flush=True)
    except BaseException as exc:
        if active: archive(out)
        atomic_json(out/'failure.json',dict(error=str(exc))); raise
    finally:
        for s,handler in handlers.items(): signal.signal(s,handler)
        (lock/'owner.json').unlink(missing_ok=True); lock.rmdir()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--manifest',type=Path,required=True); p.add_argument('--lineage',type=Path,required=True)
    p.add_argument('--mode',choices=('genome','transcriptome','proteins'))
    p.add_argument('--busco',default='busco'); p.add_argument('--expected-version',required=True)
    p.add_argument('--output-dir',type=Path,required=True)
    p.add_argument('--sequence-type',choices=('nucleotide','protein','auto'),default='nucleotide')
    p.add_argument('--genetic-code',type=int,default=1)
    p.add_argument('--predictor',choices=('default','metaeuk','augustus'),default='default')
    p.add_argument('--busco-config'); p.add_argument('--resource-file',type=Path,action='append',default=[])
    p.add_argument('--threads',type=int,default=1); p.add_argument('--timeout',type=float,default=86400)
    p.add_argument('--resume',action='store_true'); p.add_argument('--allow-local',action='store_true')
    run(p.parse_args())


if __name__=='__main__':
    try: main()
    except (ValueError,OSError,subprocess.SubprocessError) as exc:
        print(f'ERROR: {exc}',file=sys.stderr); sys.exit(1)
