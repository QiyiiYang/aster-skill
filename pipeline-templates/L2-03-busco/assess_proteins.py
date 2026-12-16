#!/usr/bin/env python3
"""L2 protein-mode BUSCO assessment from an explicit input manifest."""
from __future__ import annotations
import argparse
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time

from Bio import SeqIO, __version__ as BIO_VERSION
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from workflow_io import (PipelineError, atomic_json, digest, execute, file_info,
                         read_tsv, sha256, stage, write_tsv)
from validate_busco import busco_summary
from execution_context import allocation_id, allocation_cpus


def normalize_proteins(source, output):
    ids=set()
    with Path(source).open() as src, Path(output).open('w') as dst:
        for rec in SeqIO.parse(src,'fasta'):
            seq=str(rec.seq).upper()
            if rec.id in ids or not seq or not set(seq)<=set('ACDEFGHIKLMNPQRSTVWYBXZJUO*'):
                raise PipelineError('Invalid/duplicate protein FASTA')
            ids.add(rec.id); dst.write(f'>{rec.id}\n{seq}\n')
    if not ids: raise PipelineError('Empty protein input')
    return len(ids)


def run(args):
    if not allocation_id() and not args.allow_local:
        raise PipelineError('Run BUSCO within SLURM; --allow-local is only for reviewed small tests')
    if args.threads<1 or args.timeout<=0:
        raise PipelineError('threads and timeout must be positive')
    if allocation_cpus() and args.threads>allocation_cpus():
        raise PipelineError('BUSCO threads exceed allocation')
    binary=shutil.which(args.busco)
    if not binary: raise PipelineError('BUSCO executable not found')
    binary=str(Path(binary).resolve())
    manifest=args.manifest.resolve(strict=True)
    lineage=args.lineage.resolve(strict=True)
    if not lineage.is_dir() or not (lineage/'dataset.cfg').is_file():
        raise PipelineError('Use an existing local lineage directory containing dataset.cfg')
    out=args.output_dir.resolve()
    if any(c.isspace() for c in str(out)):
        raise PipelineError('Use a whitespace-free output directory')
    rows=read_tsv(manifest,('sample','protein_fasta')); seen=set()
    for row in rows:
        sample=row['sample']
        if sample in seen or not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*',sample):
            raise PipelineError('Sample labels must be unique safe ASCII identifiers')
        seen.add(sample)
        source=Path(row['protein_fasta'])
        source=(source if source.is_absolute() else manifest.parent/source).resolve(strict=True)
        if out in source.parents: raise PipelineError('Protein inputs must remain outside output')
        row['source']=file_info(source)
    signature=dict(scope='L2_protein_BUSCO_assessment',manifest=file_info(manifest),samples=rows,
        lineage={str(p.relative_to(lineage)):file_info(p) for p in sorted(lineage.rglob('*')) if p.is_file()},
        busco=file_info(binary),threads=args.threads,timeout=args.timeout,script=sha256(__file__),
        validator=sha256(Path(__file__).with_name('validate_busco.py')),
        shared_io=sha256(Path(__file__).resolve().parents[1]/'workflow_io.py'),
        execution_context=sha256(Path(__file__).resolve().parents[1]/'execution_context.py'),
        python=sys.version,biopython=BIO_VERSION,path=os.environ.get('PATH',''))
    out.mkdir(parents=True,exist_ok=True); lock=out/'.assessment.lock'
    try: lock.mkdir()
    except FileExistsError as exc: raise PipelineError('Assessment worker lock exists; inspect before removing') from exc
    try:
        atomic_json(lock/'owner.json',{'pid':os.getpid()})
        if (out/'run.json').exists():
            if not args.resume or json.loads((out/'run.json').read_text())!=signature:
                raise PipelineError('Existing BUSCO run differs or requires --resume')
        else:
            if any(p.name!='.assessment.lock' for p in out.iterdir()):
                raise PipelineError('Refusing ambiguous nonempty BUSCO output')
            version=subprocess.run([binary,'--version'],stdin=subprocess.DEVNULL,stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,check=False,timeout=min(args.timeout,30))
            atomic_json(out/'version.json',dict(returncode=version.returncode,output=version.stdout.decode(errors='replace')))
            atomic_json(out/'run.json',signature)
        old=[out/n for n in ('complete.json','assessment.tsv','busco_results.tsv') if (out/n).exists()]
        if old:
            history=out/'history'/str(time.time_ns()); history.mkdir(parents=True)
            for p in old: p.rename(history/p.name)
        sig=digest(signature); report=[]
        for row in rows:
            def action(work):
                count=normalize_proteins(row['source']['path'],work/'input.proteins.fa')
                execute([binary,'-i',str(work/'input.proteins.fa'),'-m','proteins','-l',str(lineage),
                         '--offline','--out_path',str(work),'-o','busco','--cpu',str(args.threads)],work,'busco',args.timeout)
                stats=busco_summary(work/'busco')
                result=dict(proteins=count,**stats); atomic_json(work/'assessment.json',result)
                return result
            stats=stage(out/'samples'/row['sample'],sig,action,args.resume)
            report.append(dict(sample=row['sample'],protein_fasta=row['source']['path'],
                screen_policy=row.get('screen_policy','unspecified'),**stats))
        write_tsv(out/'assessment.tsv',list(report[0]),report)
        write_tsv(out/'busco_results.tsv.pending',['sample','taxon','busco_dir','protein_fasta','cds_fasta','screen_policy'],[
            dict(sample=row['sample'],taxon=row.get('taxon') or row['sample'],
                busco_dir=str(out/'samples'/row['sample']/'busco'),protein_fasta=row['source']['path'],
                cds_fasta=str((manifest.parent/row['cds_fasta']).resolve()) if row.get('cds_fasta') else '',
                screen_policy=row.get('screen_policy','unspecified')) for row in rows])
        (out/'busco_results.tsv.pending').replace(out/'busco_results.tsv')
        atomic_json(out/'complete.json',dict(status='COMPLETE',scope='L2_protein_BUSCO_assessment',
            signature=sig,samples=sorted(seen),assessment_sha256=sha256(out/'assessment.tsv'),
            busco_results_sha256=sha256(out/'busco_results.tsv')))
        print('BUSCO_ASSESSMENT_COMPLETE',flush=True)
    finally:
        (lock/'owner.json').unlink(missing_ok=True); lock.rmdir()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--manifest',type=Path,required=True)
    p.add_argument('--lineage',type=Path,required=True)
    p.add_argument('--busco',default='busco')
    p.add_argument('--output-dir',type=Path,required=True)
    p.add_argument('--threads',type=int,default=1)
    p.add_argument('--timeout',type=float,default=86400)
    p.add_argument('--resume',action='store_true')
    p.add_argument('--allow-local',action='store_true')
    run(p.parse_args())


if __name__=='__main__':
    try: main()
    except (ValueError,OSError,subprocess.SubprocessError) as exc:
        print(f'ERROR: {exc}',file=sys.stderr); sys.exit(1)
