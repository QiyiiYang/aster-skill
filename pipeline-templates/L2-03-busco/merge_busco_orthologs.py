#!/usr/bin/env python3
"""Collect existing BUSCO results using an explicit expected-sample manifest."""
import argparse
import json
import os
from pathlib import Path
import shutil
import signal
import sys
import threading
from Bio.Data import CodonTable

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from workflow_io import PipelineError, atomic_json, digest, file_info, sha256, stage
from busco_marker_io import collect, lineage_info, manifest
from busco_markers import archive, signature


def merge(sample_manifest,lineage,output,sequence_type='nucleotide',resume=False,genetic_code=1):
    listing=Path(sample_manifest).resolve(strict=True)
    rows=manifest(listing,'collect'); info=lineage_info(lineage); out=Path(output).resolve()
    if genetic_code not in CodonTable.unambiguous_dna_by_id: raise PipelineError('Unknown genetic code')
    if sequence_type not in ('nucleotide','protein','auto'): raise PipelineError('Invalid sequence type')
    for row in rows:
        for key in ('busco_dir','protein_fasta','cds_fasta'):
            if not row.get(key): continue
            source=Path(row[key])
            if source==out or out in source.parents or key=='busco_dir' and source in out.parents:
                raise PipelineError('Native inputs and collector output must be separate')
    if out==listing or out in listing.parents or out==Path(info['path']) or out in Path(info['path']).parents:
        raise PipelineError('Manifest and lineage must stay outside output')
    sig=signature(); sig.update(collector=sha256(__file__),manifest=file_info(listing),rows=rows,
        lineage=info,sequence_type=sequence_type,genetic_code=genetic_code)
    out.mkdir(parents=True,exist_ok=True); lock=out/'.collection.lock'
    try: lock.mkdir()
    except FileExistsError as exc: raise PipelineError('BUSCO collection lock exists; inspect before removing') from exc
    cancel=threading.Event(); active=False
    handlers={s:signal.signal(s,lambda _n,_f:cancel.set()) for s in (signal.SIGTERM,signal.SIGINT)}
    try:
        atomic_json(lock/'owner.json',dict(pid=os.getpid()))
        if (out/'run.json').exists():
            if not resume or json.loads((out/'run.json').read_text())!=sig:
                raise PipelineError('Existing BUSCO collection differs or requires --resume; use a new output')
        else:
            if any(p.name!='.collection.lock' for p in out.iterdir()): raise PipelineError('Refusing ambiguous output')
            atomic_json(out/'run.json',sig)
        archive(out); active=True; key=digest(sig)
        result=stage(out/'dataset',key,lambda work:collect(work,rows,info,sequence_type,out/'dataset',genetic_code,cancel),resume)
        for name in ('l3_inputs.tsv','assessment.tsv','busco_results.tsv'):
            if cancel.is_set(): raise PipelineError('BUSCO collection cancelled')
            pending=out/(name+'.pending'); shutil.copyfile(out/'dataset'/name,pending); pending.replace(out/name)
        if cancel.is_set(): raise PipelineError('BUSCO collection cancelled before completion')
        atomic_json(out/'complete.json',dict(status='COMPLETE',scope='BUSCO_existing_result_collection',
            signature=key,expected_samples=len(rows),l3_inputs_sha256=sha256(out/'l3_inputs.tsv'),
            dataset_sha256=sha256(out/'dataset/complete.json')))
        return result['loci'],result['complete_loci'],result['sequence_type'],result['samples']
    except BaseException as exc:
        if active: archive(out)
        atomic_json(out/'failure.json',dict(error=str(exc))); raise
    finally:
        for s,handler in handlers.items(): signal.signal(s,handler)
        (lock/'owner.json').unlink(missing_ok=True)
        lock.rmdir()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--manifest',type=Path,required=True,help='sample,busco_dir TSV; optional taxon,protein_fasta,cds_fasta')
    p.add_argument('--lineage',type=Path,required=True,help='Explicit local lineage directory')
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--sequence-type',choices=('nucleotide','protein','auto'),default='nucleotide')
    p.add_argument('--genetic-code',type=int,default=1); p.add_argument('--resume',action='store_true')
    args=p.parse_args()
    result=merge(args.manifest,args.lineage,args.output,args.sequence_type,args.resume,args.genetic_code)
    print('BUSCO_COLLECTION_COMPLETE',result,flush=True)


if __name__=='__main__':
    try: main()
    except (OSError,ValueError) as exc:
        print(f'ERROR: {exc}',file=sys.stderr); sys.exit(1)
