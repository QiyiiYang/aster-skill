#!/usr/bin/env python3
"""Publish an explicit cleaned-read handoff only after all L1 fastp outputs validate."""
import argparse
from pathlib import Path
import sys
import time

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from workflow_io import atomic_json, sha256, write_tsv
from read_handoff import label, qc_sample


def invalidate(root):
    old=[root/n for n in ('cleaned_reads.tsv','qc_manifest.complete.json') if (root/n).exists()]
    if old:
        dest=root/'manifest_history'/str(time.time_ns()); dest.mkdir(parents=True)
        for path in old: path.rename(dest/path.name)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('phase',choices=('invalidate','publish')); p.add_argument('--output-dir',type=Path,required=True)
    p.add_argument('--samples',nargs='+'); p.add_argument('--data-type',choices=('wgs','target-capture','unspecified'),default='unspecified')
    a=p.parse_args(); root=a.output_dir.resolve(); root.mkdir(parents=True,exist_ok=True)
    invalidate(root)
    if a.phase=='invalidate': return
    if not a.samples or len(a.samples)!=len(set(a.samples)): p.error('Specify unique expected sample names')
    rows=[]; receipts=[]
    for name in a.samples:
        label(name)
        row=dict(sample=name,taxon=name,data_type=a.data_type,layout='paired',qc_status='complete',
                 r1=str(root/'02_trimmed'/f'{name}_R1.trimmed.fastq.gz'),
                 r2=str(root/'02_trimmed'/f'{name}_R2.trimmed.fastq.gz'),
                 qc_report=str(root/'02_trimmed'/f'{name}_fastp.json'))
        files,metrics=qc_sample(row,root); rows.append(row); receipts.append(dict(sample=name,files=files,metrics=metrics))
    fields=['sample','taxon','data_type','layout','r1','r2','qc_report','qc_status']
    pending=root/'cleaned_reads.tsv.pending'
    write_tsv(pending,fields,rows)
    pending.replace(root/'cleaned_reads.tsv')
    atomic_json(root/'qc_manifest.complete.json',dict(scope='L1_WGS_target_capture_QC',samples=receipts,
        manifest_sha256=sha256(root/'cleaned_reads.tsv')))
    print('L1_QC_HANDOFF_COMPLETE',flush=True)


if __name__=='__main__':
    try: main()
    except (OSError,ValueError) as exc:
        print(f'ERROR: {exc}',file=sys.stderr); sys.exit(1)
