"""Shared completed-QC read contract; no dependency from L1 on an L2 module."""
import json
from pathlib import Path
import re
from workflow_io import PipelineError, file_info, read_tsv
from rna_reads import read_metrics

def label(value,kind='sample'):
    pattern=r'[A-Za-z0-9][A-Za-z0-9_.-]*' if kind=='sample' else r'[A-Za-z0-9][A-Za-z0-9_.]*'
    if not re.fullmatch(pattern,value) or '__' in value:
        raise PipelineError(f'Unsafe {kind} label: {value}; locus labels cannot contain hyphens')
    return value


def qc_sample(row,base):
    paths=[]; info={}
    if row.get('qc_status')!='complete' or row.get('layout','paired')!='paired':
        raise PipelineError('Target recovery requires completed L1 QC and paired reads')
    if row.get('data_type','unspecified') not in ('wgs','target-capture','unspecified'):
        raise PipelineError('L2 target recovery accepts WGS/target-capture, not RNA')
    for key in ('r1','r2','qc_report'):
        p=Path(row[key]); p=(p if p.is_absolute() else base/p).resolve(strict=True)
        info[key]=file_info(p); row[key]=str(p)
        if key!='qc_report': paths.append(p)
    if paths[0]==paths[1]: raise PipelineError('R1 and R2 must differ')
    metrics=read_metrics(paths)
    report=json.loads(Path(row['qc_report']).read_text(encoding='utf-8-sig'))
    try:
        before=report['summary']['before_filtering']['total_reads']
        after=report['summary']['after_filtering']['total_reads']
    except (KeyError,TypeError) as exc: raise PipelineError('L1 fastp report lacks read counts') from exc
    if type(before) is not int or type(after) is not int or before<after or after!=metrics['reads']:
        raise PipelineError('Cleaned FASTQ counts do not agree with L1 fastp report')
    return info,metrics


def samples(path):
    rows=read_tsv(path,('sample','r1','r2','qc_report','qc_status')); seen=set(); used_reads=set()
    for row in rows:
        label(row['sample'])
        if row['sample'] in seen: raise PipelineError('Duplicate sample label')
        seen.add(row['sample']); row['taxon']=row.get('taxon') or row['sample']
        label(row['taxon']); row['files'],row['metrics']=qc_sample(row,path.parent)
        paths={row['r1'],row['r2']}
        if paths&used_reads: raise PipelineError('The same read file is assigned to multiple samples')
        used_reads.update(paths)
    return rows
