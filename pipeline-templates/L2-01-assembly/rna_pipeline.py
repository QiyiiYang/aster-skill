#!/usr/bin/env python3
"""QC RNA FASTQ -> Trinity -> coding sequences -> source screening (L2-01).

Python 3.10+ and Biopython. No orthology inference or tree building is run.
"""
from __future__ import annotations

import argparse
from collections import Counter
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import time

from Bio import SeqIO, __version__ as BIO_VERSION
from Bio.Seq import Seq

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from workflow_io import (PipelineError, sha256, digest, file_info, atomic_json,
                         write_tsv, read_tsv, execute, output_hashes, stage)


from rna_reads import fasta_stream, fastq_iter, read_metrics, load_samples
from execution_context import allocation_id, allocation_cpus, allocation_memory_mb

TOOLS = ('trinity','longorfs','predict','cd_hit_est','makeblastdb','blastp')
DEFAULTS = dict(threads=4, memory_gb=16, cdhit_memory_mb=2000,
                min_orf_aa=50, cdhit_identity=0.98,
                blast_evalue=1e-20, min_identity=30, min_query_coverage=50,
                score_ratio=1.2, max_target_seqs=25, screen_policy='report-only',
                timeout_seconds=172800, trinity_normalize_reads=True,
                transdecoder_version='5.7.1')
DNA = set('ACGTRYSWKMBDHVN')


def fasta_records(path, protein=False):
    seen = set()
    with fasta_stream(path) as f:
        for rec in SeqIO.parse(f,'fasta'):
            seq = str(rec.seq).upper()
            if rec.id in seen or not seq or not re.fullmatch(r'[A-Za-z0-9_.|:+-]+',rec.id):
                raise PipelineError(f'Empty sequence, duplicate or unsafe FASTA ID: {path}: {rec.id}')
            allowed = set('ACDEFGHIKLMNPQRSTVWYBXZJUO*') if protein else DNA
            if not set(seq)<=allowed:
                raise PipelineError(f'Invalid sequence alphabet: {path}: {rec.id}')
            seen.add(rec.id)
            yield rec.id,seq
    if not seen:
        raise PipelineError(f'Empty FASTA: {path}')


def write_fasta(path, records):
    with Path(path).open('w',encoding='utf-8') as f:
        for name,seq in records:
            f.write(f'>{name}\n{seq}\n')


def load_config(path):
    raw = json.loads(path.read_text(encoding='utf-8-sig'))
    allowed = set(DEFAULTS)|{'tools','target_reference','contaminant_reference','resource_files'}
    if not isinstance(raw,dict) or set(raw)-allowed:
        raise PipelineError('Unknown config fields or non-object config')
    cfg = {**DEFAULTS,**raw}
    for key in ('threads','memory_gb','cdhit_memory_mb','min_orf_aa',
                'max_target_seqs','timeout_seconds'):
        if type(cfg[key]) is not int or cfg[key]<1:
            raise PipelineError(f'Positive integer required: {key}')
    for key,low,high in [('cdhit_identity',0.9,1),('min_identity',0,100),('min_query_coverage',0,100)]:
        if type(cfg[key]) not in (float,int) or not math.isfinite(cfg[key]) or not low<=cfg[key]<=high:
            raise PipelineError(f'Invalid {key}')
    if (type(cfg['blast_evalue']) not in (int,float) or not 0<cfg['blast_evalue']<1
        or type(cfg['score_ratio']) not in (int,float) or not math.isfinite(cfg['score_ratio']) or cfg['score_ratio']<=1
        or type(cfg['trinity_normalize_reads']) is not bool):
        raise PipelineError('Invalid screening threshold or Trinity normalization setting')
    if cfg['screen_policy'] not in ('report-only','exclude-supported'):
        raise PipelineError('screen_policy must be report-only or exclude-supported')
    if not isinstance(cfg['transdecoder_version'],str) or not re.fullmatch(r'5\.\d+\.\d+',cfg['transdecoder_version']):
        raise PipelineError('This driver uses the TransDecoder 5.x two-command interface; configured baseline is 5.7.1')
    if cfg['screen_policy']=='exclude-supported' and not cfg.get('contaminant_reference'):
        raise PipelineError('exclude-supported requires an explicit non-target reference')
    if not isinstance(cfg.get('tools'),dict) or set(cfg['tools'])!=set(TOOLS):
        raise PipelineError(f'tools must specify exactly {TOOLS}')
    def resolve(value):
        p = Path(value)
        return (p if p.is_absolute() else path.parent/p).resolve(strict=True)
    files = {}
    for key in ('target_reference','contaminant_reference'):
        if key=='contaminant_reference' and not cfg.get(key):
            cfg[key] = None; continue
        if not isinstance(cfg.get(key),str):
            raise PipelineError(f'Config needs {key} FASTA path')
        p = resolve(cfg[key]); cfg[key] = str(p); files[key] = file_info(p)
    tools,tool_files = {},{}
    for name,value in cfg['tools'].items():
        prefix = [value] if isinstance(value,str) else value
        if not isinstance(prefix,list) or not prefix or not all(isinstance(v,str) and v for v in prefix):
            raise PipelineError(f'Tool must be a path or argv prefix: {name}')
        first = shutil.which(prefix[0])
        if not first:
            candidate = resolve(prefix[0])
            if not os.access(candidate,os.X_OK):
                raise PipelineError(f'Tool is not executable: {name}')
            first = str(candidate)
        prefix = [str(Path(first).resolve()),*prefix[1:]]
        tools[name] = prefix
        tool_files[name] = [file_info(v) for v in prefix if Path(v).is_file()]
    cfg['tools'] = tools
    resources = cfg.get('resource_files',[])
    if not isinstance(resources,list):
        raise PipelineError('resource_files must be a list of dependency paths')
    files['resource_files'] = [file_info(resolve(v)) for v in resources]
    return cfg,files,tool_files


def collect_versions(tools, timeout):
    versions = {}
    for name,prefix in tools.items():
        flag = '-version' if name in ('blastp','makeblastdb') else '-h' if name=='cd_hit_est' else '--version'
        run = subprocess.run(prefix+[flag],stdin=subprocess.DEVNULL,stdout=subprocess.PIPE,
                             stderr=subprocess.STDOUT,timeout=min(timeout,30),check=False)
        versions[name] = dict(command=prefix+[flag],returncode=run.returncode,
                              output=run.stdout[:20000].decode('utf-8',errors='replace'))
    return versions


def coding_sequences(cds_path, pep_path, work, minimum):
    cds = dict(fasta_records(cds_path)); pep = dict(fasta_records(pep_path,protein=True))
    if set(cds)!=set(pep):
        raise PipelineError('TransDecoder CDS/protein ID sets differ')
    kept,report = [],[]
    for name,seq in cds.items():
        reason = ''
        translated = str(Seq(seq).translate()) if len(seq)%3==0 else ''
        if not translated: reason = 'CDS_length_not_multiple_of_three'
        elif len(translated.rstrip('*'))<minimum: reason = 'short_ORF'
        elif not set(translated.rstrip('*'))-{'X'}: reason = 'all_unknown_protein'
        # Protein is derived from the representative CDS under the standard code.
        # Keep original predictor PEP for audit; do not mix nucleotide/protein IDs.
        if not reason: kept.append((name,seq))
        report.append(dict(id=name,retained=not bool(reason),reason=reason or 'valid',
            internal_stop_count=translated.removesuffix('*').count('*'),terminal_stop=int(translated.endswith('*'))))
    if not kept: raise PipelineError('No valid coding sequences remain')
    write_fasta(work/'valid.cds.fa',kept)
    write_tsv(work/'coding_review.tsv',['id','retained','reason','internal_stop_count','terminal_stop'],report)
    return {'predicted':len(cds),'valid':len(kept),'rejected':len(cds)-len(kept)}


def best_hits(path, queries, reference_ids, cfg):
    best = {}
    with Path(path).open() as f:
        for line in f:
            fields = line.rstrip('\n').split('\t')
            if len(fields)!=9: raise PipelineError('Expected 9-column BLAST tabular output')
            q,s = fields[:2]
            if q not in queries or s not in reference_ids:
                raise PipelineError('BLAST output contains unknown query/reference ID')
            identity,length,qlen,slen,evalue,score,coverage = map(float,fields[2:])
            if (not all(math.isfinite(x) for x in (identity,length,qlen,slen,evalue,score,coverage))
                or not 0<=identity<=100 or not 0<=coverage<=100 or length<=0 or slen<=0
                or qlen!=len(queries[q]) or evalue<0 or score<=0):
                raise PipelineError('Invalid BLAST numeric fields/query length')
            if evalue<=cfg['blast_evalue'] and identity>=cfg['min_identity'] and coverage>=cfg['min_query_coverage']:
                if q not in best or score>best[q]['bitscore']:
                    best[q] = dict(subject=s,bitscore=score,evalue=evalue,identity=identity,query_coverage=coverage)
    return best


def screen_records(cds, proteins, target, non_target, cfg, work):
    counts = Counter(); kept_cds=[]; kept_pep=[]; removed_cds=[]; removed_pep=[]; report=[]
    for name,protein in proteins.items():
        t,c = target.get(name),non_target.get(name)
        if t and c:
            category = ('non_target_supported' if c['bitscore']>=cfg['score_ratio']*t['bitscore']
                        else 'target_supported' if t['bitscore']>=cfg['score_ratio']*c['bitscore'] else 'ambiguous')
        else:
            category = 'target_supported' if t else 'non_target_supported' if c else 'unresolved'
        retain = not (cfg['screen_policy']=='exclude-supported' and category=='non_target_supported')
        (kept_cds if retain else removed_cds).append((name,cds[name]))
        (kept_pep if retain else removed_pep).append((name,protein))
        counts[category] += 1
        report.append(dict(id=name,assessment=category,retained=retain,
                           target_hit=json.dumps(t or {},sort_keys=True),non_target_hit=json.dumps(c or {},sort_keys=True)))
    if not kept_pep: raise PipelineError('No proteins remain under the selected screening policy')
    write_fasta(work/'screened.cds.fa',kept_cds); write_fasta(work/'screened.proteins.fa',kept_pep)
    write_fasta(work/'excluded.cds.fa',removed_cds); write_fasta(work/'excluded.proteins.fa',removed_pep)
    write_tsv(work/'screening.tsv',['id','assessment','retained','target_hit','non_target_hit'],report)
    return dict(counts=counts,retained=len(kept_pep),excluded=len(removed_pep),policy=cfg['screen_policy'])


def cluster_membership(path, source, representatives):
    clusters=[]; current=[]
    for line in Path(path).read_text().splitlines():
        if line.startswith('>Cluster '):
            if current: clusters.append(current)
            current=[]
        else:
            match = re.search(r'>\s*(\S+?)\.\.\.',line)
            if not match: raise PipelineError('Malformed CD-HIT cluster membership')
            current.append((match[1],line.rstrip().endswith('*')))
    if current: clusters.append(current)
    members=[name for cluster in clusters for name,_ in cluster]
    if len(members)!=len(set(members)) or set(members)!=set(source):
        raise PipelineError('CD-HIT cluster membership does not cover predicted CDS exactly once')
    mapping=[]; rep_ids=set()
    for cluster in clusters:
        reps=[name for name,is_rep in cluster if is_rep]
        if len(reps)!=1: raise PipelineError('Each CD-HIT cluster needs exactly one representative')
        rep_ids.add(reps[0])
        mapping.extend(dict(original_id=name,representative_id=reps[0]) for name,_ in cluster)
    if rep_ids!=set(representatives):
        raise PipelineError('CD-HIT representatives do not match cluster membership')
    return mapping


def run(args):
    out = args.output_dir.resolve()
    if not allocation_id() and not args.allow_local:
        raise PipelineError('Run within SLURM; --allow-local is only for reviewed small tests')
    cfg,refs,tool_files = load_config(args.config.resolve(strict=True))
    if allocation_cpus() and cfg['threads']>allocation_cpus():
        raise PipelineError('Configured threads exceed SLURM allocation')
    allocated_mb = allocation_memory_mb()
    if allocated_mb and max(cfg['memory_gb']*1024,cfg['cdhit_memory_mb'])>allocated_mb:
        raise PipelineError('Configured memory exceeds SLURM allocation')
    scratch = args.scratch_root.resolve(strict=True)
    if not scratch.is_dir() or out==scratch or out in scratch.parents or any(c.isspace() for c in str(out)+str(scratch)):
        raise PipelineError('Use separate whitespace-free output and existing scratch directories')
    samples = load_samples(args.samples.resolve(strict=True),out)
    versions = collect_versions(cfg['tools'],cfg['timeout_seconds'])
    for key in ('longorfs','predict'):
        if not re.search(r'(?<![\d.])'+re.escape(cfg['transdecoder_version'])+r'(?![\d.])',versions[key]['output']):
            raise PipelineError(f'{key} must report configured TransDecoder {cfg["transdecoder_version"]}')
    signature = dict(schema=1,scope='L2_RNA_assembly_preparation',config=cfg,config_file=file_info(args.config),
                     samples=samples,manifest=file_info(args.samples),references=refs,tool_files=tool_files,
                     script=sha256(__file__),rna_reads=sha256(Path(__file__).resolve().parents[1]/'rna_reads.py'),shared_io=sha256(Path(__file__).resolve().parents[1]/'workflow_io.py'),
                     execution_context=sha256(Path(__file__).resolve().parents[1]/'execution_context.py'),
                     python=sys.version,biopython=BIO_VERSION,
                     environment=dict(path=os.environ.get('PATH',''),conda_prefix=os.environ.get('CONDA_PREFIX','')))
    out.mkdir(parents=True,exist_ok=True)
    marker = out/'.rna.lock'
    try: marker.mkdir()
    except FileExistsError as exc: raise PipelineError(f'Worker lock exists: {marker}; inspect before removing stale lock') from exc
    try:
        atomic_json(marker/'owner.json',{'pid':os.getpid()})
        if (out/'run.json').exists():
            if not args.resume or json.loads((out/'run.json').read_text())!=signature:
                raise PipelineError('Existing run differs or needs --resume; choose a new output directory')
        else:
            if any(p.name!='.rna.lock' for p in out.iterdir()): raise PipelineError('Refusing ambiguous nonempty output')
            atomic_json(out/'run.json',signature); atomic_json(out/'versions.json',versions)
        published = [out/name for name in ('complete.json','results.tsv','summary.tsv','protein_inputs.tsv') if (out/name).exists()]
        if published:
            history = out/'history'/str(time.time_ns()); history.mkdir(parents=True)
            for p in published: p.rename(history/p.name)
        sig = digest(signature)
        tools = cfg['tools']; timeout = cfg['timeout_seconds']; threads = str(cfg['threads'])
        def references(work):
            mappings=[]; counts={}
            for role in ('target','contaminant'):
                source = cfg[role+'_reference']
                if not source: continue
                records=[]
                for i,(name,seq) in enumerate(fasta_records(source,protein=True),1):
                    if not seq: raise PipelineError('Reference proteins must be nonempty')
                    identifier = role+'_'+str(i)
                    records.append((identifier,seq)); mappings.append(dict(role=role,id=identifier,original_id=name))
                write_fasta(work/(role+'.faa'),records); counts[role]=len(records)
                execute(tools['makeblastdb']+['-in',role+'.faa','-dbtype','prot','-out',role],work,role+'.makeblastdb',timeout)
                if not list(work.glob(role+'.p*')): raise PipelineError('makeblastdb produced no protein database')
            write_tsv(work/'reference_ids.tsv',['role','id','original_id'],mappings)
            return counts
        stage(out/'reference_db',sig,references,args.resume)
        reference_rows = read_tsv(out/'reference_db/reference_ids.tsv',('role','id','original_id'))
        reference_ids = {role:{r['id'] for r in reference_rows if r['role']==role} for role in ('target','contaminant')}
        summary=[]; results=[]
        for sample in samples:
            sample_id = sample['sample']; root = out/'samples'/sample_id
            sample_sig = digest([sig,sample_id])
            paths = [Path(s['path']) for s in sample['sources']]
            input_metrics = read_metrics(paths)
            def assemble(work):
                trinity_work = Path(tempfile.mkdtemp(prefix='rna-'+sample_id+'-',dir=scratch))/'trinity'
                atomic_json(work/'scratch.json',{'trinity_work':str(trinity_work),'cleanup':'allocation-managed; raw inputs untouched'})
                command = tools['trinity']+['--seqType','fq','--CPU',threads,'--max_memory',str(cfg['memory_gb'])+'G',
                                            '--output',str(trinity_work)]
                if sample['layout']=='paired': command += ['--left',str(paths[0]),'--right',str(paths[1])]
                else: command += ['--single',str(paths[0])]
                if sample['strandedness']: command += ['--SS_lib_type',sample['strandedness']]
                if not cfg['trinity_normalize_reads']: command += ['--no_normalize_reads']
                execute(command,work,'trinity',timeout)
                count=bases=0
                with (work/'transcripts.fa').open('w') as f:
                    for name,seq in fasta_records(trinity_work/'Trinity.fasta'):
                        f.write(f'>{name}\n{seq}\n'); count+=1; bases+=len(seq)
                return dict(transcripts=count,bases=bases)
            assembly = stage(root/'02_transcripts',sample_sig,assemble,args.resume)
            def predict(work):
                shutil.copyfile(root/'02_transcripts/transcripts.fa',work/'transcripts.fa')
                execute(tools['longorfs']+['-t','transcripts.fa','-m',str(cfg['min_orf_aa'])],work,'longorfs',timeout)
                execute(tools['predict']+['-t','transcripts.fa','--cpu',threads],work,'predict',timeout)
                return coding_sequences(work/'transcripts.fa.transdecoder.cds',work/'transcripts.fa.transdecoder.pep',work,cfg['min_orf_aa'])
            coding = stage(root/'03_coding',sample_sig,predict,args.resume)
            def deduplicate(work):
                source = dict(fasta_records(root/'03_coding/valid.cds.fa'))
                execute(tools['cd_hit_est']+['-i',str(root/'03_coding/valid.cds.fa'),'-o',str(work/'nr.cds.fa'),
                     '-c',str(cfg['cdhit_identity']),'-n','10' if cfg['cdhit_identity']>=0.95 else '8',
                     '-T',threads,'-M',str(cfg['cdhit_memory_mb']),'-d','0'],work,'cdhit',timeout)
                representatives = dict(fasta_records(work/'nr.cds.fa'))
                cluster = work/'nr.cds.fa.clstr'
                if not cluster.is_file() or not cluster.stat().st_size: raise PipelineError('Missing CD-HIT cluster membership')
                members = cluster_membership(cluster,source,representatives)
                named_cds=[]; named_pep=[]; mapping=[]
                for name,seq in representatives.items():
                    if name not in source or seq!=source[name]: raise PipelineError('CD-HIT representative differs from source CDS')
                    identifier = sample_id+'|'+name
                    named_cds.append((identifier,seq)); named_pep.append((identifier,str(Seq(seq).translate())))
                    mapping.append(dict(id=identifier,original_id=name))
                write_fasta(work/'proteins.fa',named_pep); write_fasta(work/'cds.fa',named_cds)
                write_tsv(work/'id_map.tsv',['id','original_id'],mapping)
                write_tsv(work/'clusters.tsv',['original_id','representative_id'],members)
                return dict(input_cds=len(source),representatives=len(representatives))
            nr = stage(root/'04_nonredundant',sample_sig,deduplicate,args.resume)
            def screen(work):
                cds = dict(fasta_records(root/'04_nonredundant/cds.fa'))
                proteins = dict(fasta_records(root/'04_nonredundant/proteins.fa',protein=True))
                hits = {}
                for role in ('target','contaminant'):
                    if not cfg[role+'_reference']: hits[role]={}; continue
                    output = work/(role+'.hits.tsv')
                    execute(tools['blastp']+['-query',str(root/'04_nonredundant/proteins.fa'),'-db',str(out/'reference_db'/role),
                        '-out',str(output),'-outfmt','6 qseqid sseqid pident length qlen slen evalue bitscore qcovhsp',
                        '-evalue',str(cfg['blast_evalue']),'-num_threads',threads,'-max_hsps','1',
                        '-max_target_seqs',str(cfg['max_target_seqs'])],work,role+'.blastp',timeout)
                    hits[role] = best_hits(output,proteins,reference_ids[role],cfg)
                return screen_records(cds,proteins,hits['target'],hits['contaminant'],cfg,work)
            screening = stage(root/'05_screening',sample_sig,screen,args.resume)
            summary.append(dict(sample=sample_id,reads_input=input_metrics['reads'],
                q30_input=input_metrics['q30_fraction'],transcripts=assembly['transcripts'],valid_cds=coding['valid'],
                nonredundant_cds=nr['representatives'],proteins_retained=screening['retained'],screen_policy=cfg['screen_policy'],
                target_supported=screening['counts'].get('target_supported',0),non_target_supported=screening['counts'].get('non_target_supported',0),
                ambiguous=screening['counts'].get('ambiguous',0),unresolved=screening['counts'].get('unresolved',0)))
            results.append(dict(sample=sample_id,transcripts=str(root/'02_transcripts/transcripts.fa'),
                cds=str(root/'05_screening/screened.cds.fa'),
                proteins=str(root/'05_screening/screened.proteins.fa'),screening=str(root/'05_screening/screening.tsv'),
                screen_policy=cfg['screen_policy']))
        write_tsv(out/'summary.tsv',list(summary[0]),summary); write_tsv(out/'results.tsv',list(results[0]),results)
        write_tsv(out/'protein_inputs.tsv',['sample','protein_fasta','screen_policy','screening'],[
            dict(sample=r['sample'],protein_fasta=r['proteins'],screen_policy=r['screen_policy'],screening=r['screening']) for r in results])
        atomic_json(out/'complete.json',dict(status='COMPLETE',scope='L2_RNA_assembly_preparation',signature=sig,
                    samples=[r['sample'] for r in samples],screen_policy=cfg['screen_policy'],
                    summary_sha256=sha256(out/'summary.tsv'),results_sha256=sha256(out/'results.tsv'),
                    protein_inputs_sha256=sha256(out/'protein_inputs.tsv')))
        print('RNA_PREPARATION_COMPLETE: coding sequences, screening evidence and protein manifest for L2',flush=True)
    finally:
        (marker/'owner.json').unlink(missing_ok=True); marker.rmdir()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--samples',type=Path,required=True)
    p.add_argument('--config',type=Path,required=True)
    p.add_argument('--output-dir',type=Path,required=True)
    p.add_argument('--scratch-root',type=Path,required=True)
    p.add_argument('--resume',action='store_true')
    p.add_argument('--allow-local',action='store_true')
    run(p.parse_args())


if __name__=='__main__':
    try: main()
    except (ValueError,OSError,subprocess.SubprocessError) as exc:
        print(f'ERROR: {exc}',file=sys.stderr); sys.exit(1)
