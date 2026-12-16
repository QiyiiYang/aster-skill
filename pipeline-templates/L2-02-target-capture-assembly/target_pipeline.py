#!/usr/bin/env python3
"""QC'd paired reads -> validated unaligned target loci; alignment belongs to L3."""
from __future__ import annotations
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
import sys
import tempfile
import threading
import time
from Bio import __version__ as BIO_VERSION

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from workflow_io import PipelineError, atomic_json, digest, execute, file_info, read_tsv, sha256, stage, write_tsv
from execution_context import allocation_id, allocation_cpus, allocation_memory_mb
from target_io import (export_loci, fasta, native_captus, native_gm, native_hybpiper,
                       normalize_sample, references, samples, write_prepared)

MODES={'captus':{'cds','supercontig','cds_family','supercontig_family'},
       'hybpiper':{'cds','supercontig','cds_family'},'geneminer2':{'contig','contig_family'}}
DEFAULTS=dict(threads=4,max_concurrent=1,memory_mb=4096,timeout_seconds=172800,
    reference_kind='dna',locus_rule='id',captus_preset='CAPSKIM',max_paralogs=-1,
    subsample_pairs=0,genetic_code=1,hybpiper_mapper='bwa',assembly_mode='original',uce_rescue=False)


def configuration(path,engine_override=None):
    raw=json.loads(path.read_text(encoding='utf-8-sig'))
    allowed=set(DEFAULTS)|{'engine','tool','expected_version','reference','probe_map','modes','resource_files'}
    if not isinstance(raw,dict) or set(raw)-allowed: raise PipelineError('Unknown/non-object target configuration')
    cfg={**DEFAULTS,**raw}; engine=cfg.get('engine')
    if engine not in MODES or engine_override and engine_override!=engine:
        raise PipelineError('Select matching engine: captus, hybpiper, geneminer2')
    modes=cfg.setdefault('modes',['contig'] if engine=='geneminer2' else ['cds'])
    if not isinstance(modes,list) or not modes or len(set(modes))!=len(modes) or not set(modes)<=MODES[engine]:
        raise PipelineError(f'Unsupported mode for {engine}; supported: {sorted(MODES[engine])}')
    for key in ('threads','max_concurrent','memory_mb','timeout_seconds','genetic_code'):
        if type(cfg[key]) is not int or cfg[key]<1: raise PipelineError(f'Positive integer required: {key}')
    if cfg['max_concurrent']>cfg['threads']: raise PipelineError('Concurrency exceeds total thread budget')
    if type(cfg['max_paralogs']) is not int or cfg['max_paralogs'] < -1 or type(cfg['subsample_pairs']) is not int or cfg['subsample_pairs']<0:
        raise PipelineError('Invalid paralog/subsampling setting')
    if cfg['reference_kind'] not in ('dna','protein') or cfg['locus_rule'] not in ('id','last-hyphen'):
        raise PipelineError('Specify reference_kind dna/protein and locus_rule id/last-hyphen')
    if engine=='geneminer2' and cfg['reference_kind']!='dna': raise PipelineError('GeneMiner2 contig recovery requires DNA references')
    if cfg['hybpiper_mapper'] not in ('bwa','diamond','blastx') or cfg['hybpiper_mapper']=='bwa' and cfg['reference_kind']=='protein' and engine=='hybpiper':
        raise PipelineError('BWA needs DNA references; select diamond/blastx for proteins')
    if cfg['captus_preset'] not in ('CAPSKIM','WGS') or cfg['assembly_mode'] not in ('original','uce') or type(cfg['uce_rescue']) is not bool:
        raise PipelineError('Invalid assembly preset/mode/rescue')
    if cfg['uce_rescue'] and cfg['assembly_mode']!='uce': raise PipelineError('UCE rescue requires uce mode')
    expected=cfg.get('expected_version')
    if not isinstance(expected,str) or not re.fullmatch(r'\d+(?:\.\d+){1,3}',expected):
        raise PipelineError('Pin expected_version explicitly, e.g. 1.6.6 or 2.3.4')
    def resolve(value):
        p=Path(value); return (p if p.is_absolute() else path.parent/p).resolve(strict=True)
    refs={}
    for key in ('reference','probe_map'):
        if key=='probe_map' and not cfg.get(key): cfg[key]=None; continue
        if not isinstance(cfg.get(key),str): raise PipelineError(f'Configuration needs {key} path')
        cfg[key]=str(resolve(cfg[key])); refs[key]=file_info(cfg[key])
    tool=cfg.get('tool'); tool=[tool] if isinstance(tool,str) else tool
    if not isinstance(tool,list) or not tool or not all(isinstance(v,str) and v for v in tool):
        raise PipelineError('tool must be an executable or argv prefix')
    binary=shutil.which(tool[0]) or str(resolve(tool[0]))
    if not os.access(binary,os.X_OK): raise PipelineError('Tool is not executable')
    cfg['tool']=[str(Path(binary).resolve()),*tool[1:]]
    dependencies=cfg.get('resource_files',[])
    if not isinstance(dependencies,list): raise PipelineError('resource_files must be a list')
    refs['tools']=[file_info(p) for p in cfg['tool'] if Path(p).is_file()]
    refs['resource_files']=[file_info(resolve(p)) for p in dependencies]
    return cfg,refs


def tool_interface(cfg):
    outputs={}
    def probe(name,args):
        p=subprocess.run(cfg['tool']+args,stdin=subprocess.DEVNULL,stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,timeout=30,check=False)
        text=p.stdout.decode(errors='replace')
        if p.returncode: raise PipelineError(f'Tool {name} probe failed: {text[-1500:]}')
        outputs[name]=dict(command=cfg['tool']+args,output=text[:100000]); return text
    version=probe('version',['--version'])
    if not re.search(r'(?<![\d.])'+re.escape(cfg['expected_version'])+r'(?![\d.])',version):
        raise PipelineError('Tool does not match pinned expected_version')
    engine=cfg['engine']
    if engine=='captus': requirements={'assemble':['--threads','--preset','--ram','--concurrent'],
                                     'extract':['--max_paralogs','--keep_all','--nuc_transtable']}
    elif engine=='hybpiper':
        requirements={'assemble':['--cpu','--prefix','--hybpiper_output','--keep_intermediate_files'],
                      'retrieve_sequences':['--hybpiper_dir','--sample_names','--fasta_dir']}
        if 'cds_family' in cfg['modes']: requirements['paralog_retriever']=['--hybpiper_dir','--fasta_dir_all','--fasta_dir_no_chimeras']
    else: requirements={'':['-f','-r','-o','-p','--assembly-mode']}
    for subcommand,flags in requirements.items():
        text=probe(subcommand or 'help',([subcommand] if subcommand else [])+['--help'])
        if any(flag not in text for flag in flags): raise PipelineError(f'Unsupported {engine} CLI: missing required options for {subcommand}')
        if engine=='geneminer2':
            if 'tipseek' in (version+' '+text).lower(): raise PipelineError('TipSeek is a different CLI; do not substitute it for the pinned GeneMiner2 adapter')
            if cfg['assembly_mode'] not in text: raise PipelineError('Installed GeneMiner2 lacks requested assembly mode')
            if cfg['uce_rescue'] and '--uce-rescue-reads' not in text: raise PipelineError('Installed GeneMiner2 lacks UCE rescue')
    return outputs


def archive_public(out):
    paths=[out/name for name in ('complete.json','l3_inputs.tsv','failure.json') if (out/name).exists()]
    if paths:
        history=out/'history'/str(time.time_ns()); history.mkdir(parents=True)
        for p in paths: p.rename(history/p.name)


def signature(code,**values):
    module=Path(__file__).resolve().parent
    return dict(code={p:sha256(module/p) for p in code},
        shared_io=sha256(module.parent/'workflow_io.py'),reads=sha256(module.parent/'rna_reads.py'),
        execution_context=sha256(module.parent/'execution_context.py'),python=sys.version,biopython=BIO_VERSION,
        read_handoff=sha256(module.parent/'read_handoff.py'),
        path=os.environ.get('PATH',''),**values)


def one_sample(work,row,cfg,prepared,scratch,threads,memory,cancel):
    sample=row['sample']; native=work/'native'; native.mkdir()
    tool=cfg['tool']; timeout=cfg['timeout_seconds']; ref=prepared/'reference.fa'
    loci={r['locus'] for r in read_tsv(prepared/'probe_map.tsv',('locus',))}
    engine=cfg['engine']; modes=cfg['modes']
    def call(args,name): execute(tool+args,work,name,timeout,cancel_event=cancel)
    if engine=='captus':
        aliases=Path(tempfile.mkdtemp(prefix='target-'+sample+'-',dir=scratch))
        for mate in ('r1','r2'):
            source=Path(row[mate])
            with source.open('rb') as f: compressed=f.read(2)==b'\x1f\x8b'
            name=sample+'_'+mate.upper()+('.fastq.gz' if compressed else '.fastq')
            (aliases/name).symlink_to(source)
        atomic_json(work/'input_aliases.json',dict(directory=str(aliases),source=[row['r1'],row['r2']],cleanup='retained in scratch'))
        assembly=native/'assemblies'
        args=['assemble','-r',str(aliases),'-o',str(assembly),'--preset',cfg['captus_preset'],
              '--threads',str(threads),'--concurrent','1','--ram',str(max(1,memory//1024))]
        if cfg['subsample_pairs']: args+=['--sample_reads_target',str(cfg['subsample_pairs'])]
        call(args,'captus.assemble')
        assemblies=list(assembly.glob(f'{sample}__captus-asm/01_assembly/assembly.fasta'))
        if len(assemblies)!=1: raise PipelineError('CAPTUS failed to produce the expected sample assembly')
        for _ in fasta(assemblies[0]): pass
        extraction=native/'extractions'
        call(['extract','-a',str(assembly),'-n',str(ref),'-o',str(extraction),'--threads',str(threads),
              '--max_paralogs',str(cfg['max_paralogs']),'--nuc_transtable',str(cfg['genetic_code']),'--keep_all'],
              'captus.extract')
        records=native_captus(extraction,sample,modes,loci); prefix='extractions/'
    elif engine=='hybpiper':
        assembly=native/'assemblies'; assembly.mkdir()
        target='-t_dna' if cfg['reference_kind']=='dna' else '-t_aa'
        args=['assemble',target,str(ref),'-r',row['r1'],row['r2'],'--prefix',sample,
              '-o',str(assembly),'--cpu',str(threads),'--keep_intermediate_files']
        if cfg['hybpiper_mapper']!='blastx': args+=['--'+cfg['hybpiper_mapper']]
        call(args,'hybpiper.assemble')
        if not (assembly/sample).is_dir(): raise PipelineError('HybPiper sample directory missing')
        names=work/'namelist.txt'; names.write_text(sample+'\n')
        exports=native/'exports'; exports.mkdir()
        for mode in modes:
            if mode=='cds_family':
                call(['paralog_retriever',target,str(ref),'--hybpiper_dir',str(assembly),
                    '--fasta_dir_all',str(exports/mode),'--fasta_dir_no_chimeras',str(exports/'cds_no_chimeras'),str(names)],'hybpiper.'+mode)
            else:
                call(['retrieve_sequences',target,str(ref),'--hybpiper_dir',str(assembly),
                    '--sample_names',str(names),'--fasta_dir',str(exports/mode),
                    'dna' if mode=='cds' else 'supercontig'],'hybpiper.'+mode)
        records=native_hybpiper(exports,sample,modes,loci); prefix='exports/'
    else:
        listing=work/'sample.native.tsv'
        # GeneMiner2 expects data rows only. Never emit a fake header as a sample.
        listing.write_text(f'{sample}\t{row["r1"]}\t{row["r2"]}\n')
        gm=native/'geneminer2'
        args=['-f',str(listing),'-r',str(prepared/'probes_split'),'-o',str(gm),'-p',str(threads),
              '--assembly-mode',cfg['assembly_mode']]
        if cfg['uce_rescue']: args+=['--uce-rescue-reads']
        call(args,'geneminer2.assemble')
        records=native_gm(gm,modes,loci); prefix='geneminer2/'
    def mapped():
        for rec in records:
            if cancel.is_set(): raise PipelineError('Target task cancelled')
            rec['source']=prefix+rec['source']; yield rec
    return normalize_sample(work,sample,mapped(),modes)


def run(a):
    if not allocation_id() and not a.allow_local: raise PipelineError('Run inside an allocated compute job; local tests need --allow-local')
    config=a.config.resolve(strict=True); cfg,refs=configuration(config,a.tool)
    if allocation_cpus() and cfg['threads']>allocation_cpus(): raise PipelineError('Threads exceed allocation')
    if allocation_memory_mb() and cfg['memory_mb']>allocation_memory_mb(): raise PipelineError('Memory budget exceeds allocation')
    out=a.output_dir.resolve(); scratch=a.scratch_root.resolve(strict=True)
    if not scratch.is_dir() or out==scratch or out in scratch.parents or any(c.isspace() for c in str(out)+str(scratch)):
        raise PipelineError('Use separate whitespace-free output and existing scratch directories')
    listing=a.samples.resolve(strict=True); rows=samples(listing)
    if any(out in Path(r[k]).parents for r in rows for k in ('r1','r2','qc_report')):
        raise PipelineError('QC inputs must remain outside output')
    prepared_refs=references(Path(cfg['reference']),cfg['reference_kind'],cfg['locus_rule'],Path(cfg['probe_map']) if cfg['probe_map'] else None)
    versions=tool_interface(cfg)
    sig=signature(['target_pipeline.py','target_io.py'],config=cfg,config_file=file_info(config),
                  reference_files=refs,manifest=file_info(listing),samples=rows)
    out.mkdir(parents=True,exist_ok=True); lock=out/'.target.lock'
    try: lock.mkdir()
    except FileExistsError as exc: raise PipelineError('Target worker lock exists; inspect before removing') from exc
    cancel=threading.Event()
    old_handlers={s:signal.signal(s,lambda _number,_frame:cancel.set()) for s in (signal.SIGTERM,signal.SIGINT)}
    active=False
    try:
        atomic_json(lock/'owner.json',dict(pid=os.getpid()))
        if (out/'run.json').exists():
            if not a.resume or json.loads((out/'run.json').read_text())!=sig:
                raise PipelineError('Existing target run differs or requires --resume; use a new output for changed inputs/configuration')
        else:
            if any(p.name!='.target.lock' for p in out.iterdir()): raise PipelineError('Refusing ambiguous nonempty output')
            atomic_json(out/'run.json',sig); atomic_json(out/'versions.json',versions)
        archive_public(out); active=True; key=digest(sig)
        stage(out/'prepared',key,lambda work:write_prepared(work,rows,prepared_refs),a.resume)
        workers=min(cfg['max_concurrent'],len(rows)); threads=cfg['threads']//workers; memory=cfg['memory_mb']//workers
        if memory<1024: raise PipelineError('Reserve at least 1024 MB per concurrent sample')
        def process(row):
            return stage(out/'samples'/row['sample'],digest([key,row['sample']]),
                lambda work:one_sample(work,row,cfg,out/'prepared',scratch,threads,memory,cancel),a.resume)
        errors=[]
        with ThreadPoolExecutor(max_workers=workers) as pool:
            tasks={pool.submit(process,row):row['sample'] for row in rows}
            for future in as_completed(tasks):
                try: future.result()
                except Exception as exc:
                    errors.append(f'{tasks[future]}: {exc}'); cancel.set()
        if errors or cancel.is_set(): raise PipelineError('Sample failures/cancellation; no cohort handoff published: '+'; '.join(errors))
        loci={r['locus'] for r in prepared_refs}
        stage(out/'dataset',key,lambda work:export_loci(work,rows,out/'samples',cfg['modes'],loci,cancel_event=cancel),a.resume)
        if cancel.is_set(): raise PipelineError('Target task cancelled before publishing')
        write_tsv(out/'l3_inputs.tsv.pending',['mode','fasta_dir','sequence_map','sample_map','loci','sequence_type','copy_state','expected_taxa'],[
            dict(mode=m,fasta_dir=str(out/'dataset/per_locus'/m),sequence_map=str(out/'dataset/sequence_map.tsv'),
                sample_map=str(out/'dataset/sample_map.tsv'),loci=str(out/'dataset/loci.tsv'),sequence_type='nucleotide',
                copy_state='multiple_candidates' if m.endswith('_family') else 'one_per_sample',expected_taxa=len(rows)) for m in cfg['modes']])
        if cancel.is_set(): raise PipelineError('Target task cancelled while publishing')
        (out/'l3_inputs.tsv.pending').replace(out/'l3_inputs.tsv')
        atomic_json(out/'complete.json',dict(status='COMPLETE',scope='target_recovery_unaligned',signature=key,
            l3_inputs_sha256=sha256(out/'l3_inputs.tsv'),dataset_receipt_sha256=sha256(out/'dataset/complete.json')))
        print('TARGET_RECOVERY_COMPLETE: unaligned loci and L3 mapping',flush=True)
    except BaseException as exc:
        if active: archive_public(out)
        atomic_json(out/'failure.json',dict(error=str(exc))); raise
    finally:
        for s,handler in old_handlers.items(): signal.signal(s,handler)
        (lock/'owner.json').unlink(missing_ok=True); lock.rmdir()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--samples',type=Path,required=True); p.add_argument('--config',type=Path,required=True)
    p.add_argument('--output-dir',type=Path,required=True); p.add_argument('--scratch-root',type=Path,required=True)
    p.add_argument('--tool',choices=tuple(MODES)); p.add_argument('--resume',action='store_true')
    p.add_argument('--allow-local',action='store_true'); run(p.parse_args())


if __name__=='__main__':
    try: main()
    except (ValueError,OSError,subprocess.SubprocessError) as exc:
        print(f'ERROR: {exc}',file=sys.stderr); sys.exit(1)
