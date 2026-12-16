#!/usr/bin/env python3
"""Single-node allocated job: stage-in -> execution workspace -> verified stage-out."""
from __future__ import annotations
import argparse
import csv
import getpass
import json
import os
from pathlib import Path
import re
import shutil
import signal
import socket
import subprocess
import sys
import tempfile
import time

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from workflow_io import PipelineError, atomic_json, execute, sha256
from execution_context import allocation_id, allocation_nodes


class JobSignal(RuntimeError):
    def __init__(self,number):
        self.number=number
        super().__init__(f'Received signal {number}; stopping payload and returning artifacts')


def relative(value):
    p=Path(value)
    if p.is_absolute() or not p.parts or any(x in ('.','..') for x in p.parts):
        raise PipelineError(f'Unsafe relative destination: {value}')
    return p


def inside(path,root):
    return path==root or root in path.parents


def entries(source):
    """File symlinks are materialized; directory links and special files stop."""
    if source.is_file(): return [(Path('.'),source)]
    if not source.is_dir(): raise PipelineError(f'File or directory required: {source}')
    result=[]
    for p in sorted(source.rglob('*')):
        if p.is_symlink() and p.is_dir(): raise PipelineError(f'Directory symlink needs an explicit staging plan: {p}')
        if p.is_file(): result.append((p.relative_to(source),p))
        elif not p.is_dir(): raise PipelineError(f'Unsupported filesystem entry: {p}')
    return result


def copy_file(source,target):
    before=source.stat(); checksum=sha256(source)
    target.parent.mkdir(parents=True,exist_ok=True)
    shutil.copy2(source,target)
    after=source.stat()
    if (before.st_size,before.st_mtime_ns)!=(after.st_size,after.st_mtime_ns) or sha256(target)!=checksum:
        raise PipelineError(f'Changed source or copy checksum mismatch: {source}')
    return dict(bytes=before.st_size,sha256=checksum,source=str(source),
                symlink_target=str(source.resolve()) if source.is_symlink() else None)


def copy_tree(source,target):
    listing=entries(source); receipt={}
    if source.is_dir(): target.mkdir(parents=True,exist_ok=False)
    for name,p in listing:
        dest=target if source.is_file() else target/name
        receipt[str(name)]=copy_file(p,dest)
    if [str(n) for n,_ in entries(source)]!=[str(n) for n,_ in listing]:
        raise PipelineError(f'Source directory changed during staging: {source}')
    return receipt


def expanded(value,tokens):
    for key,text in tokens.items(): value=value.replace('{'+key+'}',str(text))
    return value


def convert(value,mapping,tokens,base=None,allowed=(),reject_root=None):
    if isinstance(value,dict): return {k:convert(v,mapping,tokens,base,allowed,reject_root) for k,v in value.items()}
    if isinstance(value,list): return [convert(v,mapping,tokens,base,allowed,reject_root) for v in value]
    if not isinstance(value,str) or not value: return value
    value=expanded(value,tokens)
    candidate=Path(value)
    if not candidate.is_absolute():
        if base is None or not (base/candidate).exists(): return value
        candidate=(base/candidate).resolve()
    else: candidate=Path(os.path.normpath(str(candidate)))
    for source,target in sorted(mapping,key=lambda item:len(str(item[0])),reverse=True):
        if inside(candidate,source):
            result=target/candidate.relative_to(source)
            if reject_root is not None and not result.exists():
                raise PipelineError(f'Export mapped path is missing: {result}')
            return str(result)
    if reject_root is not None and inside(candidate,reject_root):
        raise PipelineError(f'Export refers to unarchived local data: {candidate}')
    if base is not None and not any(inside(candidate,p) for p in allowed):
        raise PipelineError(f'Undeclared shared path in configuration: {candidate}; stage it or list its tool root in allow_shared_paths')
    return value


def rewrite(source,target,kind,mapping,tokens,base=None,allowed=(),reject_root=None):
    target.parent.mkdir(parents=True,exist_ok=True)
    if kind=='json':
        data=json.loads(source.read_text(encoding='utf-8-sig'))
        atomic_json(target,convert(data,mapping,tokens,base,allowed,reject_root))
    elif kind=='tsv':
        with source.open(encoding='utf-8-sig',newline='') as f:
            reader=csv.DictReader(f,delimiter='\t'); fields=reader.fieldnames
            if not fields or len(set(fields))!=len(fields): raise PipelineError('TSV requires unique headers')
            rows=list(reader)
        if not rows or any(None in row or any(v is None for v in row.values()) for row in rows):
            raise PipelineError('Malformed or empty TSV')
        with target.open('w',encoding='utf-8',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n')
            writer.writeheader()
            writer.writerows(convert(row,mapping,tokens,base,allowed,reject_root) for row in rows)
    else: raise PipelineError('Configuration/export format must be json or tsv')


def runtime_files(root):
    files=[root/'SKILL.md']
    files += [p for p in sorted((root/'pipeline-templates').rglob('*'))
              if p.is_file() and p.suffix in ('.py','.sh') and not {'probes','__pycache__'}&set(p.relative_to(root).parts)]
    files += [root/'scripts'/name for name in ('render_template.py','audit_templates.py','runtime_binding.py','export_runtime.py')]
    if not (root/'SKILL.md').is_file() or not (root/'pipeline-templates/env/conda_init.sh').is_file():
        raise PipelineError('skill_root must contain the complete runtime package')
    return files


def load_spec(path,profile_path=None):
    profile=json.loads(profile_path.read_text(encoding='utf-8-sig')) if profile_path else {}
    site_fields={'skill_root','scratch_root','scratch_env','require_local_scratch','local_filesystems',
                 'allow_shared_paths','env_bin_dir','forbidden_hosts','conda_base_path'}
    if not isinstance(profile,dict) or set(profile)-site_fields: raise PipelineError('Unknown site-profile fields')
    task=json.loads(path.read_text(encoding='utf-8-sig'))
    if not isinstance(task,dict): raise PipelineError('Task specification must be an object')
    spec={**profile,**task}
    required={'run_name','skill_root','storage_dir','inputs','configs','command','output_budget_bytes'}
    optional={'scratch_root','scratch_env','require_local_scratch','local_filesystems','exports','timeout_seconds','allow_shared_paths','env_bin_dir','forbidden_hosts','render','conda_base_path'}
    if not isinstance(spec,dict) or required-set(spec) or set(spec)-required-optional:
        raise PipelineError('Invalid stage specification fields')
    if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*',spec['run_name']): raise PipelineError('Unsafe run_name')
    if type(spec['output_budget_bytes']) is not int or spec['output_budget_bytes']<1:
        raise PipelineError('Specify a positive output_budget_bytes for intermediate/output space')
    if type(spec.get('timeout_seconds',172800)) is not int or spec.get('timeout_seconds',172800)<1:
        raise PipelineError('timeout_seconds must be a positive integer')
    if not isinstance(spec['command'],list) or not spec['command'] or not all(isinstance(x,str) and x for x in spec['command']):
        raise PipelineError('command must be a nonempty argv array')
    targets=[]
    for group,prefix in (('inputs','inputs'),('configs','config')):
        if not isinstance(spec[group],list): raise PipelineError(f'{group} must be a list')
        for item in spec[group]:
            expected={'source','target'}|({'format'} if group=='configs' else set())
            if set(item)!=expected: raise PipelineError(f'Invalid {group} item')
            dest=relative(item['target'])
            if dest.parts[0]!=prefix: raise PipelineError(f'{group} destinations must be under {prefix}/')
            if not Path(item['source']).is_absolute(): raise PipelineError('Input/config sources require absolute paths')
            if any(inside(dest,p) or inside(p,dest) for p in targets): raise PipelineError('Overlapping stage targets')
            targets.append(dest)
    if any(not Path(spec[k]).is_absolute() for k in ('skill_root','storage_dir')):
        raise PipelineError('skill_root/storage_dir require absolute paths on the execution host')
    for key in ('scratch_root','env_bin_dir','conda_base_path'):
        if key in spec and not Path(spec[key]).is_absolute(): raise PipelineError(f'{key} requires an absolute path')
    if not isinstance(spec.get('allow_shared_paths',[]),list) or any(not isinstance(p,str) or not Path(p).is_absolute() for p in spec.get('allow_shared_paths',[])):
        raise PipelineError('allow_shared_paths must list absolute tool/environment roots')
    if type(spec.get('require_local_scratch',True)) is not bool: raise PipelineError('require_local_scratch must be boolean')
    if 'local_filesystems' in spec and (not isinstance(spec['local_filesystems'],list) or not spec['local_filesystems'] or not all(isinstance(x,str) and x for x in spec['local_filesystems'])):
        raise PipelineError('local_filesystems must list verified filesystem types')
    if not isinstance(spec.get('scratch_env',[]),list) or any(not isinstance(p,str) or not re.fullmatch(r'[A-Za-z_][A-Za-z0-9_]*',p) for p in spec.get('scratch_env',[])):
        raise PipelineError('scratch_env must list environment-variable names')
    for item in spec.get('exports',[]):
        if set(item)!={'source','target','format'} or relative(item['source']).parts[0]!='outputs':
            raise PipelineError('Exports must select an outputs/ file and a json/tsv format')
        relative(item['target'])
    names=[item['target'] for item in spec.get('exports',[])]
    if len(set(names))!=len(names): raise PipelineError('Duplicate export destinations')
    for item in spec.get('render',[]):
        if {'template','config','target'}-set(item) or set(item)-{'template','config','target','runtime'}:
            raise PipelineError('render needs template/config/target and optional runtime')
        if relative(item['template']).parts[0]!='pipeline-templates' or relative(item['config']).parts[0]!='config' or relative(item['target']).parts[0]!='jobs':
            raise PipelineError('render paths must be under pipeline-templates/, config/, jobs/ respectively')
        if 'runtime' in item and relative(item['runtime']).parts[0]!='config':
            raise PipelineError('render runtime must be a staged file under config/')
    return spec


def run(args):
    if not allocation_id() and not args.allow_local:
        raise PipelineError('Run inside SLURM or another verified allocation wrapper; storage/login execution is not permitted')
    if allocation_nodes()!=1: raise PipelineError('This adapter requires a single-node job')
    spec_path=args.spec.resolve(strict=True)
    profile_path=args.profile.resolve(strict=True) if args.profile else None
    spec=load_spec(spec_path,profile_path)
    host=socket.gethostname().split('.')[0]
    if host in spec.get('forbidden_hosts',[]): raise PipelineError(f'Refusing payload on configured storage/login host {host}')
    scratch_value=spec.get('scratch_root') or next((os.environ[n] for n in spec.get('scratch_env',['ASTER_WORK_ROOT','TMPDIR']) if os.environ.get(n)),None)
    if not scratch_value or not Path(scratch_value).is_absolute():
        raise PipelineError('Specify an absolute scratch_root or a verified scratch_env value; no site path is assumed')
    scratch=Path(scratch_value).resolve(strict=True)
    filesystem=subprocess.run(['findmnt','-n','-o','FSTYPE','-T',str(scratch)],capture_output=True,text=True,check=True).stdout.strip()
    local_types=spec.get('local_filesystems',['ext2','ext3','ext4','xfs','btrfs','zfs','tmpfs','ramfs','overlay'])
    if not filesystem or (spec.get('require_local_scratch',True) and filesystem not in local_types):
        raise PipelineError(f'scratch_root must be node-local, not {filesystem!r}')
    storage=Path(spec['storage_dir']).resolve()
    if inside(storage,scratch) or inside(scratch,storage): raise PipelineError('Storage and node-local scratch must be separate')
    skill=Path(spec['skill_root']).resolve(strict=True); code=runtime_files(skill)
    for item in spec['inputs']+spec['configs']:
        source=Path(item['source']).resolve(strict=True)
        if inside(storage,source) or inside(source,storage): raise PipelineError('Storage cannot overlap staged inputs/configs')
    needed=sum(p.stat().st_size for item in spec['inputs'] for _,p in entries(Path(item['source'])))
    needed+=sum(p.stat().st_size for p in code)+spec['output_budget_bytes']
    if shutil.disk_usage(scratch).free<needed: raise PipelineError(f'Insufficient scratch space: need at least {needed} bytes')
    storage.mkdir(parents=True,exist_ok=False)
    workspace=None; payload_code=None; failure=None; phase='STAGING'; staged={}; final=None
    def status(state,**extra):
        atomic_json(storage/'status.json',dict(state=state,phase=phase,host=host,
            job_id=allocation_id(),scheduler=os.environ.get('ASTER_SCHEDULER','slurm' if os.environ.get('SLURM_JOB_ID') else 'external'),workspace=str(workspace) if workspace else None,
            updated=time.time(),**extra))
    def interrupted(number,_frame): raise JobSignal(number)
    handlers={s:signal.signal(s,interrupted) for s in (signal.SIGTERM,signal.SIGINT,signal.SIGUSR1)}
    try:
        status('STAGING'); atomic_json(storage/'submitted_spec.json',spec)
        user=getpass.getuser()
        if not re.fullmatch(r'[A-Za-z0-9_.-]+',user): raise PipelineError('Unsafe local username')
        parent=scratch/user/'aster-skill'; parent.mkdir(parents=True,exist_ok=True)
        if not inside(parent.resolve(),scratch): raise PipelineError('Scratch user directory escaped root')
        job_label=re.sub(r'[^A-Za-z0-9_.-]','_',allocation_id() or 'test')
        workspace=Path(tempfile.mkdtemp(prefix=spec['run_name']+'-'+job_label+'-',dir=parent))
        metadata=workspace/'metadata'; metadata.mkdir(); (workspace/'tmp').mkdir()
        atomic_json(metadata/'spec.json',spec)
        atomic_json(metadata/'configuration_sources.json',dict(task=dict(path=str(spec_path),sha256=sha256(spec_path)),
            profile=dict(path=str(profile_path),sha256=sha256(profile_path)) if profile_path else None))
        tokens=dict(work=workspace,output=workspace/'outputs',tmp=workspace/'tmp',skill=workspace/'skill')
        mapping=[]
        for item in spec['inputs']:
            source=Path(item['source']); dest=workspace/item['target']
            staged[item['target']]=copy_tree(source,dest)
            mapping.extend([(source,dest),(source.resolve(),dest)])
            if source.is_dir():
                for name,p in entries(source): mapping.append((p.resolve(),dest/name))
        for source in code:
            staged['skill/'+str(source.relative_to(skill))]=copy_file(source,workspace/'skill'/source.relative_to(skill))
        mapping.append((skill,workspace/'skill'))
        for item in spec['configs']:
            source=Path(item['source']); mapping.extend([(source,workspace/item['target']),(source.resolve(),workspace/item['target'])])
        allowed=[workspace]+[q for p in spec.get('allow_shared_paths',[]) for q in (Path(p),Path(p).resolve())]
        for item in spec['configs']:
            source=Path(item['source']); before=sha256(source)
            rewrite(source,workspace/item['target'],item['format'],mapping,tokens,source.parent,allowed)
            if sha256(source)!=before: raise PipelineError('Configuration changed during staging')
            staged[item['target']]=dict(source=str(source),source_sha256=before,staged_sha256=sha256(workspace/item['target']))
        atomic_json(metadata/'stage_in.json',staged)
        env=dict(os.environ,ASTER_SKILL_ROOT=str(workspace/'skill'),ASTER_TASK_ROOT=str(workspace),
            ASTER_OUTPUT_ROOT=str(workspace/'outputs'),ASTER_SCRATCH_ROOT=str(workspace/'tmp'),TMPDIR=str(workspace/'tmp'))
        if spec.get('env_bin_dir'):
            env_bin=Path(spec['env_bin_dir']).resolve(strict=True)
            if not env_bin.is_dir(): raise PipelineError('env_bin_dir must be a directory')
            env['PATH']=str(env_bin)+':'+env.get('PATH','')
        if spec.get('conda_base_path'): env['CONDA_BASE_PATH']=spec['conda_base_path']
        command=[convert(arg,mapping,tokens) for arg in spec['command']]
        phase='RUNNING'; status('RUNNING')
        # Shared execute handles the whole child process group on interruption.
        original_env=os.environ.copy(); os.environ.update(env)
        try:
            for index,item in enumerate(spec.get('render',[])):
                render_command=[sys.executable,str(workspace/'skill/scripts/render_template.py'),
                    str(workspace/'skill'/item['template']),'--config',str(workspace/item['config']),
                    '--output',str(workspace/item['target'])]
                if 'runtime' in item: render_command+=['--runtime-file',str(workspace/item['runtime'])]
                execute(render_command,workspace,f'render_{index}',60)
            execute(command,workspace,'payload',spec.get('timeout_seconds',172800))
        finally:
            os.environ.clear(); os.environ.update(original_env)
        payload_code=0
        if not (workspace/'outputs').is_dir() or not entries(workspace/'outputs'):
            raise PipelineError('Payload succeeded without nonempty outputs/')
    except BaseException as exc:
        failure=f'{type(exc).__name__}: {exc}'
        payload_code=128+exc.number if isinstance(exc,JobSignal) else getattr(exc,'returncode',1)
    finally:
        # Advance SLURM USR1 stops the payload; give stage-out the remaining grace period.
        for s in handlers: signal.signal(s,signal.SIG_IGN)
        phase='STAGE_OUT'
        try:
            status('STAGE_OUT',payload_exit=payload_code,error=failure)
            incoming=storage/('.artifacts.partial-'+str(time.time_ns())); incoming.mkdir()
            receipt={}
            if workspace:
                atomic_json(workspace/'metadata/execution.json',dict(host=host,workspace=str(workspace),
                    filesystem=filesystem,exit_code=payload_code,error=failure,stage_in=bool(staged)))
                for name in ('outputs','config','metadata','jobs'):
                    if (workspace/name).exists(): receipt[name]=copy_tree(workspace/name,incoming/name)
                logs=['payload']+[f'render_{i}' for i in range(len(spec.get('render',[])))]
                for name in [stem+suffix for stem in logs for suffix in ('.log','.command.json')]:
                    if (workspace/name).is_file(): receipt[name]=copy_file(workspace/name,incoming/name)
            incoming.rename(storage/'artifacts')
            atomic_json(storage/'artifact_manifest.json',receipt)
            if failure is None:
                reverse=[(workspace/'outputs',storage/'artifacts/outputs'),(workspace/'config',storage/'artifacts/config')]
                reverse += [(workspace/item['target'],Path(item['source']).resolve()) for item in spec['inputs']]
                # Explicitly exported manifests must refer to each other's rebased copies.
                reverse += [(workspace/item['source'],storage/'exports'/item['target']) for item in spec.get('exports',[])]
                for item in spec.get('exports',[]):
                    copy_file(workspace/item['source'],storage/'exports'/item['target'])
                for item in spec.get('exports',[]):
                    source=workspace/item['source']
                    rewrite(source,storage/'exports'/item['target'],item['format'],reverse,{},
                            base=source.parent,allowed=[storage]+[Path(p['source']).resolve() for p in spec['inputs']],reject_root=workspace)
                atomic_json(storage/'complete.json',dict(status='COMPLETE',host=host,workspace=str(workspace),
                    payload_exit=0,artifact_manifest_sha256=sha256(storage/'artifact_manifest.json'),
                    exports={str(p.relative_to(storage/'exports')):sha256(p) for p in sorted((storage/'exports').rglob('*')) if p.is_file()}))
                final='COMPLETE'; status(final,payload_exit=0)
            else: final='FAILED'; status(final,payload_exit=payload_code,error=failure)
        except BaseException as exc:
            failure=(failure+'; ' if failure else '')+f'Stage-out: {type(exc).__name__}: {exc}'
            final='STAGE_OUT_FAILED'
            if (storage/'complete.json').exists():
                (storage/'complete.json').rename(storage/('unpublished-complete-'+str(time.time_ns())+'.json'))
            status(final,payload_exit=payload_code,error=failure)
        finally:
            for s,handler in handlers.items(): signal.signal(s,handler)
    print(json.dumps(dict(status=final,storage=str(storage),workspace=str(workspace),error=failure)),flush=True)
    return 0 if final=='COMPLETE' else (payload_code if isinstance(payload_code,int) and 0<payload_code<256 else 1)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--spec',type=Path,required=True)
    p.add_argument('--profile',type=Path,help='optional reusable site capabilities/defaults; task fields override')
    p.add_argument('--allow-local',action='store_true',help='explicit lightweight tests only')
    args=p.parse_args(); return run(args)


if __name__=='__main__':
    try: raise SystemExit(main())
    except (ValueError,OSError,subprocess.SubprocessError) as exc:
        print(f'ERROR: {exc}',file=sys.stderr); raise SystemExit(1)
