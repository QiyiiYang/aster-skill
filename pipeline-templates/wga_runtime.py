"""Shared WGA stage contracts; use the existing manager-independent runtime binder."""
from __future__ import annotations

import json
import os
from pathlib import Path
import re
import shlex
import shutil
import signal
import threading

from execution_context import allocation_cpus, allocation_id, allocation_memory_mb, allocation_nodes
from workflow_io import PipelineError, atomic_json, execute, file_info


def resolve(value, base):
    if not isinstance(value,str) or not value or any(c in value for c in '\x00\r\n'):
        raise PipelineError('Nonempty single-line path required')
    path=Path(value)
    return (path if path.is_absolute() else base/path).resolve(strict=True)


def integer(value, name):
    if type(value) is not int or value <= 0: raise PipelineError(f'{name} must be an explicit positive integer')
    return value


def config_file(path, required, optional=()):
    config=json.loads(Path(path).read_text(encoding='utf-8'))
    if not isinstance(config,dict) or set(config)-set(required)-set(optional) or set(required)-set(config):
        raise PipelineError(f'Config requires {sorted(required)}; optional {sorted(optional)}; unknown keys rejected')
    if config.get('schema_version')!=1: raise PipelineError('WGA schema_version must be 1')
    return config


def resources(config, output, allow_local):
    if not isinstance(config,dict) or set(config)!={'cpus','memory_mb','disk_mb','timeout_seconds'}:
        raise PipelineError('resources requires cpus, memory_mb, disk_mb, timeout_seconds')
    for k,v in config.items(): integer(v,k)
    if not allow_local and not allocation_id(): raise PipelineError('Use a scheduler allocation; --allow-local is for small explicit tests')
    if allocation_nodes()!=1: raise PipelineError('WGA stage requires a single-node allocation')
    if allocation_cpus() is not None and config['cpus']>allocation_cpus(): raise PipelineError('CPU budget exceeds allocation')
    if allocation_memory_mb() and config['memory_mb']>allocation_memory_mb(): raise PipelineError('Memory budget exceeds allocation')
    parent=Path(output).resolve().parent
    while not parent.exists(): parent=parent.parent
    if shutil.disk_usage(parent).free < config['disk_mb']*1024**2: raise PipelineError('Insufficient declared workspace disk budget')
    task=os.environ.get('ASTER_TASK_ROOT')
    if task and not Path(output).resolve().is_relative_to(Path(task).resolve()):
        raise PipelineError('Staged WGA output must remain inside ASTER_TASK_ROOT')


def code_inputs(extra=()):
    root=Path(__file__).resolve().parent
    return [file_info(root/n) for n in ('wga_io.py','wga_runtime.py','workflow_io.py','execution_context.py')] + [file_info(p) for p in extra]


class Runtime:
    def __init__(self, path, versions, probes, timeout):
        import sys
        sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
        from runtime_binding import load_runtime
        self.path=Path(path); self.value=load_runtime(self.path)
        self.versions=versions; self.probes=probes; self.timeout=timeout
        if not isinstance(versions,dict) or not isinstance(probes,dict) or set(versions)!=set(probes):
            raise PipelineError('tool_versions and version_probes must have identical tool names')
        for name,value in versions.items():
            if name not in self.value['tools'] or not isinstance(value,str) or not value:
                raise PipelineError(f'Missing absolute runtime tool/version: {name}')
            probe=probes[name]
            if not isinstance(probe,dict) or set(probe)-{'args','exit_codes','tool'} or {'args','exit_codes'}-set(probe) or not isinstance(probe['args'],list) or not all(isinstance(v,str) for v in probe['args']) or not isinstance(probe['exit_codes'],list) or not probe['exit_codes'] or any(type(v) is not int for v in probe['exit_codes']):
                raise PipelineError('Each version probe requires args:string[] and accepted exit_codes:int[]')
            if not isinstance(probe.get('tool',name),str) or probe.get('tool',name) not in self.value['tools']:
                raise PipelineError('Version probe tool must be an explicitly bound runtime alias')
        self.cancel=threading.Event(); self.handlers={}

    def tool(self,name):
        if name not in self.versions: raise PipelineError(f'Explicit version/probe missing for {name}')
        return self.value['tools'][name]

    def track(self):
        root=Path(__file__).resolve().parents[1]
        names=set(self.versions)|{p.get('tool',n) for n,p in self.probes.items()}
        return [file_info(self.path),file_info(root/'scripts/runtime_binding.py')] + [file_info(self.value['tools'][n]) for n in sorted(names)]

    def launch(self, command, work, stem, stdout=None, accepted=(0,), timeout=None):
        from runtime_binding import bind_shell
        import subprocess
        shell=Path(work)/(stem+'.sh')
        shell.write_text(bind_shell('#!/bin/bash\nset -euo pipefail\nexec '+shlex.join([str(x) for x in command])+'\n',self.value))
        try:
            execute([self.value['shell'],str(shell)],Path(work),stem,timeout or self.timeout,self.cancel,stdout)
            code=0
        except subprocess.CalledProcessError as exc:
            code=exc.returncode
            if code not in accepted: raise
        if code not in accepted: raise PipelineError(f'Unexpected return code {code}: {stem}')
        return code

    def preflight(self,work,needed):
        if set(needed)-set(self.versions): raise PipelineError(f'Missing pinned tools: {sorted(set(needed)-set(self.versions))}')
        proof={}
        for name in sorted(self.versions):
            probe=self.probes[name];stem='version-'+name
            probe_path=self.value['tools'][probe.get('tool',name)]
            code=self.launch([probe_path,*probe['args']],work,stem,accepted=probe['exit_codes'],timeout=30)
            text=(Path(work)/(stem+'.log')).read_text(errors='replace')
            if not re.search(r'(?<![A-Za-z0-9.])v?'+re.escape(self.versions[name])+r'(?![A-Za-z0-9.])',text):
                raise PipelineError(f'Tool version mismatch: {name}, expected {self.versions[name]}')
            proof[name]=dict(path=self.tool(name),version=self.versions[name],probe_tool=probe_path,returncode=code)
        atomic_json(Path(work)/'tool_versions.json',proof)

    def __enter__(self):
        self.handlers={s:signal.signal(s,lambda *_:self.cancel.set()) for s in (signal.SIGTERM,signal.SIGINT)}
        return self

    def __exit__(self,*_):
        for s,h in self.handlers.items(): signal.signal(s,h)
