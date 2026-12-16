#!/usr/bin/env python3
"""Shared file provenance, atomic stages and subprocess execution for pipeline modules."""
from __future__ import annotations
import csv
from contextlib import ExitStack
import hashlib
import json
import os
from pathlib import Path
import signal
import subprocess
import tempfile
import time

class PipelineError(ValueError):
    pass

def sha256(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for chunk in iter(lambda:f.read(8*1024*1024),b''):
            h.update(chunk)
    return h.hexdigest()


def digest(obj):
    return hashlib.sha256(json.dumps(obj,sort_keys=True).encode()).hexdigest()


def file_info(path):
    p = Path(path).resolve(strict=True)
    if not p.is_file() or not p.stat().st_size:
        raise PipelineError(f'Nonempty input file required: {p}')
    st = p.stat()
    return dict(path=str(p),size=st.st_size,mtime_ns=st.st_mtime_ns,sha256=sha256(p))


def atomic_json(path, data):
    path = Path(path)
    tmp = path.with_name(path.name+'.tmp')
    tmp.write_text(json.dumps(data,indent=2,sort_keys=True)+'\n',encoding='utf-8')
    tmp.replace(path)


def write_tsv(path, fields, rows):
    with Path(path).open('w',encoding='utf-8',newline='') as f:
        w = csv.DictWriter(f,fields,delimiter='\t',lineterminator='\n')
        w.writeheader(); w.writerows(rows)


def read_tsv(path, fields):
    with Path(path).open(encoding='utf-8-sig',newline='') as f:
        r = csv.DictReader(f,delimiter='\t')
        names = r.fieldnames or []
        if len(names)!=len(set(names)) or not set(fields)<=set(names):
            raise PipelineError(f'TSV requires unique columns {fields}: {path}')
        rows = list(r)
    if not rows or any(None in r or any(v is None for v in r.values()) for r in rows):
        raise PipelineError(f'Empty/malformed TSV: {path}')
    return rows


def execute(command, work, stem, timeout, cancel_event=None, stdout_path=None):
    atomic_json(work/(stem+'.command.json'),command)
    with ExitStack() as stack:
        log = stack.enter_context((work/(stem+'.log')).open('wb'))
        data = stack.enter_context(Path(stdout_path).open('wb')) if stdout_path is not None else log
        proc = subprocess.Popen(command,cwd=work,stdin=subprocess.DEVNULL,stdout=data,
                                stderr=log if stdout_path is not None else subprocess.STDOUT,
                                start_new_session=os.name=='posix')
        try:
            if cancel_event is None:
                code = proc.wait(timeout=timeout)
            else:
                deadline=time.monotonic()+timeout
                while True:
                    if cancel_event.is_set(): raise PipelineError('Task cancelled; stopping tool process group')
                    remaining=deadline-time.monotonic()
                    if remaining<=0: raise subprocess.TimeoutExpired(command,timeout)
                    try:
                        code=proc.wait(timeout=min(0.2,remaining)); break
                    except subprocess.TimeoutExpired: pass
        except BaseException:
            if proc.poll() is None:
                if os.name=='posix': os.killpg(proc.pid,signal.SIGTERM)
                else: proc.terminate()
                try: proc.wait(timeout=10)
                except subprocess.TimeoutExpired:
                    if os.name=='posix': os.killpg(proc.pid,signal.SIGKILL)
                    else: proc.kill()
                    proc.wait()
            raise
        if code: raise subprocess.CalledProcessError(code,command)


def output_hashes(root):
    return {str(p.relative_to(root)):{'bytes':p.stat().st_size,'sha256':sha256(p)}
            for p in sorted(root.rglob('*')) if p.is_file() and p!=root/'complete.json'}


def stage(dest, signature, action, resume):
    if dest.exists():
        if not resume or not (dest/'complete.json').is_file():
            raise PipelineError(f'Existing stage needs matching --resume: {dest}')
        receipt = json.loads((dest/'complete.json').read_text())
        if receipt['signature']!=signature or output_hashes(dest)!=receipt['outputs']:
            raise PipelineError(f'Changed stage/checkpoint: {dest}')
        print(f'SKIP {dest}',flush=True)
        return receipt['result']
    dest.parent.mkdir(parents=True,exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix='.'+dest.name+'.partial-',dir=dest.parent))
    try:
        result = action(work)
        atomic_json(work/'complete.json',dict(signature=signature,result=result,outputs=output_hashes(work)))
        work.rename(dest)
        return result
    except BaseException as exc:
        atomic_json(work/'failure.json',dict(error=str(exc),signature=signature))
        raise


