"""Checked argv pipelines; every child process group is stopped on failure/cancellation."""
import os
import signal
import subprocess
import time
from workflow_io import PipelineError, atomic_json


def pipeline(commands,work,stem,timeout,cancel,output=None):
    atomic_json(work/(stem+'.command.json'),commands)
    processes=[]; handles=[]; previous=None
    try:
        for i,command in enumerate(commands):
            error=(work/f'{stem}.{i}.log').open('wb'); handles.append(error)
            last=i==len(commands)-1
            if last:
                target=(output or work/(stem+'.stdout.log')).open('wb'); handles.append(target)
            else: target=subprocess.PIPE
            proc=subprocess.Popen(command,cwd=work,stdin=previous or subprocess.DEVNULL,
                stdout=target,stderr=error,start_new_session=True)
            if previous is not None: previous.close()
            previous=None if last else proc.stdout; processes.append(proc)
        deadline=time.monotonic()+timeout
        while True:
            if cancel.is_set(): raise PipelineError('Mapping task cancelled')
            if time.monotonic()>deadline: raise subprocess.TimeoutExpired(commands,timeout)
            codes=[p.poll() for p in processes]
            for i,code in enumerate(codes):
                if code is not None and code!=0: raise subprocess.CalledProcessError(code,commands[i])
            if all(code is not None for code in codes): break
            time.sleep(0.05)
    except BaseException:
        for proc in processes:
            try: os.killpg(proc.pid,signal.SIGTERM)
            except ProcessLookupError: pass
        for proc in processes:
            try: proc.wait(timeout=3)
            except subprocess.TimeoutExpired:
                try: os.killpg(proc.pid,signal.SIGKILL)
                except ProcessLookupError: pass
                proc.wait()
        raise
    finally:
        if previous is not None: previous.close()
        for handle in handles: handle.close()
