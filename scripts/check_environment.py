#!/usr/bin/env python3
"""Inventory local tools or check approved version probes under a bound runtime."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import shlex
import shutil
import signal
import subprocess
import sys
import tempfile

from runtime_binding import bind_shell, load_runtime
from task_requirements import catalog, requirements


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def inventory(names):
    if any(not re.fullmatch(r'[A-Za-z0-9_.+-]+', name) for name in names):
        raise ValueError('Supply command names, without directories or arguments')
    defaults = ['bash', 'python3', 'conda', 'mamba', 'micromamba', 'sbatch', 'qsub', 'bsub']
    return {'status': 'inventory_only', 'interpreter': sys.executable,
            'python_version': platform.python_version(),
            'candidates': {name: shutil.which(name) for name in dict.fromkeys(defaults + names)}}


def run_probe(runtime, name, flag, expected, timeout, *, driver=None):
    path = runtime['tools'].get(name)
    result = dict(tool=name, path=path, flag=flag, expected=expected)
    if not path:
        return dict(result, status='unbound')
    if not Path(path).is_file() or not os.access(path, os.X_OK):
        return dict(result, status='unavailable')
    # Use the same activation, PATH, package guards and quoting as rendered jobs.
    with tempfile.TemporaryDirectory(prefix='aster-probe-') as work:
        script = Path(work) / 'probe.sh'
        argv = [path, flag]
        if driver:
            code = ('import importlib,sys\n'
                    'if sys.version_info[:2] < tuple(map(int,sys.argv[1].split("."))): sys.exit(3)\n'
                    'for module in sys.argv[2:]: importlib.import_module(module)\n'
                    'print("driver_imports_ok")')
            argv = [path, '-B', '-c', code, driver['python_min'], *driver['imports']]
        command = 'exec ' + shlex.join(argv) + '\n'
        script.write_text(bind_shell(command, runtime), encoding='utf-8')
        env = dict(os.environ)
        env.pop('ASTER_BOUND_RUNTIME_ENTRY', None)
        try:
            proc = subprocess.Popen([runtime['shell'], str(script)], cwd=work, env=env,
                                    stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                                    stderr=subprocess.STDOUT, start_new_session=True)
        except OSError as exc:
            return dict(result, status='launch_failed', error=str(exc))
        try:
            output, _ = proc.communicate(timeout=timeout)
        except subprocess.TimeoutExpired:
            os.killpg(proc.pid, signal.SIGKILL)
            proc.communicate()
            return dict(result, status='timeout')
    text = output.decode('utf8', errors='replace')
    # Match the selected banner without accepting a longer numeric version.
    match = re.search(r'(?<![0-9.])' + re.escape(expected) + r'(?![0-9]|\.[0-9])', text)
    state = 'exit_error' if proc.returncode else ('matched' if match else 'banner_mismatch')
    return dict(result, status=state, exit_code=proc.returncode,
                output_sha256=hashlib.sha256(output).hexdigest())


def verify(args):
    if os.name != 'posix':
        raise ValueError('Check a bound runtime on its POSIX execution host')
    before = digest(args.runtime)
    runtime = load_runtime(args.runtime, args.task)
    if digest(args.runtime) != before:
        raise ValueError('Runtime changed while loading')
    probes = []
    seen = set()
    plan = requirements(runtime['tasks']) if 'tasks' in runtime else None
    if not args.probe and not plan:
        raise ValueError('Provide --probe or select a task')
    for spec in args.probe:
        parts = spec.split(':', 2)
        if len(parts) != 3:
            raise ValueError('Expected TOOL:FLAG:EXPECTED_BANNER')
        name, flag, expected = parts
        if (name in seen or not re.fullmatch(r'[A-Za-z_][A-Za-z0-9_.+-]*', name)
                or flag not in {'--version', '-version', '-V', '--help', '-h'}
                or not expected.strip() or '\n' in expected):
            raise ValueError('Invalid or duplicate probe. Use one supported flag per tool.')
        seen.add(name)
        probes.append(parts)
    if plan and seen - runtime['tools'].keys():
        raise ValueError('Probe outside the selected task scope')
    rows = [run_probe(runtime, *probe, args.timeout) for probe in probes]
    extra = {}
    if plan:
        rows.append(run_probe(runtime, 'python', 'driver_imports', 'driver_imports_ok',
                              args.timeout, driver=plan))
        extra = dict(requirements=plan, unprobed_tools=sorted(set(plan['tools']) - seen))
    if digest(args.runtime) != before:
        raise ValueError('Runtime changed during checks')
    ok = all(row['status'] == 'matched' for row in rows)
    status = 'probes_passed' if ok else 'blocked'
    if ok and plan and (extra['unprobed_tools'] or plan['manual_checks']):
        status = 'partial'
    return dict(status=status, runtime_sha256=before, **extra,
                runtime=str(args.runtime.absolute()), runner=runtime['runner']['kind'],
                checks=rows, functional_validation='pending')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='command', required=True)
    sub.add_parser('tasks', help='List supported task IDs without probing the host')
    scan = sub.add_parser('inventory', help='Look up PATH candidates without running them')
    scan.add_argument('--find', action='append', default=[])
    check = sub.add_parser('verify', help='Run selected probes against a reviewed runtime')
    check.add_argument('--runtime', required=True, type=Path)
    check.add_argument('--probe', action='append', default=[], metavar='TOOL:FLAG:EXPECTED_BANNER')
    check.add_argument('--timeout', type=int, default=30)
    for cmd in (scan, check):
        cmd.add_argument('--task', action='append', help='confirmed task ID, repeat for additional components')
        cmd.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    try:
        if args.command == 'tasks':
            print('\n'.join(sorted(catalog()['tasks'])))
            return 0
        if args.output.exists() or args.output.is_symlink():
            raise ValueError('Use a fresh report path')
        if args.command == 'verify' and args.timeout < 1:
            raise ValueError('Timeout must be positive')
        if args.command == 'inventory':
            plan = requirements(args.task) if args.task else None
            report = inventory(args.find + (plan['tools'] if plan else []))
            if plan:
                report['requirements'] = plan
                report['missing_on_path'] = [n for n in plan['tools'] if not report['candidates'][n]]
        else:
            report = verify(args)
        report.update(system=platform.system(), architecture=platform.machine(),
                      host=platform.node(), recorded_utc=datetime.now(timezone.utc).isoformat())
        args.output.parent.mkdir(parents=True, exist_ok=True)
        with args.output.open('x', encoding='utf-8') as out:
            json.dump(report, out, indent=2)
            out.write('\n')
        print(report['status'], args.output)
        return {'blocked':2, 'partial':3}.get(report['status'], 0)
    except (OSError, ValueError) as exc:
        print(f'ERROR: {exc}', file=sys.stderr)
        return 1


if __name__ == '__main__':
    raise SystemExit(main())
