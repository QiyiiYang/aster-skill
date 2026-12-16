"""Bind jobs to explicit execution-host tools and a chosen environment runner."""
from __future__ import annotations

import json
import hashlib
from pathlib import Path, PurePosixPath
import re
import shlex
from task_requirements import requirements, scope_runtime


class RuntimeBindingError(ValueError):
    pass


RESERVED = {'bash','sh','exec','source','conda','micromamba','env','echo','printf',
            'test','command','hash','unset','export','if','then','else','fi','for','do','done'}
ALIASES = {'PYTHON_BIN':'python', 'BUSCO_BIN':'busco', 'WASTER_BIN':'waster',
           'BBMERGE_BIN':'bbmerge.sh', 'JAVA_BIN':'java', 'ORTHOFINDER_BIN':'orthofinder'}


def absolute(value: object, label: str) -> str:
    if not isinstance(value,str) or not PurePosixPath(value).is_absolute() or '\\' in value:
        raise RuntimeBindingError(f'{label} must be an absolute POSIX execution-host path')
    if any(c in value for c in ('\x00','\n','\r')) or '..' in PurePosixPath(value).parts:
        raise RuntimeBindingError(f'invalid {label}')
    return value.rstrip('/') or '/'


def load_runtime(path: Path, tasks=None) -> dict:
    try:
        raw=json.loads(path.read_text(encoding='utf-8'))
    except (OSError,ValueError) as exc:
        raise RuntimeBindingError(f'cannot read runtime file {path}: {exc}') from exc
    if not isinstance(raw,dict):
        raise RuntimeBindingError('runtime file must be an object')
    schema=raw.get('schema_version')
    fields={'schema_version','prefix','tools','versions','profile','tasks'}
    fields|={'micromamba'} if schema==1 else {'runner','path_entries','env','shell'}
    if schema not in (1,2) or set(raw)-fields:
        raise RuntimeBindingError('runtime file has unknown fields or is not an object')
    prefix=absolute(raw['prefix'],'prefix') if raw.get('prefix') is not None else None
    if schema==1:
        if prefix is None: raise RuntimeBindingError('legacy runtime requires prefix')
        runner={'kind':'micromamba','executable':absolute(raw.get('micromamba'),'micromamba')}
    else:
        runner=raw.get('runner')
        if not isinstance(runner,dict) or runner.get('kind') not in {'direct','conda','mamba','micromamba'}:
            raise RuntimeBindingError('choose runner.kind: direct, conda, mamba or micromamba')
        expected={'kind'} if runner['kind']=='direct' else {'kind','executable'}
        if set(runner)!=expected: raise RuntimeBindingError('runner has missing/unknown fields')
        if runner['kind']!='direct':
            if prefix is None: raise RuntimeBindingError('managed runner requires an absolute prefix')
            runner={**runner,'executable':absolute(runner['executable'],'runner.executable')}
    tools=raw.get('tools')
    if not isinstance(tools,dict) or not tools:
        raise RuntimeBindingError('runtime tools must be a nonempty name/path object')
    for name,value in tools.items():
        if not re.fullmatch(r'[A-Za-z_][A-Za-z0-9_.+-]*',name) or name in RESERVED:
            raise RuntimeBindingError(f'invalid/reserved tool alias: {name}')
        tool=absolute(value,f'tools.{name}')
        # Keep schema-1's old contract; schema 2 explicitly permits standalone tools.
        if schema==1 and not PurePosixPath(tool).is_relative_to(PurePosixPath(prefix)/'bin'):
            raise RuntimeBindingError(f'tools.{name} must be inside the selected prefix/bin')
    if 'python' not in tools:
        raise RuntimeBindingError('runtime must bind python explicitly')
    versions=raw.get('versions',{})
    if not isinstance(versions,dict): raise RuntimeBindingError('versions must be a package/build object')
    if versions and prefix is None: raise RuntimeBindingError('Conda package/build locks require a prefix')
    for name,record in versions.items():
        if not re.fullmatch(r'[A-Za-z0-9_.+-]+',name) or not isinstance(record,dict) or set(record)!={'version','build'}:
            raise RuntimeBindingError('each version lock requires package, version and build')
        if any(not isinstance(v,str) or not re.fullmatch(r'[A-Za-z0-9_.+-]+',v) for v in record.values()):
            raise RuntimeBindingError('invalid version/build lock')
    paths=raw.get('path_entries',[(prefix+'/bin') if prefix else str(PurePosixPath(tools['python']).parent),'/usr/bin','/bin'])
    if not isinstance(paths,list) or not paths: raise RuntimeBindingError('path_entries must be a nonempty list')
    paths=[absolute(value,'path_entries') for value in paths]
    env=raw.get('env',{})
    if not isinstance(env,dict): raise RuntimeBindingError('env must be a name/value object')
    for key,value in env.items():
        if not re.fullmatch(r'[A-Za-z_][A-Za-z0-9_]*',key) or key in {'PATH','SHELL','ASTER_BOUND_RUNTIME_ENTRY'}:
            raise RuntimeBindingError('invalid/reserved environment variable; use path_entries or shell')
        if not isinstance(value,str) or any(c in value for c in ('\x00','\n','\r')):
            raise RuntimeBindingError('env values must be single-line strings')
    shell=absolute(raw.get('shell','/bin/bash'),'shell')
    runtime = {**raw,'prefix':prefix,'runner':runner,'tools':dict(tools),'path_entries':paths,'env':env,'shell':shell}
    try:
        if 'tasks' in raw:
            requirements(raw['tasks'])
        if tasks is not None or 'tasks' in raw:
            return scope_runtime(runtime, tasks if tasks is not None else raw['tasks'])
        return runtime
    except ValueError as exc:
        raise RuntimeBindingError(str(exc)) from exc


def bind_config(required: set[str], config: dict, runtime: dict) -> dict:
    """Fill environment fields, rejecting conflicts with explicitly supplied paths."""
    result=dict(config); prefix=runtime['prefix']; tools=runtime['tools']
    bindings={'CONDA_ENV':prefix or '',
              'ENV_BIN_DIR':prefix+'/bin' if prefix else str(PurePosixPath(tools['python']).parent)}
    bindings.update({key:tools[tool] for key,tool in ALIASES.items() if tool in tools})
    for key,value in bindings.items():
        if key not in required: continue
        allowed={None,'','@runtime',value}
        if key=='CONDA_ENV' and prefix: allowed.add(PurePosixPath(prefix).name)
        if key in ALIASES: allowed.add(ALIASES[key])
        previous=result.get(key)
        if not isinstance(previous,(str,type(None))) or previous not in allowed:
            raise RuntimeBindingError(f'{key} conflicts with selected runtime: {previous!r}; expected {value!r}')
        result[key]=value
    return result


def bind_shell(text: str, runtime: dict) -> str:
    """Use the selected runner; legacy commands use absolute-path wrappers.

    Exported Bash functions also bind commands inside GNU parallel jobs, without
    rewriting quoted command strings. Literal command-v queries keep absolute
    results, rather than returning function names. Python subprocesses receive
    only the selected prefix plus system PATH, never another analysis prefix.
    """
    prefix=runtime['prefix']; runner=runtime['runner']; tools=runtime['tools']; shell=runtime['shell']
    text=re.sub(r'(?m)^source "\$ASTER_SKILL_ROOT/pipeline-templates/env/conda_init\.sh"\s*\n','',text)
    text=re.sub(r'(?m)^conda activate "\$CONDA_ENV"(?: 2>/dev/null)?\s*\n','',text)
    if re.search(r'(?m)^\s*(?:conda activate|source .*conda\.sh)',text):
        raise RuntimeBindingError('unsupported activation block remains in bound job')
    # The selected runner owns PATH; legacy templates must not prepend an inherited
    # CONDA_PREFIX or require that variable in a direct/venv invocation.
    text=re.sub(r'(?m)^export PATH="\$\{CONDA_PREFIX\}/bin:\$PATH"\s*\n','',text)
    for name,value in sorted(tools.items(),key=lambda item:-len(item[0])):
        text=re.sub(r'\bcommand -v '+re.escape(name)+r'(?=[\s;)\n]|$)',
                    lambda _: 'command -v '+shlex.quote(value),text)
    path_value=shlex.quote(':'.join(runtime['path_entries']))
    header=['# ASTER_BOUND_RUNTIME: execution-host paths; explicitly selected runner.']
    if runner['kind']=='direct':
        header+=['unset ASTER_BOUND_RUNTIME_ENTRY PYTHONPATH PYTHONHOME CONDA_PREFIX CONDA_DEFAULT_ENV CONDA_SHLVL VIRTUAL_ENV',
                 f'export PATH={path_value}']
    else:
        key=hashlib.sha256(json.dumps([runner,prefix,shell],sort_keys=True).encode()).hexdigest()
        executable=shlex.quote(runner['executable']); qprefix=shlex.quote(prefix)
        options=' --no-capture-output' if runner['kind']=='conda' else ''
        header += [
            f'if [[ "${{ASTER_BOUND_RUNTIME_ENTRY:-}}" != {shlex.quote(key)} ]]; then',
            f'    [[ -x {executable} && -d {qprefix} ]] || {{ echo "ERROR: bound runner/environment is unavailable" >&2; exit 1; }}',
            f'    export ASTER_BOUND_RUNTIME_ENTRY={shlex.quote(key)}',
            '    unset PYTHONPATH PYTHONHOME CONDA_PREFIX CONDA_DEFAULT_ENV VIRTUAL_ENV',
            f'    export PATH={path_value}',
            f'    exec {executable} run{options} --prefix {qprefix} {shlex.quote(shell)} "${{BASH_SOURCE[0]}}" "$@"',
            'fi',
            'unset ASTER_BOUND_RUNTIME_ENTRY',
        ]
    header.append(f'export SHELL={shlex.quote(shell)}')
    for key,value in sorted(runtime['env'].items()): header.append(f'export {key}={shlex.quote(value)}')
    for name,value in sorted(tools.items()):
        header.append(f'[[ -x {shlex.quote(value)} ]] || {{ echo "ERROR: bound tool is unavailable: {name}" >&2; exit 1; }}')
    for name,record in sorted(runtime.get('versions',{}).items()):
        meta=f'{prefix}/conda-meta/{name}-{record["version"]}-{record["build"]}.json'
        header.append(f'[[ -f {shlex.quote(meta)} ]] || {{ echo "ERROR: runtime version/build lock mismatch: {name}" >&2; exit 1; }}')
    for name,value in sorted(tools.items()):
        header.extend([f'{name}() {{ {shlex.quote(value)} "$@"; }}',f'export -f {name}'])
    header.append('# End absolute runtime binding.\n')
    lines=text.splitlines(keepends=True); index=0
    while index<len(lines) and (not lines[index].strip() or lines[index].lstrip().startswith('#')):
        index+=1
    lines.insert(index,'\n'.join(header)+'\n')
    return ''.join(lines)
