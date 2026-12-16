#!/usr/bin/env python3
"""Export tool paths and an explicitly selected, manager-independent runtime."""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import sys

from runtime_binding import RuntimeBindingError, load_runtime
from task_requirements import requirements, scope_runtime

TOOLS=('python','python3','java','Rscript','Trinity','TransDecoder.LongOrfs','TransDecoder.Predict',
       'cd-hit','cd-hit-est','makeblastdb','blastp','captus','captus_assembly','hybpiper','wgdi','soi','mcl',
       'mafft','parallel','clipkit','trimal','AMAS.py','julia','fastp','falco','fastqc','multiqc','bwa',
       'samtools','bcftools','seqkit','bbduk.sh','bbmerge.sh','waster','astral','astral4',
       'astral-pro','astral-pro3','astral4_int128','wastral','wastral_precise',
       'caster-site','caster-pair','paup','roadies','modeltest-ng','partitionfinder2','mb','dstar',
       'orthofinder','busco','diamond','famsa','FastTree','fasttree','iqtree','iqtree3','raxml-ng',
       'BuildDatabase','RepeatModeler','RepeatMasker','cactus','cactus-hal2maf','hal2maf','halStats','halValidate','taffy','maffilter')
LOCKS={'python','biopython','numpy','pandas','scipy','muscle','orthofinder','busco','captus',
       'hybpiper','trinity','transdecoder','aster','diamond','famsa','wgdi','soi','mcl','lazy-property','bcftools','julia','trimal','amas'}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--prefix',type=Path,help='confirmed environment prefix; optional for direct tools')
    parser.add_argument('--runner',choices=('direct','conda','mamba','micromamba'))
    parser.add_argument('--manager-exe',type=Path,help='absolute selected manager executable')
    parser.add_argument('--micromamba',type=Path,help='legacy schema-1 export; preserves old invocation')
    parser.add_argument('--python',type=Path,help='explicit Python executable, including outside a prefix')
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--tool',action='append',default=[],help='NAME inside prefix/bin, or explicit NAME=/absolute/executable')
    parser.add_argument('--path',action='append',default=[],help='additional absolute subprocess search directory')
    parser.add_argument('--env',action='append',default=[],help='confirmed runtime environment variable NAME=value')
    parser.add_argument('--shell',type=Path,help='absolute Bash executable when /bin/bash is not appropriate')
    parser.add_argument('--task',action='append',help='confirmed task ID, repeat within one execution context')
    args=parser.parse_args()
    try:
        plan = requirements(args.task) if args.task else None
        legacy=args.micromamba is not None
        if legacy and (args.runner or args.manager_exe or args.path or args.env or args.shell):
            raise ValueError('legacy --micromamba cannot be combined with schema-2 runner options')
        kind='micromamba' if legacy else args.runner
        if kind is None: raise ValueError('explicitly choose --runner; no manager is inferred')
        prefix=args.prefix.absolute() if args.prefix else None
        if args.prefix and (not args.prefix.is_absolute() or not prefix.is_dir()):
            raise ValueError('prefix must be an existing absolute directory on the execution host')
        executable=args.micromamba if legacy else args.manager_exe
        if kind=='direct':
            if executable: raise ValueError('direct runner does not use a manager executable')
            runner={'kind':'direct'}
        else:
            if not prefix or not (prefix/'conda-meta').is_dir():
                raise ValueError('selected managed prefix lacks Conda-compatible metadata')
            if not executable or not executable.is_absolute() or not executable.is_file() or not os.access(executable,os.X_OK):
                raise ValueError('provide an executable absolute --manager-exe')
            runner={'kind':kind,'executable':str(executable)}
        if args.output.exists(): raise ValueError(f'refusing existing output: {args.output}')
        packages={}
        for path in sorted((prefix/'conda-meta').glob('*.json')) if prefix else []:
            record=json.loads(path.read_text(encoding='utf-8'))
            packages[record['name']]=record
        names = plan['tools'] if plan else TOOLS
        locks = set(plan['locks']) if plan else LOCKS
        tools={n:str(prefix/'bin'/n) for n in names if prefix and (prefix/'bin'/n).is_file() and os.access(prefix/'bin'/n,os.X_OK)}
        for declaration in args.tool:
            name,separator,value=declaration.partition('=')
            if plan and name not in names:
                raise ValueError(f'Explicit tool outside selected tasks: {name}')
            if not separator and not prefix: raise ValueError('without a prefix use --tool NAME=/absolute/path')
            path=Path(value) if separator else prefix/'bin'/name
            if '/' in name or not path.is_absolute() or not path.is_file() or not os.access(path,os.X_OK):
                raise ValueError(f'additional tool is not an absolute executable: {declaration}')
            tools[name]=str(path)
        if args.python:
            if not args.python.is_absolute() or not args.python.is_file() or not os.access(args.python,os.X_OK):
                raise ValueError('--python must be an absolute executable')
            tools['python']=str(args.python)
        if 'python' not in tools: raise ValueError('bind Python with --python or --tool python=/absolute/path')
        profile=prefix.name if prefix else 'absolute-tools'
        runtime=dict(schema_version=2,profile=profile,runner=runner,tools=tools,
            versions={n:{'version':packages[n]['version'],'build':packages[n]['build']} for n in sorted(locks&packages.keys())})
        if plan:
            runtime = scope_runtime(runtime, args.task)
        if prefix: runtime['prefix']=str(prefix)
        if legacy:
            runtime.update(schema_version=1,micromamba=str(executable)); del runtime['runner']
        else:
            runtime['path_entries']=list(dict.fromkeys([(str(prefix/'bin') if prefix else str(Path(tools['python']).parent)),*args.path,'/usr/bin','/bin']))
            env={}
            for item in args.env:
                key,separator,value=item.partition('=')
                if not separator or key in env: raise ValueError('--env requires unique NAME=value declarations')
                env[key]=value
            if env: runtime['env']=env
            if args.shell: runtime['shell']=str(args.shell)
        args.output.parent.mkdir(parents=True,exist_ok=True)
        # Validate the exact serialized form, retaining no partial runtime on failure.
        temporary=args.output.with_name(args.output.name+'.pending')
        with temporary.open('x',encoding='utf-8') as out: json.dump(runtime,out,indent=2); out.write('\n')
        try:
            load_runtime(temporary)
            with args.output.open('x',encoding='utf-8') as out: out.write(temporary.read_text(encoding='utf-8'))
        finally: temporary.unlink()
    except (OSError,ValueError,KeyError,RuntimeBindingError) as exc:
        print(f'ERROR: {exc}',file=sys.stderr); return 1
    print(f'Exported {profile} ({kind}): {len(runtime["tools"])} tools -> {args.output}')
    return 0


if __name__=='__main__': raise SystemExit(main())
