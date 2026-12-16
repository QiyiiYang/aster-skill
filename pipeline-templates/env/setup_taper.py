#!/usr/bin/env python3
"""Provision a new isolated Julia project/depot for an explicitly verified TAPER source."""
import argparse,hashlib,json,os,re,shutil,subprocess,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from execution_context import allocation_id


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--julia',type=Path,required=True)
    p.add_argument('--julia-version',required=True)
    p.add_argument('--taper-source',type=Path,required=True)
    p.add_argument('--taper-sha256',required=True)
    p.add_argument('--argparse-version',required=True)
    p.add_argument('--output-dir',type=Path,required=True)
    p.add_argument('--allow-local',action='store_true')
    a=p.parse_args()
    try:
        if not allocation_id() and not a.allow_local:raise ValueError('Use compute allocation, or explicitly allow local installation')
        if not all(x.is_absolute() for x in (a.julia,a.taper_source,a.output_dir)):raise ValueError('Absolute paths required')
        if not os.access(a.julia,os.X_OK):raise ValueError('Julia must be executable')
        if a.output_dir.exists():raise ValueError('Refusing existing runtime directory')
        if sha(a.taper_source)!=a.taper_sha256:raise ValueError('TAPER source hash mismatch')
        for version in (a.julia_version,a.argparse_version):
            if not re.fullmatch(r'\d+\.\d+\.\d+',version):raise ValueError('Explicit numeric versions required')
        probe=subprocess.run([str(a.julia),'--startup-file=no','--version'],capture_output=True,text=True,check=True)
        if not re.search(r'(?<![\d.])'+re.escape(a.julia_version)+r'(?![\d.])',probe.stdout):raise ValueError('Julia version mismatch')
        root=a.output_dir;root.mkdir(parents=True)
        project=root/'project';project.mkdir();depot=root/'depot';depot.mkdir()
        script=root/'correction_multi.jl';shutil.copyfile(a.taper_source,script)
        # Apply AFTER any manager activation. No trailing ':' that would add shared depots.
        env=dict(os.environ,JULIA_DEPOT_PATH=str(depot),JULIA_PROJECT=str(project),
                 JULIA_LOAD_PATH='@:@stdlib',JULIA_NUM_PRECOMPILE_TASKS='1',JULIA_NUM_THREADS='1')
        code=('using Pkg; Pkg.add(PackageSpec(name="ArgParse",version=VersionNumber(ARGS[1]))); '
              'Pkg.pin("ArgParse"); Pkg.precompile(); using ArgParse; '
              'println("ARGPARSE_VERSION=",Base.pkgversion(ArgParse)); println("ARGPARSE_SOURCE=",pathof(ArgParse))')
        cmd=[str(a.julia),'--startup-file=no','--history-file=no','--project='+str(project),'-e',code,a.argparse_version]
        with (root/'setup.stdout').open('w') as out,(root/'setup.stderr').open('w') as err:
            subprocess.run(cmd,env=env,stdout=out,stderr=err,check=True,timeout=1200)
        output=(root/'setup.stdout').read_text()
        if 'ARGPARSE_VERSION='+a.argparse_version not in output or str(depot) not in output:raise ValueError('Isolated ArgParse verification failed')
        receipt=dict(julia=str(a.julia),julia_version=a.julia_version,taper_script=str(script),
            taper_sha256=sha(script),argparse_version=a.argparse_version,
            env={k:env[k] for k in ('JULIA_DEPOT_PATH','JULIA_PROJECT','JULIA_LOAD_PATH')},
            project_hashes={f.name:sha(f) for f in project.glob('*.toml')})
        (root/'runtime.json').write_text(json.dumps(receipt,indent=2)+'\n')
        print(json.dumps(receipt));return 0
    except (OSError,ValueError,subprocess.SubprocessError) as exc:
        print('ERROR: '+str(exc),file=sys.stderr);return 1


if __name__=='__main__':raise SystemExit(main())
