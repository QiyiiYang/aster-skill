#!/usr/bin/env python3
"""Validate the L1 handoff and prepare explicitly mapped target references."""
import argparse
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from workflow_io import file_info, digest, sha256, stage
from target_io import samples, references, write_prepared


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--samples',type=Path,required=True); p.add_argument('--reference',type=Path,required=True)
    p.add_argument('--reference-kind',choices=('dna','protein'),default='dna')
    p.add_argument('--locus-rule',choices=('id','last-hyphen'),default='id'); p.add_argument('--probe-map',type=Path)
    p.add_argument('--output-dir',type=Path,required=True); p.add_argument('--resume',action='store_true')
    a=p.parse_args(); listing=a.samples.resolve(strict=True); ref=a.reference.resolve(strict=True)
    rows=samples(listing); records=references(ref,a.reference_kind,a.locus_rule,a.probe_map)
    out=a.output_dir.resolve()
    if any(out in Path(r[k]).parents for r in rows for k in ('r1','r2','qc_report')):
        raise ValueError('Inputs must stay outside the preparation output')
    sig=dict(manifest=file_info(listing),reference=file_info(ref),samples=rows,kind=a.reference_kind,rule=a.locus_rule,
        map=file_info(a.probe_map) if a.probe_map else None,
        code={name:sha256(Path(__file__).with_name(name)) for name in ('prepare_inputs.py','target_io.py')},
        read_handoff=sha256(Path(__file__).resolve().parents[1]/'read_handoff.py'),
        shared_io=sha256(Path(__file__).resolve().parents[1]/'workflow_io.py'))
    result=stage(out,digest(sig),lambda work:write_prepared(work,rows,records),a.resume)
    print('TARGET_INPUTS_READY',result,flush=True)


if __name__=='__main__':
    try: main()
    except (OSError,ValueError) as exc: print(f'ERROR: {exc}',file=sys.stderr); sys.exit(1)
