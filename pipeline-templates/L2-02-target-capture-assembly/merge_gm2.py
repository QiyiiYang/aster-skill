#!/usr/bin/env python3
"""Strict standalone GeneMiner2 contig collection from an explicit sample manifest."""
import argparse
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from workflow_io import digest, file_info, read_tsv, sha256, stage
from target_io import label, native_gm, normalize_sample, export_loci


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--manifest',type=Path,required=True,help='sample,taxon,contigs_dir TSV; no implicit directory scans')
    p.add_argument('--probe-map',type=Path,required=True,help='prepared probe_map.tsv with a locus column')
    p.add_argument('--mode',choices=('contig','contig_family'),default='contig')
    p.add_argument('--output-dir',type=Path,required=True); p.add_argument('--resume',action='store_true')
    a=p.parse_args(); listing=a.manifest.resolve(strict=True); rows=read_tsv(listing,('sample','contigs_dir')); seen=set(); source_info={}
    loci={r['locus'] for r in read_tsv(a.probe_map,('locus',))}
    out=a.output_dir.resolve()
    for row in rows:
        label(row['sample']); row['taxon']=row.get('taxon') or row['sample']; label(row['taxon'])
        if row['sample'] in seen: raise ValueError('Duplicate sample')
        seen.add(row['sample']); path=Path(row['contigs_dir'])
        path=(path if path.is_absolute() else listing.parent/path).resolve(strict=True)
        if not path.is_dir() or out==path or out in path.parents or path in out.parents:
            raise ValueError('Native inputs and output must be separate directories')
        row['contigs_dir']=str(path)
        source_info[row['sample']]={str(p.relative_to(path)):file_info(p) for p in sorted(path.rglob('*')) if p.is_file()}
    sig=digest(dict(samples=rows,files=source_info,manifest=file_info(listing),probe_map=file_info(a.probe_map),mode=a.mode,
        code=sha256(__file__),io=sha256(Path(__file__).with_name('target_io.py')),
        read_handoff=sha256(Path(__file__).resolve().parents[1]/'read_handoff.py'),
        shared_io=sha256(Path(__file__).resolve().parents[1]/'workflow_io.py')))
    def collect(work):
        root=work/'samples'; root.mkdir()
        for row in rows:
            dest=root/row['sample']; dest.mkdir()
            records=native_gm(Path(row['contigs_dir']),[a.mode],loci)
            normalize_sample(dest,row['sample'],records,[a.mode])
        return export_loci(work,rows,root,[a.mode],loci,native_roots={r['sample']:Path(r['contigs_dir']) for r in rows})
    result=stage(out,sig,collect,a.resume)
    print('GENEMINER_COLLECTION_COMPLETE',result,flush=True)


if __name__=='__main__':
    try: main()
    except (OSError,ValueError) as exc: print(f'ERROR: {exc}',file=sys.stderr); sys.exit(1)
