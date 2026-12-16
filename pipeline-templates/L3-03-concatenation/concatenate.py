#!/usr/bin/env python3
"""L3-02 reviewed alignments -> matrix and partitions -> model selection -> ML or Bayesian tree."""
from __future__ import annotations

import argparse
from collections import defaultdict
import csv
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

from Bio import Phylo, __version__ as BIO_VERSION

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
sys.path.insert(0,str(ROOT/'L3-02-sequence-evaluate'))
import sequence_metrics as metrics
import partition_models as pm
import bayesian as bayes
from workflow_io import (PipelineError, atomic_json, digest, file_info, output_hashes,
                         read_tsv, sha256, stage, write_tsv)
from wga_runtime import code_inputs, config_file, integer, resolve, resources

COMMON = 'schema_version user_confirmed resources'.split()
FIELDS = {
    'models': pm.MODEL_FIELDS,
    'bayes': bayes.FIELDS,
    'matrix': 'source_dir statistics_dir input_kind dataset_id loci copy_state missing partition'.split(),
    'tree': pm.SOURCE+pm.SELECTION+['engine','support','replicates']
}


def check(ok, message):
    if not ok:
        raise PipelineError(message)


def load(path):
    return json.loads(path.read_text(encoding='utf-8'))


def upstream(value, base, out, inputs):
    folder = resolve(value,base)
    check(not out.is_relative_to(folder),'Use a new output directory outside upstream inputs')
    receipt = folder/'complete.json'
    inputs.append(file_info(receipt))
    proof = load(receipt)
    check(proof['outputs']==output_hashes(folder), 'Changed upstream outputs: '+str(folder))
    return folder,proof['result']


def select(cfg,base,out,inputs):
    root,result = upstream(cfg['source_dir'],base,out,inputs)
    check(cfg['copy_state']=='single','Resolve multi-copy families upstream or use L3-04 family trees')
    check(cfg['missing'] in ('pad_N','complete'),'Select pad_N or complete')
    check(cfg['partition'] in ('none','locus','codon','locus_codon'),'Invalid partition strategy')
    dataset = metrics.label(cfg['dataset_id'])
    fields = ['dataset_id','locus','path','sequence_kind']
    windows = cfg['input_kind']=='windows'
    check(windows or cfg['input_kind']=='filtered','Expected filtered or windows')
    if windows:
        check(cfg['statistics_dir'] is None and result['evaluation_state']=='selected'
              and result['scheme']==dataset,'Require one approved L3-02 WGA selection')
        manifest = root/'l3_inputs.tsv'
        rows = read_tsv(manifest,fields+['reference_sequence','start0','end0','profile','overlapping'])
        check(len(rows)==result['selected'] and all(r['profile']==result['profile'] and
              r['dataset_id']==dataset and r['sequence_kind']=='nt' for r in rows),'Mixed WGA selections')
        mapping = root/'sequence_map.tsv'
        cohort = root/'sample_map.tsv'
    else:
        check(result['status'] in ('MISSINGNESS_TAPER_COMPLETE','MISSINGNESS_TRIMAL_COMPLETE'),
              'Require a completed L3-02 filtering run')
        stats,report = upstream(cfg['statistics_dir'],base,out,inputs)
        check(report['status']=='STATISTICS_COMPLETE_PENDING_EVALUATION','Post-filter statistics required')
        manifest = root/'statistics_inputs.tsv'
        rows = [r for r in read_tsv(manifest,fields+['sequence_map','sample_map','column_map',
                'filter_state','requires_mafft','alignment_state','sequence_type']) if r['dataset_id']==dataset]
        check(rows and all(r['filter_state']=='selected_filters_complete' and r['requires_mafft']=='0'
              and r['sequence_type']=='nucleotide' for r in rows),'Require filtered nucleotide alignments')
        mapping = root/'sequence_maps'/(dataset+'.tsv')
        cohort = root/'sample_maps'/(dataset+'.tsv')
        evidence = load(stats/'statistics_plan.json')['inputs']
        hashes = {(Path(i['path']).name,i['sha256']) for i in evidence}
        check(all((p.name,sha256(p)) in hashes for p in (manifest,mapping,cohort)),
              'Statistics must be recomputed on this filtered manifest and maps')
        measured = {r['locus']:r for r in read_tsv(stats/'locus_metrics.tsv',
                    ['dataset_id','locus','alignment_length','sequence_kind']) if r['dataset_id']==dataset}
        check(set(measured)=={r['locus'] for r in rows},'Post-filter locus set mismatch')
    available = {metrics.label(r['locus']):r for r in rows}
    check(len(available)==len(rows),'Repeated locus')
    chosen = cfg['loci']
    if chosen=='all':
        chosen = list(available)
    check(isinstance(chosen,list) and chosen and len(chosen)==len(set(chosen))
          and set(chosen)<=available.keys(),'Explicitly choose unique eligible loci or all')
    samples = [r['sample'] for r in read_tsv(cohort,['sample'])]
    check(len(samples)>=4 and len(set(samples))==len(samples) and
          all(re.fullmatch(r'[A-Za-z0-9_][A-Za-z0-9_.-]*',s) for s in samples),'Invalid L3-02 cohort')
    sample_set = set(samples)
    groups = defaultdict(dict)
    for item in read_tsv(mapping,['locus','record_id','sample']):
        loc,rid,sample = (item[k] for k in ('locus','record_id','sample'))
        check(loc in available and rid not in groups[loc] and sample in sample_set,'Invalid sequence mapping')
        groups[loc][rid] = sample
    intervals = defaultdict(list)
    selected = []
    for loc in chosen:
        r = available[loc]
        kind = r['sequence_kind']
        rel = Path('alignments') if windows else Path('alignments')/dataset
        path = root/rel/(loc+'.fasta')
        check(Path(r['path']).name==path.name and path.is_file(),'Unexpected alignment path: '+loc)
        check(kind in ('cds','nt') and (kind=='cds' or 'codon' not in cfg['partition']),
              'Codon partitions require protein-guided CDS')
        group = groups[loc]
        check(len(group)==len(set(group.values())), 'Multiple records per sample: '+loc)
        bed = None
        if windows:
            chrom,start,end = r['reference_sequence'],int(r['start0']),int(r['end0'])
            check(chrom and 0<=start<end,'Invalid window coordinates')
            intervals[chrom].append((start,end,loc))
        else:
            state = r['alignment_state']
            check(state in ('aligned','protein_guided_codon_aligned','reference_coordinate_trimmed',
                  'reference_coordinate_masked') and (kind=='cds')==(state=='protein_guided_codon_aligned')
                  and bool(r['column_map'])==state.startswith('reference_coordinate_'),
                  'Alignment state mismatch: '+loc)
            check((path.name,sha256(path)) in hashes and measured[loc]['sequence_kind']==kind,
                  'Post-filter sequence mismatch: '+loc)
            if r['column_map']:
                bed = root/'column_maps'/dataset/(loc+'.bed')
                check((bed.name,sha256(bed)) in hashes,'Coordinate evidence mismatch')
                for line in bed.read_text().splitlines():
                    if not line.strip() or line.startswith('#'):
                        continue
                    chrom,start,end = line.split('\t')
                    spans = intervals[chrom]
                    if spans and spans[-1][2]==loc and spans[-1][1]==int(start):
                        spans[-1] = (spans[-1][0],int(end),loc)
                    else:
                        spans.append((int(start),int(end),loc))
        selected.append((r,path,group,bed,None if windows else int(measured[loc]['alignment_length'])))
    check(len({r['sequence_kind'] for r,*_ in selected})==1,'Do not mix CDS and NT')
    for chrom,spans in intervals.items():
        spans.sort()
        for a,b in zip(spans,spans[1:]):
            check(a[1]<=b[0],f'Overlapping coordinates on {chrom}: {a[2]} and {b[2]}. Select disjoint loci')
    return selected,samples


def partitions(mode,blocks):
    if mode=='none':
        return []
    if mode=='codon':
        blocks = [dict(start1=1,end1=blocks[-1]['end1'])]
    result = []
    for i,r in enumerate(blocks,1):
        for offset in range(1 if mode=='locus' else 3):
            start,end = r['start1']+offset,r['end1']
            name = f'p{i}' if mode=='locus' else f'p{i}_c{offset+1}'
            result.append(dict(name=name,start1=start,end1=end,step=1 if mode=='locus' else 3))
    return result


def make_matrix(work,cfg,selected,samples):
    blocks = []
    width = 0
    coverage = {s:dict(sample=s,loci_present=0,padded_bases=0,acgt_bases=0) for s in samples}
    # Bound memory to the current alignment plus a small batch of columns.
    with tempfile.TemporaryDirectory(dir=work) as tmp, (work/'records.tsv').open('w',newline='') as handle:
        records = csv.writer(handle,delimiter='\t',lineterminator='\n')
        records.writerow(['locus','record_id','sample'])
        files = {s:Path(tmp)/str(i) for i,s in enumerate(samples)}
        buf = {s:bytearray() for s in samples}
        batch = 0
        for index,(row,path,group,bed,expected) in enumerate(selected,1):
            loc = row['locus']
            ids,seqs = metrics.alignment(path,row['sequence_kind'])
            check(set(ids)==group.keys(),'FASTA and mapping differ: '+loc)
            n = len(seqs[0])
            check(expected is None or expected==n,'Width differs from report: '+loc)
            if bed:
                metrics.column_coordinates(bed,n)
            by_sample = {}
            for rid,seq in zip(ids,seqs):
                sample = group[rid]
                by_sample[sample] = seq.replace('X','N')
                records.writerow([loc,rid,sample])
            check(sum(bool(set(seq)&set('ACGT')) for seq in seqs)>=4,'Fewer than four observed samples: '+loc)
            check(cfg['missing']=='pad_N' or len(ids)==len(samples),'Incomplete locus: '+loc)
            blocks.append(dict(locus=loc,start1=width+1,end1=width+n,length=n,present=len(ids),
                               reference_sequence=row.get('reference_sequence',''),
                               start0=row.get('start0',''),end0=row.get('end0',''),sha256=sha256(path)))
            width += n
            batch += n*len(samples)
            for sample in samples:
                item = coverage[sample]
                if sample in by_sample:
                    seq = by_sample[sample]
                    item['loci_present'] += 1
                    item['acgt_bases'] += sum(seq.count(c) for c in 'ACGT')
                else:
                    seq = 'N'*n
                    item['padded_bases'] += n
                buf[sample].extend(seq.encode('ascii'))
            if batch>=8388608 or index==len(selected):
                for sample,p in files.items():
                    with p.open('ab') as f:
                        f.write(buf[sample])
                    buf[sample].clear()
                batch = 0
        matrix = work/'supermatrix.fasta'
        with matrix.open('wb') as f:
            for sample,p in files.items():
                check(coverage[sample]['acgt_bases']>0,'No observed bases for sample: '+sample)
                check(p.stat().st_size==width,'Matrix width mismatch')
                f.write(('>'+sample+'\n').encode('ascii'))
                with p.open('rb') as src:
                    shutil.copyfileobj(src,f)
                f.write(b'\n')
    write_tsv(work/'loci.tsv',list(blocks[0]),blocks)
    write_tsv(work/'samples.tsv',list(coverage[samples[0]]),coverage.values())
    parts = partitions(cfg['partition'],blocks)
    write_tsv(work/'partitions.tsv',['name','start1','end1','step'],parts)
    pm.nexus(work/'partitions.nex',pm.initial(work,dict(partitions=len(parts),columns=width)))
    return dict(status='matrix_ready',dataset=cfg['dataset_id'],kind=selected[0][0]['sequence_kind'],
                samples=samples,loci=len(blocks),columns=width,partition=cfg['partition'],
                partitions=len(parts),matrix_sha256=sha256(matrix))


def tree_settings(cfg,base,out,inputs,step):
    folder,meta = upstream(cfg['matrix_dir'],base,out,inputs)
    check(meta['status']=='matrix_ready' and inputs[0]['sha256']==cfg['receipt_sha256'],
          'Review this matrix and partition receipt first')
    if step=='models':
        check(cfg['search'] in pm.alt.TOOLS,'Unknown model selection method')
        return folder,meta,pm.engine(cfg,base,inputs,*pm.alt.TOOLS[cfg['search']]),None
    approved = pm.reviewed(cfg,base,out,inputs,upstream,meta)
    if step=='bayes':
        return folder,meta,pm.engine(cfg,base,inputs,'mb','3.2.'),approved
    name = cfg['engine']
    check(name in ('iqtree3','raxml-ng') and set(cfg['tool_versions'])=={name},'Pin the chosen ML engine')
    iq = name=='iqtree3'
    check(cfg['support']==('ufboot' if iq else 'fbp'),'Require IQ-TREE UFBoot or RAxML-NG FBP')
    count = integer(cfg['replicates'],'replicates')
    check(not iq or count>=1000,'UFBoot requires >=1000 replicates')
    return folder,meta,pm.engine(cfg,base,inputs,name,'3.' if iq else '2.'),approved


def infer(work,cfg,folder,meta,runtime,approved):
    name = cfg['engine']
    iq = name=='iqtree3'
    matrix = 'supermatrix.fasta'
    shutil.copyfile(folder/matrix,work/matrix)
    check(sha256(work/matrix)==meta['matrix_sha256'],'Matrix changed')
    threads = str(cfg['resources']['cpus'])
    cmd = [runtime.tool(name),'--prefix','ml','--seed',str(cfg['seed'])]
    partfile = 'selected.nex' if iq else 'selected.raxml'
    shutil.copyfile(approved/partfile,work/partfile)
    if iq:
        # Explicit per-block models take precedence. Suppress IQ-TREE's implicit MFP default.
        rows = read_tsv(approved/'models.tsv',['iq_model','raxml_model'])
        cmd += ['-s',matrix,'-T',threads,'-B',str(cfg['replicates']),'-p',partfile,'-m',rows[0]['iq_model']]
    else:
        cmd += ['--all','--msa',matrix,'--model',partfile,'--threads',threads,'--bs-metric','fbp',
                '--bs-trees',str(cfg['replicates']),'--brlen','scaled']
    with runtime:
        runtime.preflight(work,[name])
        runtime.launch(cmd,work,'inference')
    if iq:
        report = (work/'ml.iqtree').read_text()
        check(not re.search(r'(?im)^Best-fit model according to',report),'Unexpected second model search')
        table = re.search(r'(?m)^\s*ID\s+Model\s+Speed\s+Parameters\s*\n((?:[ \t]*\d+[ \t]+[^\n]+\n)+)',report)
        if table:
            models = [line.split()[1] for line in table[1].splitlines()]
        else:
            models = re.findall(r'(?im)^Model of substitution:\s*(\S+)',report)
        check([pm.translate(m)['raxml_model'] for m in models]==[r['raxml_model'] for r in rows],
              'IQ-TREE fitted model list differs from reviewed selection: '+repr(models))
    output = work/('ml.treefile' if iq else 'ml.raxml.support')
    check(output.read_text().strip().endswith(';'),'Incomplete tree')
    tree = Phylo.read(output,'newick')
    tips = [c.name for c in tree.get_terminals()]
    check(sorted(tips)==sorted(meta['samples']),'ML tree sample mismatch')
    values = []
    for node in tree.find_clades():
        if node is tree.root:
            continue
        check(node.branch_length is not None and math.isfinite(node.branch_length)
              and node.branch_length>=0 and len(node.clades)!=1,'Invalid branch or unary node')
        if not node.is_terminal():
            check(node.confidence is not None and 0<=node.confidence<=100,'Missing or invalid support')
            values.append(node.confidence)
    check(values,'No supported internal splits')
    shutil.copyfile(output,work/'concatenation.nwk')
    return dict(selection_sha256=cfg['selection_sha256'],status='ml_complete',dataset=meta['dataset'],engine=name,support=cfg['support'],
                replicates=cfg['replicates'],support_min=min(values),samples=len(tips),
                matrix_sha256=meta['matrix_sha256'],tree_sha256=sha256(work/'concatenation.nwk'))


def run(args):
    cfg = config_file(args.config,COMMON+FIELDS[args.step],pm.alt.PF_KEYS if args.step=='models' else ())
    check(cfg['user_confirmed'] is True,'Confirm this stage with the user')
    out = args.output_dir.resolve()
    base = args.config.resolve().parent
    resources(cfg['resources'],out,args.allow_local)
    inputs = []
    if args.step=='matrix':
        selected,samples = select(cfg,base,out,inputs)
    else:
        folder,meta,runtime,approved = tree_settings(cfg,base,out,inputs,args.step)
    plan = dict(step=args.step,config=cfg,inputs=inputs,output=str(out),biopython=BIO_VERSION,
                python=sys.version,code=code_inputs([Path(__file__),Path(metrics.__file__),Path(pm.__file__),Path(pm.alt.__file__),Path(bayes.__file__)]))

    def action(work):
        atomic_json(work/'plan.json',plan)
        if args.step=='matrix':
            result = make_matrix(work,cfg,selected,samples)
        elif args.step=='models':
            result = pm.select(work,cfg,folder,meta,runtime)
        elif args.step=='bayes':
            result = bayes.infer(work,cfg,folder,meta,runtime,approved)
        else:
            result = infer(work,cfg,folder,meta,runtime,approved)
        for item in inputs:
            check(file_info(item['path'])==item,'Source or runtime changed')
            p = Path(item['path'])
            if p.name=='complete.json':
                check(output_hashes(p.parent)==load(p)['outputs'],'Upstream outputs changed during run')
        atomic_json(work/'summary.json',result)
        return result
    return stage(out,digest(plan),action,args.resume)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--step',required=True,choices=FIELDS)
    parser.add_argument('--config',required=True,type=Path)
    parser.add_argument('--output-dir',required=True,type=Path)
    parser.add_argument('--resume',action='store_true')
    parser.add_argument('--allow-local',action='store_true')
    try:
        print(json.dumps(run(parser.parse_args()),sort_keys=True))
    except (ValueError,KeyError,TypeError,OSError,csv.Error,Phylo.NewickIO.NewickError,
            subprocess.SubprocessError) as exc:
        parser.exit(1,'ERROR: '+str(exc)+'\n')
