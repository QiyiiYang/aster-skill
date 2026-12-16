#!/usr/bin/env python3
"""Audit a completed L3-04 publication, then release only a reviewed set."""
from __future__ import annotations

import argparse
from collections import Counter
import csv
import io
import json
import math
from pathlib import Path
import re
from statistics import mean, median
import subprocess
import sys

from Bio import Phylo, __version__ as BIO_VERSION

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from workflow_io import (PipelineError, atomic_json, digest, file_info, output_hashes,
                         read_tsv, sha256, stage, write_tsv)
from wga_runtime import Runtime, code_inputs, config_file, resolve, resources

import tree_diagnostics as diag
import tree_rebuild as refit

COMMON = {'schema_version','resources','published','user_confirmed'}
FIELDS = {'assess': {'weak_below','treeshrink'}, 'release': {'assessment','decisions'},
          'rebuild': {'assessment','tip_decisions','alignment_manifest','gene_config'}}
OPTIONAL = {'assess': ('diagnostics','profiles','alignment_manifest'),
            'release': ('min_informative_trees',), 'rebuild': ('matching_config',)}
LABEL = re.compile(r'[A-Za-z0-9_][A-Za-z0-9_.-]*')
SCALES = {'ufboot':100, 'alrt':1}


def require(ok, message):
    if not ok:
        raise PipelineError(message)


def checked_stage(folder):
    receipt = json.loads((folder/'complete.json').read_text())
    require(output_hashes(folder) == receipt['outputs'], 'Changed or incomplete publication: '+str(folder))
    return receipt['result']


def publication(folder):
    meta = checked_stage(folder)
    require(meta['copy_state'] in ('single','family'), 'Unsupported copy state')
    support = json.loads((folder/'support.json').read_text())
    method = support['method']
    require(method in SCALES and SCALES[method] == support['scale'] and support['collapse'] is False,
            'Require one explicit L3-04 support method and scale')
    rows = read_tsv(folder/'gene_trees.tsv', ['locus','state','support','support_scale','retained_splits'])
    lines = (folder/'all_gene_trees.nwk').read_text().splitlines()
    require(len(rows) == len(lines) == meta['trees'], 'Tree count mismatch')
    loci = {}
    for row, line in zip(rows,lines):
        loc = row['locus']
        require(LABEL.fullmatch(loc) and loc not in loci and row['state']=='ok', 'Bad locus or status: '+loc)
        require(row['support']==method and int(row['support_scale'])==support['scale'], 'Mixed support: '+loc)
        require(line.endswith(';') and line.count(';')==1 and
                (folder/'trees'/(loc+'.nwk')).read_text().strip()==line, 'Tree list mismatch: '+loc)
        loci[loc] = dict(line=line, tips={}, ids={}, records=set(), expected=int(row['retained_splits']))
    genes = set()
    for row in read_tsv(folder/'tip_map.tsv', ['locus','record_id','tip','sample']):
        loc, tip, sample, record = (row[k] for k in ('locus','tip','sample','record_id'))
        require(loc in loci and all(LABEL.fullmatch(x) for x in (tip,sample,record)), 'Invalid tip mapping')
        entry = loci[loc]
        require(tip not in entry['tips'] and record not in entry['records'], 'Duplicate tip/record: '+loc)
        if meta['copy_state']=='single':
            require(tip==sample, 'Single-copy tree must have species labels')
        else:
            require(tip==record and tip not in genes, 'Family gene IDs must be globally unique')
            genes.add(tip)
        entry['tips'][tip] = sample
        entry['records'].add(record)
        entry['ids'][record] = tip
    return meta, support, loci


def tree_metrics(loc, entry, scale, cutoff, writer, opts):
    try:
        tree = Phylo.read(io.StringIO(entry['line']), 'newick')
    except Phylo.NewickIO.NewickError as exc:
        raise PipelineError('Malformed Newick: '+loc) from exc
    mapping = entry['tips']
    tips = tree.get_terminals()
    require(len(tips)==len(mapping) and {c.name for c in tips}==set(mapping), 'Tip set differs: '+loc)
    samples = Counter(mapping.values())
    require(len(samples)>=4, 'Fewer than four species: '+loc)
    require(len(tree.root.clades)>=3, 'Require the L3-04 unrooted representation: '+loc)
    lengths, supports, internal = {}, [], []
    # A split admits a four-species quartet iff each side has >=2 species and
    # their union has >=4. For families this is structural, not a speciation test.
    informative = positive = 0
    diam = 0
    heights, below = {}, {}
    for node in tree.find_clades(order='postorder'):
        if node is not tree.root:
            d = node.branch_length
            require(d is not None and math.isfinite(d) and d>=0, 'Bad branch length: '+loc)
        if node.is_terminal():
            lengths[node.name] = d
            heights[node] = 0
            below[node] = Counter([mapping[node.name]])
            continue
        require(len(node.clades)>=2, 'Unary node: '+loc)
        paths = sorted((heights.pop(c)+c.branch_length for c in node.clades),reverse=True)
        diam = max(diam, paths[0]+paths[1])
        heights[node] = paths[0]
        group = Counter()
        for c in node.clades:
            group.update(below.pop(c))
        below[node] = group
        if node is tree.root:
            continue
        v = node.confidence
        require(v is not None and math.isfinite(v) and 0<=v<=scale, 'Missing/out-of-range support: '+loc)
        supports.append(v)
        internal.append(d)
        possible = len(group)>=2 and len(samples-group)>=2
        informative += int(possible)
        positive += int(possible and d>0)
        writer.writerow([loc,len(internal),d,v,'' if cutoff is None else int(v<cutoff),int(possible)])
    require(len(internal)==entry['expected'], 'Internal split count disagrees with L3-04: '+loc)
    row = dict(locus=loc,tips=len(tips),species=len(samples),multicopy_species=sum(n>1 for n in samples.values()),
                internal_splits=len(internal),quartet_splits=informative,positive_quartet_splits=positive,
                resolution=len(internal)/(len(tips)-3),zero_internal=internal.count(0),
                total_length=math.fsum(lengths.values())+math.fsum(internal),diameter=diam,
                terminal_median=median(lengths.values()),terminal_max=max(lengths.values()),
                support_min=min(supports,default=''),support_median=median(supports) if supports else '',
                support_mean=mean(supports) if supports else '',support_max=max(supports,default=''),
                weak_splits='' if cutoff is None else sum(v<cutoff for v in supports))
    diag.extend(row,tree,entry,supports,internal,lengths,opts)
    return row, lengths


def shrink_settings(value, base, timeout):
    if value is None:
        return None
    required = {'runtime_file','version','mode','quantile','centroid'}
    require(isinstance(value,dict) and set(value)==required, 'Explicit TreeShrink settings required')
    require(value['mode'] in ('auto','per-gene','per-species','all-genes'), 'Invalid TreeShrink mode')
    q = value['quantile']
    require(type(q) in (int,float) and 0<q<1 and type(value['centroid']) is bool, 'Bad quantile/centroid')
    return Runtime(resolve(value['runtime_file'],base), {'treeshrink':value['version']},
                   {'treeshrink':dict(args=['-v'],exit_codes=[0])},timeout)


def screen(work, cfg, runtime, loci, family):
    root = work/'screen'
    root.mkdir()
    # The native filtered trees remain diagnostic artifacts. Never feed them
    # into release, which always uses the original L3-04 lines.
    source = root/'input.tree'
    source.write_text(''.join(e['line']+'\n' for e in loci.values()))
    cmd = [runtime.tool('treeshrink'),'-t','input.tree','-o','results','-O','screen',
           '-m',cfg['mode'],'-q',str(cfg['quantile'])]
    if cfg['centroid']:
        cmd.append('-c')
    if family:
        with (root/'gene_to_species.tsv').open('w') as handle:
            for e in loci.values():
                for gene, sample in e['tips'].items():
                    handle.write(gene+'\t'+sample+'\n')
        cmd += ['-g','gene_to_species.tsv']
    with runtime:
        runtime.preflight(root,['treeshrink'])
        runtime.launch(cmd,root,'treeshrink')
    lines = (root/'results/screen.txt').read_text().splitlines()
    require(len(lines)==len(loci), 'TreeShrink must report one line per tree, including empty sets')
    flags = {}
    for (loc,entry), line in zip(loci.items(),lines):
        names = line.split()
        require(len(names)==len(set(names)) and set(names)<=entry['tips'].keys(), 'Unexpected TreeShrink tip: '+loc)
        flags[loc] = set(names)
    return flags


def gate(count, minimum=None):
    # No universal biological tree-count cutoff. Zero is structurally unusable.
    require(minimum is None or (type(minimum) is int and minimum >= 1),
            'min_informative_trees must be null or a confirmed positive integer')
    if count == 0 or (minimum is not None and count < minimum):
        return 'blocked'
    return 'warning' if minimum is None else 'normal'


def assess(work, cfg, meta, support, loci, runtime, source_id, opts):
    limit = cfg['weak_below']
    require(limit is None or (type(limit) in (int,float) and 0<=limit<=support['scale']),
            'weak_below must be null or in the native support scale')
    metrics, lengths = [], {}
    with (work/'internal_branches.tsv').open('w',newline='') as f:
        writer = csv.writer(f,delimiter='\t',lineterminator='\n')
        writer.writerow(['locus','postorder_index','length','support','below_threshold','four_species_possible'])
        for loc, entry in loci.items():
            row, lengths[loc] = tree_metrics(loc,entry,support['scale'],limit,writer,opts)
            metrics.append(row)
    family = meta['copy_state']=='family'
    flags = screen(work,cfg['treeshrink'],runtime,loci,family) if runtime else {}
    occupancy, occurrences, hits = Counter(),Counter(),Counter()
    with (work/'tips.tsv').open('w',newline='') as f:
        writer = csv.writer(f,delimiter='\t',lineterminator='\n')
        writer.writerow(['locus','tip','sample','terminal_length','treeshrink_candidate'])
        for r in metrics:
            loc = r['locus']
            mapping = loci[loc]['tips']
            occupancy.update(set(mapping.values()))
            occurrences.update(mapping.values())
            r['treeshrink_candidates'] = len(flags[loc]) if runtime else ''
            for tip, sample in mapping.items():
                hit = runtime is not None and tip in flags[loc]
                hits[sample] += int(hit)
                writer.writerow([loc,tip,sample,lengths[loc][tip],int(hit) if runtime else ''])
    for r in metrics:
        r['observed_species_fraction'] = r['species']/len(occupancy)
    write_tsv(work/'tree_metrics.tsv',list(metrics[0]),metrics)
    write_tsv(work/'samples.tsv',['sample','loci','tips','flagged_tips'],
              (dict(sample=x,loci=occupancy[x],tips=occurrences[x],flagged_tips=hits[x] if runtime else '')
               for x in sorted(occupancy)))
    review = digest([source_id,cfg,metrics,{k:sorted(v) for k,v in flags.items()},sha256(work/'plan.json')])
    write_tsv(work/'decisions.template.tsv',['review','locus','decision','reason'],
              (dict(review=review,locus=x,decision='pending',reason='') for x in loci))
    diag.compare(work,cfg.get('profiles',{}),metrics,review)
    if runtime:
        write_tsv(work/'tip_decisions.template.tsv',
                  ['review','locus','tip','record_id','sample','decision','reason'],
                  (dict(review=review,locus=loc,tip=tip,record_id=rid,sample=e['tips'][tip],
                        decision='pending',reason='') for loc,e in loci.items()
                   for rid,tip in e['ids'].items() if tip in flags[loc]))
    count = sum(r['quartet_splits']>0 for r in metrics)
    summary = dict(source_id=source_id,review=review,state='pending',dataset=meta['dataset'],
                   copy_state=meta['copy_state'],trees=len(loci),species=len(occupancy),
                   support_method=support['method'],scale=support['scale'],weak_below=limit,
                   treeshrink=cfg['treeshrink'],candidate_tips=sum(hits.values()) if runtime else None,
                   trees_with_quartet_split=count,provisional_gate=gate(count))
    atomic_json(work/'summary.json',summary)
    return summary


def release(work, meta, support, loci, assessment, decisions, source_id, minimum=None):
    report = checked_stage(assessment)
    require(report['source_id']==source_id and report['state']=='pending' and
            report==json.loads((assessment/'summary.json').read_text()), 'Assessment does not match source')
    rows = read_tsv(decisions,['review','locus','decision','reason'])
    require([r['locus'] for r in rows]==list(loci), 'One decision per locus in the original order is required')
    metrics = read_tsv(assessment/'tree_metrics.tsv',['locus','quartet_splits','treeshrink_candidates'])
    require([r['locus'] for r in metrics]==list(loci), 'Assessment order mismatch')
    keep = []
    for r, m in zip(rows,metrics):
        require(r['review']==report['review'] and r['decision'] in ('keep','exclude'), 'Unreviewed or stale decision')
        if r['decision']=='exclude' or m['treeshrink_candidates'] not in ('','0'):
            require(r['reason'].strip(), 'Explain exclusions and decisions on flagged trees: '+r['locus'])
        if r['decision']=='keep':
            keep.append(r['locus'])
    write_tsv(work/'decisions.tsv',list(rows[0]),rows)
    selected = set(keep)
    count = sum(m['locus'] in selected and int(m['quartet_splits'])>0 for m in metrics)
    family = meta['copy_state']=='family'
    result = dict(dataset=meta['dataset'],review=report['review'],kept=len(keep),excluded=len(rows)-len(keep),
                  informative=count,gate=gate(count, minimum),min_informative_trees=minimum,
                  copy_state='multi' if family else 'single',
                  methods=['ASTRAL-Pro3'] if family else ['ASTRAL-IV','wASTRAL'],
                  support_method=support['method'],support_scale=support['scale'],
                  wastral_flag=None if family else ('-S' if support['method']=='ufboot' else '-L'))
    if result['gate']=='blocked':
        result['methods'] = []
        result['wastral_flag'] = None
    else:
        with (work/'all_gene_trees.nwk').open('w') as f:
            for loc in keep:
                f.write(loci[loc]['line']+'\n')
        with (work/'gene_to_species.tsv').open('w') as f:
            if family:
                for loc in keep:
                    for tip,sample in loci[loc]['tips'].items():
                        f.write(tip+'\t'+sample+'\n')
            else:
                for sample in sorted({s for loc in keep for s in loci[loc]['tips'].values()}):
                    f.write(sample+'\t'+sample+'\n')
        result['tree_sha256'] = sha256(work/'all_gene_trees.nwk')
        result['map_sha256'] = sha256(work/'gene_to_species.tsv')
    atomic_json(work/'handoff.json',result)
    return result


def run(args):
    path = args.config.resolve(strict=True)
    cfg = config_file(path,COMMON | FIELDS[args.step],OPTIONAL.get(args.step,()))
    require(cfg['user_confirmed'] is True, 'Confirm this step and its settings with the user')
    out = args.output_dir.resolve()
    resources(cfg['resources'],out,args.allow_local)
    folder = resolve(cfg['published'],path.parent)
    require(not out.is_relative_to(folder), 'Keep outputs outside L3-04 published/')
    meta,support,loci = publication(folder)
    source_id = sha256(folder/'complete.json')
    inputs = [file_info(folder/'complete.json')]
    code = [Path(__file__),Path(diag.__file__),Path(refit.__file__)]
    if args.step=='assess':
        lineage = folder/'lineage.json'
        historical = json.loads(lineage.read_text()).get('removed_tips',[]) if lineage.exists() else ()
        opts = diag.options(cfg,path.parent,meta,loci,inputs,historical)
        if opts['saturation'] or 'alignment_manifest' in cfg:
            refit.attach(cfg,path.parent,folder,meta,loci,inputs)
        runtime = shrink_settings(cfg['treeshrink'],path.parent,cfg['resources']['timeout_seconds'])
        if runtime:
            cfg['treeshrink']['runtime_file'] = str(runtime.path)
            inputs += runtime.track()
    else:
        assessment = resolve(cfg['assessment'],path.parent)
        require(not out.is_relative_to(assessment), 'Keep outputs outside the assessment')
        inputs.append(file_info(assessment/'complete.json'))
        if args.step=='rebuild':
            report = checked_stage(assessment)
            require(report['source_id']==source_id and report['state']=='pending' and report['candidate_tips'],
                    'Require a matching TreeShrink review with candidate tips')
            job = refit.prepare(cfg,path.parent,folder,assessment,meta,loci,inputs,code,report)
        else:
            decisions = resolve(cfg['decisions'],path.parent)
            require(not decisions.is_relative_to(assessment), 'Copy decisions outside assessment first')
            inputs.append(file_info(decisions))
    plan = dict(step=args.step,config=cfg,inputs=inputs,code=code_inputs(code),
                biopython=BIO_VERSION,output=str(out))

    def action(work):
        atomic_json(work/'plan.json',plan)
        if args.step=='assess':
            return assess(work,cfg,meta,support,loci,runtime,source_id,opts)
        if args.step=='rebuild':
            return refit.execute(work,folder,assessment,meta,support,loci,job,args.allow_local,run)
        return release(work,meta,support,loci,assessment,decisions,source_id,
                       cfg.get('min_informative_trees'))
    return stage(out,digest(plan),action,args.resume)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--step',required=True,choices=FIELDS)
    parser.add_argument('--config',type=Path,required=True)
    parser.add_argument('--output-dir',type=Path,required=True)
    parser.add_argument('--resume',action='store_true')
    parser.add_argument('--allow-local',action='store_true')
    try:
        print(json.dumps(run(parser.parse_args()),sort_keys=True))
    except (OSError, ValueError, KeyError, Phylo.NewickIO.NewickError, subprocess.SubprocessError) as exc:
        parser.exit(1,'ERROR: '+str(exc)+'\n')
