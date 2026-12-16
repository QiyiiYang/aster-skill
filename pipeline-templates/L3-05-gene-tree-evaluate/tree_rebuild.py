"""Rebuild only explicitly approved loci using the existing L3-04 implementation."""
from __future__ import annotations

from collections import defaultdict
import json
from pathlib import Path
import shutil
import sys
from types import SimpleNamespace

from workflow_io import atomic_json, digest, file_info, read_tsv, sha256, stage, write_tsv
from wga_runtime import Runtime, config_file, resolve
from tree_diagnostics import alignment, check

GT = Path(__file__).resolve().parents[1]/'L3-04-gene-trees'
sys.path.insert(0,str(GT))
import gene_trees as gt


def load(path):
    return json.loads(path.read_text(encoding='utf-8'))


def attach(cfg, base, folder, meta, loci, inputs):
    check(cfg.get('alignment_manifest'), 'Require alignment_manifest for saturation or rebuild')
    manifest = resolve(cfg['alignment_manifest'],base)
    if (folder/'lineage.json').exists():
        proof = load(folder/'lineage.json')
    else:
        path = folder.parent/'plan.json'
        inputs.append(file_info(path))
        plan = load(path)
        check(digest(plan)==load(folder/'complete.json')['signature'], 'Original L3-04 plan mismatch')
        proof = dict(manifest_sha256=plan['files'][0]['sha256'],config=plan['config'],
                     alignments=[item['sha256'] for item in plan['alignments']])
    inputs.append(file_info(manifest))
    check(inputs[-1]['sha256']==proof['manifest_sha256'], 'Manifest differs from original inference')
    rows = read_tsv(manifest,['dataset_id','locus','path','sequence_kind'])
    check([r['locus'] for r in rows]==list(loci) and len(rows)==len(proof['alignments']),
          'Locus count or order mismatch')
    for r, expected in zip(rows,proof['alignments']):
        loc = r['locus']
        check(r['dataset_id']==meta['dataset'] and r['sequence_kind'] in ('cds','nt'), 'Invalid locus: '+loc)
        path = resolve(r['path'],manifest.parent)
        inputs.append(file_info(path))
        check(inputs[-1]['sha256']==expected, 'Alignment changed: '+loc)
        if r.get('column_map') and not Path(r['column_map']).is_absolute():
            r['column_map'] = str((manifest.parent/r['column_map']).resolve())
        if 'sequence_map' in r:
            r['sequence_map'] = 'sequence_map.tsv'
        if 'sample_map' in r and r['sample_map']:
            r['sample_map'] = str((manifest.parent/r['sample_map']).resolve())
        loci[loc].update(msa=path,msa_sha256=expected,kind=r['sequence_kind'])
    return rows,proof['config']


def prepare(cfg, base, folder, assessment, meta, loci, inputs, code, report):
    path = resolve(cfg['tip_decisions'],base)
    check(not path.is_relative_to(assessment), 'Copy tip decisions outside assessment first')
    inputs.append(file_info(path))
    fields = ['review','locus','tip','record_id','sample']
    decisions = read_tsv(path,fields+['decision','reason'])
    template = read_tsv(assessment/'tip_decisions.template.tsv',fields)
    check(len(template)==len(decisions)==report['candidate_tips'], 'Decide every candidate once')
    removed = defaultdict(set)
    for r,t in zip(decisions,template):
        loc,tip = r['locus'],r['tip']
        check(all(r[k]==t[k] for k in fields) and r['review']==report['review']
              and loci[loc]['ids'][r['record_id']]==tip and loci[loc]['tips'][tip]==r['sample'],
              'Stale, reordered or noncandidate tip decision')
        check(r['decision'] in ('keep','remove') and r['reason'].strip(), 'Confirm and explain each tip: '+loc)
        if r['decision']=='remove':
            removed[loc].add(tip)
    check(removed, 'No removals requested. Review locus decisions for release instead')
    rows,original = attach(cfg,base,folder,meta,loci,inputs)
    code.extend([GT/'gene_trees.py',GT/'tree_search.py'])
    settings = {}
    match = original['starts']=='match'
    check(match==('matching_config' in cfg), 'Supply matching_config exactly for matched CASTER runs')
    for name in (['matching_config','gene_config'] if match else ['gene_config']):
        p = resolve(cfg[name],base)
        inputs.append(file_info(p))
        recipe = config_file(p,gt.FIELDS,('support','ufboot_replicates','starts','match_dir'))
        gt.settings(recipe)
        if name=='gene_config':
            keys = ('route','selector','engine','criterion','seed','copy_state','starts',
                    'support','ufboot_replicates','tool_versions')
            check(all(recipe[k]==original[k] for k in keys), 'Refit must preserve the original protocol')
        else:
            check(recipe['route']=='traditional' and recipe['engine']=='raxml-ng'
                  and recipe['copy_state']==meta['copy_state'], 'Require compatible traditional RAxML-NG')
        rt = resolve(recipe['runtime_file'],p.parent)
        inputs.extend(Runtime(rt,recipe['tool_versions'],recipe['version_probes'],
                              cfg['resources']['timeout_seconds']).track())
        recipe.update(runtime_file=str(rt),resources=cfg['resources'],input_kind='reviewed',
                      manifest='changed.tsv',sequence_map='changed_map.tsv')
        if name=='gene_config' and match:
            recipe['match_dir'] = 'matching'
        gt.settings(recipe)
        settings['refit' if name=='gene_config' else 'matching'] = recipe

    previous = load(assessment/'plan.json')
    review = previous['config']
    check(previous['step']=='assess' and review['treeshrink'], 'Missing TreeShrink assessment settings')
    review.update(published='published',alignment_manifest='alignments.tsv',resources=cfg['resources'])
    shrink = review['treeshrink']
    runtime = Runtime(resolve(shrink['runtime_file'],base),{'treeshrink':shrink['version']},
                      {'treeshrink':dict(args=['-v'],exit_codes=[0])},cfg['resources']['timeout_seconds'])
    extra = runtime.track()
    ref = review.get('diagnostics',{}).get('reference_tree')
    if ref:
        extra.append(file_info(resolve(ref,base)))
    prior_hashes = {x['sha256'] for x in previous['inputs']}
    check(all(x['sha256'] in prior_hashes for x in extra), 'TreeShrink runtime or reference changed. Reassess first')
    inputs.extend(extra)
    return SimpleNamespace(removed=dict(removed),decisions=decisions,rows=rows,settings=settings,
                           review=review,source_id=report['source_id'])


def prepare_alignments(work, job, loci):
    (work/'alignments').mkdir()
    maps, changed, hashes, errors = [],[],[],[]
    for r in job.rows:
        loc = r['locus']
        entry = loci[loc]
        remove = job.removed.get(loc,set())
        dest = work/'alignments'/(loc+'.fa')
        r['path'] = str(dest.relative_to(work))
        kept = {rid:tip for rid,tip in entry['ids'].items() if tip not in remove}
        for rid,tip in kept.items():
            maps.append(dict(dataset_id=r['dataset_id'],locus=loc,record_id=rid,sample=entry['tips'][tip]))
        if remove:
            seqs = alignment(entry, preserve_case=True)
            if len({entry['tips'][t] for t in kept.values()})<4:
                errors.append(loc+' fewer than four distinct species')
            elif not any(len(set(col)&set('ACGT'))>=2 for col in zip(*(seqs[t].upper() for t in kept.values()))):
                errors.append(loc+' no resolved variation')
            with dest.open('w') as f:
                for rid,tip in kept.items():
                    f.write('>'+rid+'\n'+seqs[tip]+'\n')
            changed.append(dict(dataset_id=r['dataset_id'],locus=loc,path=r['path'],
                                sequence_kind=entry['kind'],evaluation_state='accepted'))
        else:
            shutil.copyfile(entry['msa'],dest)
            check(sha256(dest)==entry['msa_sha256'], 'Source changed during copy: '+loc)
        hashes.append(sha256(dest))
    check(not errors, 'Review before inference: '+'; '.join(errors))
    write_tsv(work/'alignments.tsv',list(job.rows[0]),job.rows)
    write_tsv(work/'sequence_map.tsv',list(maps[0]),maps)
    write_tsv(work/'changed.tsv',list(changed[0]),changed)
    write_tsv(work/'changed_map.tsv',list(maps[0]),(m for m in maps if m['locus'] in job.removed))
    return dict(manifest_sha256=sha256(work/'alignments.tsv'),alignments=hashes,
                removed_tips=sorted({tip for tips in job.removed.values() for tip in tips}),
                tip_decisions_sha256=sha256(work/'tip_decisions.tsv'),
                source_id=job.source_id,config=job.settings['refit'])


def execute(work, folder, assessment, meta, support, loci, job, local, evaluate):
    write_tsv(work/'tip_decisions.tsv',list(job.decisions[0]),job.decisions)
    lineage = prepare_alignments(work,job,loci)
    if (folder/'lineage.json').exists():
        prior = load(folder/'lineage.json').get('removed_tips',[])
        lineage['removed_tips'] = sorted(set(prior) | set(lineage['removed_tips']))
    for name,recipe in job.settings.items():
        config = work/(name+'.json')
        atomic_json(config,recipe)
        gt.run(SimpleNamespace(config=config,output_dir=work/name,allow_local=local,resume=False))
    revised = work/'refit/published'
    new_status = {r['locus']:r for r in read_tsv(revised/'gene_trees.tsv',['locus'])}
    check(new_status.keys()==job.removed.keys(), 'Refit locus mismatch')
    status = [new_status.get(r['locus'],r) for r in read_tsv(folder/'gene_trees.tsv',['locus','support_min'])]
    mapping = [r for r in read_tsv(folder/'tip_map.tsv',['locus','tip'])
               if r['tip'] not in job.removed.get(r['locus'],set())]

    def publish(dest):
        (dest/'trees').mkdir()
        with (dest/'all_gene_trees.nwk').open('w') as combined:
            for loc in loci:
                src = revised if loc in job.removed else folder
                rel = Path('trees')/(loc+'.nwk')
                shutil.copyfile(src/rel,dest/rel)
                combined.write((dest/rel).read_text().strip()+'\n')
        write_tsv(dest/'tip_map.tsv',list(mapping[0]),mapping)
        write_tsv(dest/'gene_trees.tsv',list(status[0]),status)
        atomic_json(dest/'support.json',dict(support,minimum=min(float(r['support_min']) for r in status)))
        atomic_json(dest/'lineage.json',lineage)
        return meta

    stage(work/'published',digest(lineage),publish,False)
    atomic_json(work/'reassess.json',job.review)
    after = work/'reassessment'
    result = evaluate(SimpleNamespace(config=work/'reassess.json',step='assess',output_dir=after,
                                      allow_local=local,resume=False))
    before_rows = read_tsv(assessment/'tree_metrics.tsv',['locus'])
    after_rows = read_tsv(after/'tree_metrics.tsv',['locus'])
    changes = []
    for old,new in zip(before_rows,after_rows):
        loc = old['locus']
        check(loc==new['locus'], 'Reassessment order mismatch')
        if loc in job.removed:
            for key in new.keys():
                if key!='locus':
                    changes.append(dict(locus=loc,metric=key,before=old.get(key,''),after=new[key]))
    write_tsv(work/'before_after.tsv',list(changes[0]),changes)
    return dict(state='pending',rebuilt=list(job.removed),unchanged=len(loci)-len(job.removed),
                review=result['review'],candidate_tips=result['candidate_tips'])
