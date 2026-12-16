#!/usr/bin/env python3
"""Run one explicitly approved, single-dataset nucleotide gene-tree protocol."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import re
import sys

from Bio import SeqIO, __version__ as BIO_VERSION
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from workflow_io import atomic_json, digest, file_info, read_tsv, sha256, stage, write_tsv
from wga_runtime import Runtime, code_inputs, config_file, integer, resolve, resources
from tree_search import check, search, search_count, tree

FIELDS = ('schema_version manifest sequence_map input_kind copy_state user_confirmed runtime_file '
          'route selector engine criterion seed threads_per_locus max_concurrent retries resources '
          'tool_versions version_probes').split()
PROTOCOLS = {
    ('traditional','modelfinder','iqtree3'): {'iqtree3'},
    ('traditional','moose','raxml-ng'): {'raxml-ng'},
    ('traditional','modeltest-ng','raxml-ng'): {'modeltest-ng','raxml-ng'},
    ('traditional','modeltest-ng','iqtree3'): {'modeltest-ng','iqtree3'},
    ('caster_multi','modeltest-ng','raxml-ng'): {'caster-site','modeltest-ng','raxml-ng','iqtree3'},
}


def settings(cfg):
    check(cfg['user_confirmed'] is True, 'Review inputs, evaluation decisions and method with user first')
    support = cfg.setdefault('support','ufboot')
    check(support in ('ufboot','alrt'),'Choose ufboot or alrt')
    if support=='ufboot':
        check(integer(cfg.setdefault('ufboot_replicates',1000),'ufboot_replicates')>=1000,
              'UFBoot requires at least 1000 replicates')
    else:
        check(cfg.setdefault('ufboot_replicates',None) is None,'Remove UFBoot count for aLRT')
    multi = cfg['route']=='caster_multi'
    starts = cfg.setdefault('starts','match' if multi else 'auto')
    if starts=='match':
        check(multi and cfg.get('match_dir'),'Provide a traditional RAxML-NG match_dir or specify starts')
    else:
        check(cfg.get('match_dir') is None,'match_dir requires starts=match')
        if starts=='auto':
            check(not multi,'Caster requires matched or explicit starts')
        else:
            integer(starts,'starts')
            check(cfg['engine']=='raxml-ng','Explicit start counts are for RAxML-NG comparisons only')
    method = tuple(cfg[k] for k in ('route','selector','engine'))
    check(method in PROTOCOLS,'Unsupported selector/engine protocol')
    check(cfg['criterion'] in ('AIC','AICc','BIC'), 'Choose AIC, AICc or BIC')
    if method[0] == 'caster_multi':
        check(cfg['criterion']=='BIC','CASTER multi-start uses the BIC protocol')
    check(cfg['copy_state'] in ('single','family'), 'Declare single/family')
    check(cfg['input_kind'] in ('windows','filtered','reviewed'), 'Unknown input kind')
    check(cfg['input_kind']!='windows' or cfg['copy_state']=='single','Windows require single-copy tips')
    check(type(cfg['retries']) is int and cfg['retries'] >= 0,'Invalid retry limit')
    for name in ('seed','threads_per_locus','max_concurrent'):
        integer(cfg[name],name)
    check(cfg['threads_per_locus']*cfg['max_concurrent'] <= cfg['resources']['cpus'],'CPU budget exceeded')
    versions = cfg['tool_versions']
    check(set(versions) == PROTOCOLS[method] | {'iqtree3'}, 'Pin exactly the tools used by this protocol')
    for name,major in [('iqtree3','3'),('raxml-ng','2')]:
        if name in versions:
            check(versions[name].startswith(major+'.'), f'Expected {name} major {major}')
    return PROTOCOLS[method] | {'iqtree3'}


def label(value):
    check(re.fullmatch(r'[A-Za-z0-9_][A-Za-z0-9_.-]*',value), f'Unsafe identifier {value!r}')
    return value


def inputs(cfg, base):
    path = resolve(cfg['manifest'],base)
    listing = read_tsv(path,['dataset_id','locus','path','sequence_kind'])
    check(len({r['dataset_id'] for r in listing})==1,'Separate datasets before inference')
    check(len({r['sequence_kind'] for r in listing})==1,'Do not mix NT and CDS')
    if cfg['input_kind']=='windows':
        check(len({r['profile'] for r in listing})==1,'Do not mix filter profiles')
    if cfg['input_kind']=='filtered':
        check(cfg.get('sequence_map') is not None,'Require L3-02 sequence_map.tsv')
    used, mappings, proof = set(), {}, [file_info(path)]
    if cfg['sequence_map'] is not None:
        mapping = resolve(cfg['sequence_map'],base)
        proof.append(file_info(mapping))
        for r in read_tsv(mapping,['locus','record_id','sample']):
            if r.get('dataset_id',listing[0]['dataset_id']) != listing[0]['dataset_id']:
                continue
            group = mappings.setdefault(r['locus'],{})
            check(r['record_id'] not in group,'Duplicate sequence map row')
            group[r['record_id']] = label(r['sample'])
    else:
        check(cfg['input_kind']=='windows','Require an explicit record-to-sample map')
    for r in listing:
        locus = label(r['locus'])
        label(r['dataset_id'])
        check(locus not in used, f'Duplicate locus: {locus}')
        used.add(locus)
        check(r['sequence_kind'] in ('nt','cds') and r.get('requires_mafft','0')=='0',
              'Require evaluated, aligned nucleotides')
        if cfg['input_kind']=='windows':
            check(r.get('evaluation_state','selected') in ('selected','accepted') and
                  r['sequence_kind']=='nt' and r['profile'] and r['reference_sequence']
                  and 0 <= int(r['start0']) < int(r['end0']) and r['overlapping'] in ('0','1'),
                  'Require selected physical windows')
        elif cfg['input_kind']=='filtered':
            check(r.get('evaluation_state') in ('pending','accepted') and
                  r['filter_state']=='selected_filters_complete' and r['sequence_type']=='nucleotide'
                  and r['alignment_state'] in ('aligned','protein_guided_codon_aligned',
                    'reference_coordinate_trimmed','reference_coordinate_masked'),
                  'Require completed L3-02 filters')
        else:
            check(r['evaluation_state']=='accepted','Require reviewed evaluation_state=accepted')
        src = resolve(r['path'],path.parent)
        r['input'] = file_info(src)
        r['mapping'] = mappings.get(locus)
        if cfg['sequence_map'] is not None:
            check(r['mapping'],f'Missing sequence map for {locus}')
    check(len({r['input']['path'] for r in listing})==len(listing),'Repeated alignment path')
    return listing,proof


def alignment(r, family):
    source = Path(r['input']['path'])
    check(sha256(source)==r['input']['sha256'],'Alignment changed after planning')
    with source.open() as handle:
        records = list(SeqIO.parse(handle,'fasta'))
    seqs, tips = {}, {}
    for record in records:
        rid = label(record.id)
        check(rid not in tips and record.description==rid,'Duplicate or ambiguous FASTA header')
        sample = r['mapping'][rid] if r['mapping'] is not None else rid
        tip = rid if family else sample
        check(tip not in seqs,'Duplicate single-copy species or gene tip')
        seq = str(record.seq).upper()
        check(set(seq)<=set('ACGTNRYSWKMBDHV-?') and set(seq)&set('ACGT'),f'Invalid/empty DNA for {rid}')
        if r['sequence_kind']=='cds':
            check(len(seq)%3==0 and all('-' not in seq[i:i+3] or seq[i:i+3]=='---'
                  for i in range(0,len(seq),3)), 'CDS requires aligned triplets')
        seqs[tip]=seq
        tips[rid]=dict(locus=r['locus'],record_id=rid,tip=tip,sample=sample)
    check(r['mapping'] is None or set(tips)==set(r['mapping']), 'Map and FASTA IDs differ')
    check(len({v['sample'] for v in tips.values()})>=4,'Need at least four distinct samples')
    check(len(set(map(len,seqs.values())))==1,'Unequal alignment widths')
    check(any(len(set(col)&set('ACGT'))>=2 for col in zip(*seqs.values())),'No resolved variation')
    return seqs,list(tips.values())


def matched_starts(base, cfg, listing, proof):
    folder = resolve(cfg['match_dir'],base)
    pub = folder/'published/complete.json'
    proof.append(file_info(pub))
    report = json.loads(pub.read_text())['result']
    check(report['route']=='traditional' and report['engine']=='raxml-ng'
          and report['dataset']==listing[0]['dataset_id'] and report['copy_state']==cfg['copy_state'],
          'Mismatch in reference dataset, copy state or search protocol')
    for r in listing:
        loc = folder/'loci'/r['locus']
        receipt = loc/'complete.json'
        proof.append(file_info(receipt))
        record = json.loads(receipt.read_text())
        result = record['result']
        check(result['route']=='traditional' and result['engine']=='raxml-ng','Invalid reference locus')
        log = loc/'ml0.raxml.log'
        check(sha256(log)==record['outputs'][log.name]['sha256'],'Reference search log changed')
        r['starts'] = search_count(log.read_text())
        r['reference_hash'] = record['outputs']['input.fa']['sha256']


def run(args):
    cfg = config_file(args.config,FIELDS,('support','ufboot_replicates','starts','match_dir'))
    out = args.output_dir.resolve()
    base = args.config.resolve().parent
    resources(cfg['resources'],out,args.allow_local)
    needed = settings(cfg)
    listing,proof = inputs(cfg,base)
    runtime = Runtime(resolve(cfg['runtime_file'],base),cfg['tool_versions'],cfg['version_probes'],
                      cfg['resources']['timeout_seconds'])
    if cfg['starts']=='match':
        matched_starts(base,cfg,listing,proof)
    stride = max(7, max((r.get('starts',cfg['starts']) for r in listing),default=1)
                 if cfg['starts']!='auto' else 1)
    check(cfg['seed']+stride*len(listing)<2147483647, 'Seed range exceeds tool limit')
    if cfg['copy_state']=='family':
        check(len({tip for r in listing for tip in r['mapping']}) ==
              sum(len(r['mapping']) for r in listing),'Family gene-tip IDs must be unique across loci')
    plan = dict(config=cfg,files=proof,tools=runtime.track(),python=sys.version,biopython=BIO_VERSION,
                code=code_inputs([Path(__file__),Path(__file__).with_name('tree_search.py')]),
                alignments=[r['input'] for r in listing])
    signature = digest(plan)
    if out.exists():
        check(args.resume and (out/'plan.json').is_file() and
              digest(json.loads((out/'plan.json').read_text()))==signature,'Existing output needs exact --resume')
    else:
        out.mkdir(parents=True)
        atomic_json(out/'plan.json',plan)

    def infer(item):
        index,r = item
        locus = r['locus']
        seed = cfg['seed'] + index*stride
        dest = out/'loci'/locus
        token = digest([signature,index,locus])
        attempt = -1
        try:
            seqs,tips = alignment(r,cfg['copy_state']=='family')

            def action(work):
                local = dict(cfg,starts=r.get('starts',cfg['starts']),reference_hash=r.get('reference_hash'))
                result = search(work,seqs,local,runtime,seed)
                write_tsv(work/'tips.tsv',list(tips[0]),tips)
                return result

            for attempt in range(cfg['retries']+1):
                check(not runtime.cancel.is_set(),'Cancelled')
                try:
                    result = stage(dest,token,action,args.resume)
                    tree(dest/'result.nwk',seqs)
                    return dict(locus=locus,state='ok',attempts=attempt+1,error='',
                                model=result['model'],retained_splits=result['retained_splits'],
                                ml_searches=result.get('ml_searches',''),iq_nni_candidates=result.get('iq_nni_candidates',''),
                                unique_start_topologies=result.get('unique_start_topologies',''),
                                support=result['support'],support_scale=result['support_scale'],
                                support_min=result['support_min'],support_max=result['support_max'])
                except Exception:
                    if dest.exists() or attempt==cfg['retries'] or runtime.cancel.is_set():
                        raise
        except Exception as exc:
            return dict(locus=locus,state='failed',attempts=attempt+1,
                        error=str(exc),model='',retained_splits='',ml_searches='',iq_nni_candidates='',
                        unique_start_topologies='',support='',support_scale='',support_min='',support_max='')

    def publish(work):
        trees=work/'trees'
        trees.mkdir()
        with (work/'all_gene_trees.nwk').open('w') as combined, (work/'tip_map.tsv').open('w') as mapping:
            mapping.write('locus\trecord_id\ttip\tsample\n')
            for row in listing:
                locus = row['locus']
                folder = out/'loci'/locus
                value = (folder/'result.nwk').read_text().strip().replace('\n','')+'\n'
                (trees/(locus+'.nwk')).write_text(value)
                combined.write(value)
                with (folder/'tips.tsv').open() as handle:
                    next(handle)
                    mapping.writelines(handle)
        write_tsv(work/'gene_trees.tsv',list(status[0]),status)
        single = cfg['copy_state']=='single'
        atomic_json(work/'support.json',dict(method=cfg['support'],replicates=cfg['ufboot_replicates'],
            scale=status[0]['support_scale'],collapse=False,minimum=min(row['support_min'] for row in status),
            recommendation='Consider wASTRAL for weak internal support after input review' if single else 'ASTRAL-Pro',
            wastral_flag=('-S' if cfg['support']=='ufboot' else '-L') if single else None))
        return dict(trees=len(listing),dataset=listing[0]['dataset_id'],copy_state=cfg['copy_state'],
                    route=cfg['route'],engine=cfg['engine'],selector=cfg['selector'])

    with runtime:
        runtime.preflight(out,needed)
        status=[]
        with ThreadPoolExecutor(max_workers=cfg['max_concurrent']) as pool:
            size = cfg['max_concurrent']*4
            for start in range(0,len(listing),size):
                check(not runtime.cancel.is_set(),'Cancelled')
                status.extend(pool.map(infer,enumerate(listing[start:start+size],start)))
        write_tsv(out/'status.tsv',list(status[0]),status)
        failed = [r for r in status if r['state']!='ok']
        check(not failed, f'{len(failed)} failed loci, see status.tsv and partial logs. No new summary.')
        check(not runtime.cancel.is_set(),'Cancelled')
        return stage(out/'published',signature,publish,args.resume)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config',type=Path,required=True)
    parser.add_argument('--output-dir',type=Path,required=True)
    parser.add_argument('--resume',action='store_true')
    parser.add_argument('--allow-local',action='store_true')
    try:
        print(json.dumps(run(parser.parse_args()),sort_keys=True))
        return 0
    except Exception as exc:
        print(f'ERROR: {exc}',file=sys.stderr)
        return 1


if __name__=='__main__':
    sys.exit(main())
