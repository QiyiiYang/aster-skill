"""Auditable partition model selection on a reviewed L3-03 nucleotide matrix."""
import re
import shutil

import alternative_models as alt
from workflow_io import PipelineError, read_tsv, write_tsv, sha256
from wga_runtime import Runtime, integer, resolve

BASES = {'JC':1,'F81':1,'K2P':2,'HKY':2,'SYM':6,'GTR':6}
FREE = {'F81','HKY','GTR'}
RATES = {'E':'equal','I':'propinv','G':'gamma','I+G':'invgamma'}
SOURCE = 'matrix_dir receipt_sha256 seed runtime_file tool_versions version_probes'.split()
MODEL_FIELDS = SOURCE+'search criterion models rates'.split()
SELECTION = ['selection_dir','selection_sha256']


def check(ok,msg):
    if not ok:
        raise PipelineError(msg)


def engine(cfg,base,inputs,name,series):
    check(set(cfg['tool_versions'])=={name} and cfg['tool_versions'][name].startswith(series),
          'Pin the expected version of '+name)
    if name!='partitionfinder2':
        check(integer(cfg['seed'],'seed')<2147483647,'Invalid seed')
    runtime = Runtime(resolve(cfg['runtime_file'],base),cfg['tool_versions'],cfg['version_probes'],
                      cfg['resources']['timeout_seconds'])
    inputs.extend(runtime.track())
    return runtime


def initial(folder,meta):
    if not meta['partitions']:
        return {'whole':'1-'+str(meta['columns'])}
    rows = read_tsv(folder/'partitions.tsv',['name','start1','end1','step'])
    check(len(rows)==meta['partitions'],'Inconsistent partition count')
    return {r['name']:r['start1']+'-'+r['end1']+('\\3' if r['step']=='3' else '') for r in rows}


def nexus(path,regions,models=None):
    with path.open('w') as f:
        f.write('#NEXUS\nbegin sets;\n')
        for name,region in regions.items():
            f.write('  charset '+name+' = '+region+';\n')
        if models:
            f.write('  charpartition selected = '+',\n    '.join(
                r['iq_model']+': '+r['block'] for r in models)+';\n')
        f.write('end;\n')


def translate(model):
    fields = model.split('+')
    base = fields.pop(0)
    check(base in BASES,'Unsupported base model: '+model)
    if base in FREE and fields[:1]==['F']:
        fields.pop(0)
    rates = {'': 'E','I':'I','G4':'G','I+G4':'I+G'}.get('+'.join(fields))
    check(rates,'Unsupported model modifier: '+model)
    rx = ('K80' if base=='K2P' else base)+('+FC' if base in FREE else '')
    return dict(iq_model=model,base=base,rate=rates,raxml_model='+'.join([rx]+fields),
                nst=BASES[base],mb_rates=RATES[rates],frequencies='unequal' if base in FREE else 'equal')


def parse(text,cfg,regions):
    lines = re.findall(r'(?im)^\s*Best-fit model according to '+re.escape(cfg['criterion'])+
                       r':\s*([^\r\n]+)',text)
    check(len(lines)==1,'Expected exactly one best-fit model report for the requested criterion')
    groups = []
    for entry in lines[0].split(','):
        model,sep,group = entry.strip().partition(':')
        members = group.strip().split('+') if sep else ['whole']
        groups.append((model.strip(),members))
    return validate(groups,cfg,regions)


def validate(groups,cfg,regions):
    rows,used = [],[]
    for i,(model,members) in enumerate(groups,1):
        check(members and all(x in regions for x in members),'Unexpected partition')
        check(cfg['search'] in ('MF+MERGE','PF2-greedy','PF2-rcluster') or len(members)==1,
              'Unexpected partition merge')
        used.extend(members)
        info = translate(model.strip())
        check(info['base'] in cfg['models'] and info['rate'] in cfg['rates'],'Model outside approved set')
        rows.append(dict(block='b'+str(i),original='+'.join(members),
                         region=' '.join(regions[m] for m in members),**info))
    check(sorted(used)==sorted(regions),'Missing or repeated input partition')
    return rows


def select(work,cfg,folder,meta,runtime):
    check(cfg['search'] in alt.TOOLS and cfg['criterion'] in ('AIC','AICc','BIC'),
          'Choose selection method and information criterion')
    search = cfg['search']
    if not search.startswith('PF2-'):
        check(not set(alt.PF_KEYS)&cfg.keys(),'Only PF2 uses branchlengths and clustering settings')
    if search in ('MF+MERGE','PF2-rcluster'):
        check(meta['partitions']>1,'Merging needs at least two partitions')
    for key,allowed in [('models',BASES),('rates',RATES)]:
        values = cfg[key]
        check(isinstance(values,list) and values and set(values)<=allowed.keys() and
              len(set(values))==len(values),'Invalid or duplicate candidate '+key)
    regions = initial(folder,meta)
    shutil.copyfile(folder/'supermatrix.fasta',work/'input.fa')
    check(sha256(work/'input.fa')==meta['matrix_sha256'],'Changed matrix')
    with runtime:
        runtime.preflight(work,[alt.TOOLS[search][0]])
        if search=='MOOSE':
            rows = alt.moose(work,cfg,regions,runtime)
        elif search=='ModelTest-NG':
            rows = validate(alt.modeltest(work,cfg,regions,runtime),cfg,regions)
        elif search.startswith('PF2-'):
            rows = validate(alt.partitionfinder(work,cfg,regions,runtime,meta),cfg,regions)
        else:
            cmd = [runtime.tool('iqtree3'),'-s','input.fa','-m',search,'--prefix','select',
                   '--merit',cfg['criterion'],'--mset',','.join(cfg['models']),'--mrate',','.join(cfg['rates']),
                   '-T',str(cfg['resources']['cpus']),'--seed',str(cfg['seed'])]
            if meta['partitions']:
                shutil.copyfile(folder/'partitions.nex',work/'initial.nex')
                cmd.extend(['-p','initial.nex'])
            runtime.launch(cmd,work,'modelfinder')
            rows = parse((work/'select.iqtree').read_text(),cfg,regions)
    write_tsv(work/'models.tsv',list(rows[0]),rows)
    if search!='MOOSE':
        nexus(work/'selected.nex',{r['block']:r['region'] for r in rows},rows)
    with (work/'selected.raxml').open('w') as f:
        for r in rows:
            f.write(r['raxml_model']+', '+r['block']+' = '+r['region'].replace(' ',',')+'\n')
    return dict(status='models_pending_review',matrix_receipt=cfg['receipt_sha256'],
                matrix_sha256=meta['matrix_sha256'],dataset=meta['dataset'],initial=len(regions),
                blocks=len(rows),criterion=cfg['criterion'],search=cfg['search'])


def reviewed(cfg,base,out,inputs,upstream,meta):
    root,result = upstream(cfg['selection_dir'],base,out,inputs)
    check(result['status']=='models_pending_review' and result['matrix_receipt']==cfg['receipt_sha256']
          and result['matrix_sha256']==meta['matrix_sha256']
          and cfg['selection_sha256']==sha256(root/'complete.json'),
          'Review the matching partition models and matrix receipts first')
    if result['search']=='MOOSE':
        check(cfg.get('engine')=='raxml-ng','MOOSE models require RAxML-NG inference')
    return root
