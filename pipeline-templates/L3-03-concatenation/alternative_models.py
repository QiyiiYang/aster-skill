"""Native partition selection adapters for the shared L3-03 model review."""
import re
from workflow_io import PipelineError

TOOLS = {'MF':('iqtree3','3.'),'MF+MERGE':('iqtree3','3.'),
         'MOOSE':('raxml-ng','2.'),'ModelTest-NG':('modeltest-ng','0.1.'),
         'PF2-greedy':('partitionfinder2','2.1.'),'PF2-rcluster':('partitionfinder2','2.1.')}
PF_KEYS = ['branchlengths','rcluster_percent','rcluster_max']


def require(ok,msg):
    if not ok:
        raise PipelineError(msg)


def native_parts(work,regions):
    with (work/'initial.part').open('w') as f:
        for key,region in regions.items():
            f.write(f'DNA, {key} = {region}\n')


def read_parts(path,regions):
    found = {}
    for line in path.read_text().splitlines():
        if not line.strip():
            continue
        model,comma,rest = line.partition(',')
        key,eq,coords = rest.partition('=')
        key = key.strip()
        require(comma and eq and key not in found and key in regions
                and ''.join(coords.split())==regions[key], 'Changed partition or coordinate: '+key)
        found[key] = model.strip()
    require(found.keys()==regions.keys(),'Incomplete partition table')
    return found


def common_model(value):
    parts = value.split('+')
    return '+'.join({'K80':'K2P','G':'G4'}.get(x,x) for x in parts)


def moose(work,cfg,regions,runtime):
    native_parts(work,regions)
    candidates = ','.join('K80' if x=='K2P' else x for x in cfg['models'])
    opts = ('criterion='+cfg['criterion'].lower()+'/substitution-models='+candidates+
            '/rhas='+','.join(cfg['rates'])+'/heuristics=off')
    runtime.launch([runtime.tool('raxml-ng'),'--moose','--msa','input.fa','--model','initial.part',
                    '--threads',str(cfg['resources']['cpus']),'--prefix','select','--seed',str(cfg['seed']),
                    '--moose-options',opts],work,'moose')
    found = read_parts(work/'select.raxml.moose.bestModel',regions)
    rows = []
    for i,(key,region) in enumerate(regions.items(),1):
        model = found[key]
        fields = model.split('+')
        base = common_model(fields.pop(0))
        freq = [x for x in fields if x in ('FE','FC','FO','F','FU','FQ')]
        rate = '+'.join({'G4m':'G','G4':'G','IU':'I'}.get(x,x) for x in fields if x not in freq) or 'E'
        require(len(freq)<=1 and base in cfg['models'] and rate in cfg['rates'],
                'Unexpected MOOSE model: '+model)
        rows.append(dict(block='b'+str(i),original=key,region=region,iq_model='',base=base,
                         rate=rate,raxml_model=model,nst='',mb_rates='',frequencies=','.join(freq)))
    return rows


def modeltest(work,cfg,regions,runtime):
    native_parts(work,regions)
    # ModelTest-NG takes the cross product of substitution schemes and frequency classes.
    schemes = [('JC','F81'),('K2P','HKY'),('SYM','GTR')]
    chosen = set(cfg['models'])
    active = [pair for pair in schemes if chosen.intersection(pair)]
    freqs = [i for i in (0,1) if any(pair[i] in chosen for pair in active)]
    require({pair[i] for pair in active for i in freqs}==chosen,
            'ModelTest-NG requires the same frequency classes for each substitution scheme')
    opts = ['-m',','.join(schemes_id for pair,schemes_id in zip(schemes,['JC','HKY','GTR']) if pair in active),
            '-f',''.join('fe'[i] for i in freqs)]
    classes = {'E':'u','I':'i','G':'g','I+G':'f'}
    rates = ''.join(c for k,c in classes.items() if k in cfg['rates'])
    runtime.launch([runtime.tool('modeltest-ng'),'-i','input.fa','-q','initial.part','-d','nt',
                    '-t','mp','-r',str(cfg['seed']),'-p',str(cfg['resources']['cpus']),
                    '-o','select','-h',rates,*opts],work,'modeltest')
    text = (work/'select.out').read_text()
    models = re.findall(r'(?im)^Best model according to '+cfg['criterion']+
                        r'[ \t]*\n-+\s+Model:\s*(\S+)',text)
    require(len(models)==len(regions),'Expected one ModelTest-NG winner per partition')
    if len(regions)>1:
        native = read_parts(work/('select.part.'+cfg['criterion'].lower()),regions)
        require([native[k] for k in regions]==models,'ModelTest-NG partition and score reports differ')
    return [(common_model(m),[key]) for m,key in zip(models,regions)]


def pf_report(text,cfg,regions):
    criterion = cfg['criterion'].lower()
    require(re.search(r'(?im)^Scheme\s+'+criterion+r'\s*:',text),'Missing requested PF2 criterion')
    count = re.search(r'(?im)^Number of subsets\s*:\s*(\d+)',text)
    winners = []
    for line in text.splitlines():
        columns = [v.strip() for v in line.split('|')]
        if len(columns)!=5 or not columns[0].isdigit():
            continue
        number,model,size,_,names = columns
        members = [x.strip() for x in names.split(',')]
        require(int(number)==len(winners)+1 and all(x in regions for x in members),'Invalid PF2 subset')
        total = 0
        for key in members:
            span,_,step = regions[key].partition('\\')
            start,end = map(int,span.split('-'))
            total += (end-start)//int(step or 1)+1
        require(total==int(size),'PF2 subset width differs')
        winners.append((common_model(model),members))
    require(count and len(winners)==int(count[1])>0,'Missing PF2 subset summary')
    return winners


def partitionfinder(work,cfg,regions,runtime,meta):
    require(cfg.get('branchlengths') in ('linked','unlinked'),'Confirm PF2 branchlengths')
    require(cfg['seed'] is None,'PF2 2.1.1 uses internal seeds, set seed to null')
    search = cfg['search'].split('-')[1]
    cmd = [runtime.tool('partitionfinder2'),'-p',str(cfg['resources']['cpus'])]
    if search=='rcluster':
        pct,limit = cfg.get('rcluster_percent'),cfg.get('rcluster_max')
        require(type(pct) in (int,float) and 0<pct<=100 and type(limit) is int and limit>0,
                'Specify PF2 rcluster_percent and rcluster_max')
        require(cfg['models']==['GTR'] and set(cfg['rates'])<={'G','I+G'},
                'PF2 rcluster uses its bundled RAxML. Choose GTR with G and/or I+G')
        cmd.extend(['--raxml','--rcluster-percent',str(pct),'--rcluster-max',str(limit)])
    else:
        require(not {'rcluster_percent','rcluster_max'}&cfg.keys(),'Unexpected rcluster parameters')
    candidates = [('K80' if b=='K2P' else b)+('' if r=='E' else '+'+r)
                  for b in cfg['models'] for r in cfg['rates']]
    # PF2 splits each row on whitespace and rejects PHYLIP's grouped bases.
    # Stream the reviewed, two-line FASTA one sample at a time.
    with (work/'input.fa').open('rb') as src, (work/'input.phy').open('wb') as dst:
        dst.write(f"{len(meta['samples'])} {meta['columns']}\n".encode('ascii'))
        for sample in meta['samples']:
            require(src.readline().rstrip()==b'>'+sample.encode('ascii'),'PF2 sample order mismatch')
            seq = src.readline().rstrip()
            require(len(seq)==meta['columns'],'PF2 matrix width mismatch')
            dst.write(sample.encode('ascii')+b' ')
            dst.write(seq)
            dst.write(b'\n')
        require(not src.read(1),'Unexpected PF2 matrix records')
    with (work/'partition_finder.cfg').open('w') as f:
        f.write('alignment = input.phy;\nbranchlengths = '+cfg['branchlengths']+';\n')
        f.write('models = '+', '.join(candidates)+';\nmodel_selection = '+cfg['criterion'].lower()+';\n')
        f.write('[data_blocks]\n')
        for key,region in regions.items():
            f.write(key+' = '+region+';\n')
        f.write('[schemes]\nsearch = '+search+';\n')
    runtime.launch(cmd+['.'],work,'partitionfinder')
    return pf_report((work/'analysis/best_scheme.txt').read_text(),cfg,regions)
