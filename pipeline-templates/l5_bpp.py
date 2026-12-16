"""Reviewed Dstar candidates to BPP MSci networks and power-posterior comparisons."""
import csv
import math
import re
from statistics import mean

from l5_common import check, integer, keys, label, note, parse, read_tsv, resolve, table, tips

# Fixed-topology controls only. Construct file and output names in each job directory.
def parameters(o):
    p = o['parameters']
    keys(p,'theta tau phi burnin sampfreq nsample seeds points cleandata')
    for k in ('theta','tau','phi'):
        v = p[k]
        check(isinstance(v,list) and len(v)==2 and all(type(x) in (int,float)
              and 0<x<math.inf for x in v), 'Supply positive prior parameters')
    for k in ('burnin','sampfreq','nsample','points'):
        integer(p[k],k)
    check(p['points'] in (4,8,16,32,64,128) and type(p['cleandata']) is bool,'Review quadrature and cleaning')
    seeds = p['seeds']
    check(isinstance(seeds,list) and len(set(seeds))==len(seeds)>=2
          and all(integer(x,'seed')<2**31 for x in seeds),'Supply distinct independent chain seeds')
    return p


def control(p,seed,network,species,counts,nloci):
    return f"""seed = {seed}
seqfile = ../../../data.phy
Imapfile = ../../../mapping.txt
jobname = fit
species&tree = {len(species)} {' '.join(species)}
  {' '.join(map(str,counts))}
  {network}
usedata = 1
nloci = {nloci}
cleandata = {int(p['cleandata'])}
thetaprior = gamma {p['theta'][0]} {p['theta'][1]}
tauprior = gamma {p['tau'][0]} {p['tau'][1]}
phiprior = {p['phi'][0]} {p['phi'][1]}
finetune = 1
print = 1 0 0 0
burnin = {p['burnin']}
sampfreq = {p['sampfreq']}
nsample = {p['nsample']}
"""


def compare(a):
    o = a.opt
    keys(o,'screen receipt_sha256 candidate decision models loci imap parameters')
    root = resolve(o['screen'],a.base)
    result = a.release(root,o['receipt_sha256'])
    check(result['method']=='dstar' and result['module'] in ('L5-01','L5-02')
          and result['reference']==a.identity,'Mismatched Dstar screen')
    candidates = read_tsv(root/'quartets.tsv',['id','P1','P2','P3','Po','dstar'])
    selected = [r for r in candidates if r['id']==o['candidate']]
    check(len(selected)==1,'Candidate absent from Dstar screen')
    note(o['decision'])
    a.rooted()
    p = parameters(o)
    mapping = read_tsv(a.file(o['imap']),['sample','species'])
    sample = {label(r['sample']):label(r['species']) for r in mapping}
    check(len(sample)==len(mapping) and set(sample.values())==a.names,'BPP mapping mismatch')
    species = sorted(a.names)
    counts = [list(sample.values()).count(k) for k in species]
    loci = a.file(o['loci'])
    nloci = 0
    with loci.open() as f:
        for line in f:
            if not line.strip():
                continue
            n,width = map(int,line.split())
            check(1<n<=len(sample) and width>0,'Invalid BPP locus header')
            seen = set()
            for _ in range(n):
                tip,seq = f.readline().split()
                seqid = tip.split('^')[-1]
                check(tip.count('^')==1 and seqid in sample and seqid not in seen and
                      len(seq)==width and re.fullmatch('[ACGTRYSWKMBDHVN?-]+',seq.upper()),
                      'Expected sequential BPP DNA loci with unique ^sample tags')
                seen.add(seqid)
            nloci += 1
    check(nloci>0,'Require independent BPP loci')
    models = o['models']
    check(isinstance(models,dict) and len(models)>=2 and models.get('null')==[],
          'Provide a null tree and one or more explicit MSci alternatives')
    check(len({tuple(v) for v in models.values()})==len(models),'Duplicate models')
    def topology(node):
        if node.is_terminal():
            return node.name
        return '('+','.join(topology(x) for x in node.clades)+')'+(node.name or '')
    tree = topology(a.tree.root)+';'
    check(re.fullmatch(r'[A-Za-z0-9_,().;-]+',tree) and tips(parse(tree))==set(species),
          'Supply a clean labelled topology without lengths or annotations for BPP')
    for name,events in models.items():
        label(name)
        check(isinstance(events,list) and all(re.fullmatch(
            r'(?:hybridization|bidirection) [A-Za-z0-9_., =-]+',line) for line in events),
            'Use one BPP hybridization or bidirection directive per event')
    a.bind(['bpp'])

    def execute(w):
        (w/'mapping.txt').write_text(''.join(f'{k} {v}\n' for k,v in sample.items()))
        # A single private input copy is shared by the isolated quadrature directories.
        import shutil
        shutil.copyfile(loci,w/'data.phy')
        points,chains,summary = [],[],[]
        for name,events in models.items():
            model = w/('model-'+name)
            model.mkdir()
            network = tree
            if events:
                (model/'msci.txt').write_text('tree '+tree+'\n'+'\n'.join(events)+'\n')
                a.run('bpp',['--msci-create','msci.txt'],model,'create')
                text = (model/'create.log').read_text()
                match = re.search(r'Newick tree:\s*([^;\n]+;)',text)
                check(match and 'phi' in match[1], 'BPP did not produce an MSci model')
                network = match[1]
            (model/'network.nwk').write_text(network+'\n')
            estimates = []
            for seed in p['seeds']:
                chain = model/str(seed)
                chain.mkdir()
                (chain/'model.ctl').write_text(control(p,seed,network,species,counts,nloci))
                a.run('bpp',['--bfdriver','model.ctl','--points',p['points']],chain,'quadrature')
                with (chain/'model.ctl.betaweights.csv').open() as f:
                    grid = list(csv.DictReader(f))
                check(len(grid)==p['points'] and abs(sum(float(x['weight']) for x in grid)-2)<0.0002,
                      'Invalid Gauss-Legendre weights')
                total,previous = 0.,0.
                for i,r in enumerate(grid,1):
                    beta,weight = float(r['beta']),float(r['weight'])
                    check(previous<beta<1 and weight>0,'Invalid integration grid')
                    previous = beta
                    folder = chain/f'point{i}'
                    folder.mkdir()
                    ctl = chain/f'model.ctl.{i}'
                    shutil.copyfile(ctl,folder/'power.ctl')
                    a.run('bpp',['--cfile','power.ctl'],folder)
                    match = re.search(r'BFbeta\s*=\s*(\S+)\s+E_b\(lnf\(X\)\)\s*=\s*(\S+)',
                                      (folder/'fit.txt').read_text())
                    check(match and abs(float(match[1])-beta)<1e-6 and math.isfinite(float(match[2])),
                          'Power posterior missing or beta mismatch')
                    with (folder/'fit.mcmc.txt').open() as f:
                        check(sum(bool(line.strip()) for line in f)==p['nsample']+1,'Truncated MCMC chain')
                    value = float(match[2])
                    total += weight*value/2
                    points.append(dict(model=name,seed=seed,beta=beta,weight=weight,expected_logL=value))
                estimates.append(total)
                chains.append(dict(model=name,seed=seed,log_marginal=total))
            summary.append(dict(model=name,mean_log_marginal=mean(estimates),
                                replicate_range=max(estimates)-min(estimates)))
        baseline = next(x['mean_log_marginal'] for x in summary if x['model']=='null')
        for r in summary:
            r['log_bf_vs_null'] = r['mean_log_marginal']-baseline
        table(w/'power.tsv',points)
        table(w/'chains.tsv',chains)
        table(w/'comparisons.tsv',summary)
        return dict(candidate=selected[0],loci=nloci,models=len(models),convergence='manual_review_required',
                    limitation='Provisional log Bayes factors. Check mixing and prior sensitivity before model selection.')
    return execute
