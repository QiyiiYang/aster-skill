"""Nucleotide searches and validated single-locus Newick outputs."""
import math
from pathlib import Path
import random
import re
import shutil

from Bio import Phylo
from workflow_io import PipelineError, atomic_json, sha256


def check(condition, message):
    if not condition:
        raise PipelineError(message)


def tree(path, labels, lengths=True):
    text = Path(path).read_text().strip()
    check(text.endswith(';') and text.count(';') == 1, f'Expected one complete Newick: {path}')
    t = Phylo.read(path, 'newick')
    tips = [c.name for c in t.get_terminals()]
    check(len(tips) == len(set(tips)) and set(tips) == set(labels), f'Wrong tips: {path}')
    for c in t.find_clades():
        check(len(c.clades) != 1, 'Unary tree node')
        if lengths and c is not t.root:
            check(c.branch_length is not None and math.isfinite(c.branch_length) and c.branch_length >= 0,
                  f'Invalid branch length: {path}')
    return t


def splits(t):
    full = {c.name for c in t.get_terminals()}
    out = set()
    for node in t.get_nonterminals():
        side = {c.name for c in node.get_terminals()}
        if min(len(side), len(full-side)) > 1:
            out.add(min(tuple(sorted(side)), tuple(sorted(full-side))))
    return out


def write_alignment(path, seqs, positions=None):
    with path.open('w') as handle:
        for label, seq in seqs.items():
            if positions is not None:
                seq = ''.join(seq[i] for i in positions)
            handle.write(f'>{label}\n{seq}\n')


def modeltest_report(text, criterion, engine='raxml-ng'):
    # The third-party recommendation is data only. Never execute a template command.
    blocks = re.split(r'(?im)^\s*Best model according to\s+', text)[1:]
    matches = [b for b in blocks if re.match(re.escape(criterion)+r'\b', b, re.I)]
    check(len(matches) == 1, f'Missing/ambiguous ModelTest-NG {criterion} section')
    found = re.search(r'(?im)^\s*Model\s*[:=]?\s+([A-Za-z0-9.+_-]+)\s*$', matches[0])
    check(found, 'Missing selected ModelTest-NG model')
    model = found[1]
    tool,flag = ('raxml-ng','--model') if engine=='raxml-ng' else ('iqtree[23]?','-m')
    cmds = re.findall(r'(?im)^[ \t]*(?:>[ \t]*)?(?:\S*/)?'+tool+r'\s+.*?'+flag+
                      r'[= ]+([a-zA-Z0-9.+_-]+)(?:\s|$)', matches[0])
    if cmds:
        check(len(set(cmds)) == 1 and re.fullmatch(r'[A-Za-z][A-Za-z0-9]*(?:\+[A-Za-z0-9]+)*',cmds[0])
              and cmds[0].upper() not in ('DNA','MFP','TEST','AUTO','MF'),
              f'Invalid or conflicting {engine} model recommendations')
        return model, cmds[0]
    check(re.fullmatch(r'(?:JC|K80|F81|HKY|TN93|SYM|GTR)(?:\+(?:I|G4?|F))*', model),
          f'No verified {engine} translation for {model}')
    return model, model


def iq_model(raxml, log=''):
    # Convert structure only. IQ-TREE re-estimates continuous parameters on the fixed tree.
    clean = re.sub(r'\{[^{}]+\}', '', raxml).split('+')
    names = {'JC':'JC','K80':'K2P','K2P':'K2P','F81':'F81','HKY':'HKY','TN93':'TN',
             'TN93ef':'TNe','SYM':'SYM','GTR':'GTR','K81':'K3P','K81uf':'K81u',
             'TPM1':'K3P','TPM1uf':'K81u','TVM':'TVM','TVMef':'TVMe'}
    for n in ('TPM2','TPM3'):
        names[n] = n
        names[n+'uf'] = n+'u'
    for n, target in [('TIM1','TIM'),('TIM2','TIM2'),('TIM3','TIM3')]:
        names[n] = target+'e'
        names[n+'uf'] = target
    check(clean[0] in names, f'No verified IQ-TREE model translation for {raxml}')
    values = [names[clean[0]]]
    for mod in clean[1:]:
        if mod == 'FU':
            modes = set(re.findall(r'Base frequencies\s*\(([^)]+)\)',log))
            check(modes in ({'ML'},{'empirical'},{'equal'}), 'Unknown origin of fitted +FU frequencies')
            values.append({'ML':'FO','empirical':'F','equal':'FQ'}[modes.pop()])
        elif mod in ('F','FC','FO','FE','I','IU'):
            values.append({'FC':'F','IU':'I','FE':'FQ'}.get(mod,mod))
        else:
            check(re.fullmatch(r'G\d+m?|R\d+',mod), f'Unsupported model modifier {mod}')
            values.append(mod.rstrip('m'))
    return '+'.join(values)


def search_count(log):
    counts = re.findall(r'Starting ML tree search with (\d+) distinct starting tree',log)
    runs = [int(x) for x in re.findall(r'ML tree search #(\d+),\s*logLikelihood:',log)]
    check(len(counts)==1 and runs and sorted(runs)==list(range(1,int(counts[0])+1)),
          'Missing or inconsistent RAxML-NG search counts')
    return len(runs)


def split_nodes(t):
    full = {node.name for node in t.get_terminals()}
    result = {}
    for node in t.get_nonterminals():
        if node is t.root:
            continue
        side = {x.name for x in node.get_terminals()}
        key = min(tuple(sorted(side)),tuple(sorted(full-side)))
        check(min(len(side),len(full-side))>1 and key not in result,
              'Expected an unrooted tree with one internal edge per split')
        result[key] = node
    return result


def annotate(inferred, supported, method):
    # Map by bipartition so the ML topology and all original branch lengths survive.
    original = split_nodes(inferred)
    annotations = split_nodes(supported)
    check(original and original.keys()==annotations.keys(), 'Support tree changed ML splits')
    upper = 100 if method=='ufboot' else 1
    values = []
    for key,node in annotations.items():
        value = node.confidence
        if method=='alrt' and value is None and node.name and re.fullmatch(r'/\d+(?:\.\d+)?',node.name):
            value = float(node.name[1:])
        check(value is not None and math.isfinite(value) and 0 <= value <= upper,
              f'Missing, ambiguous or out-of-range {method} support')
        original[key].name = None
        original[key].confidence = value
        values.append(value)
    return values


def add_support(work, seqs, meta, config, call, iq, best, model):
    inferred = tree(best,seqs)
    shutil.copyfile(best,work/'best.nwk')
    method = config['support']
    reps = config['ufboot_replicates']
    if method=='ufboot':
        if config['engine']=='iqtree3':
            boot = work/'ml.ufboot'
            supported = tree(best,seqs)
        else:
            # UFBoot needs an unconstrained IQ-TREE search. Project the replicate
            # bipartitions back onto the original RAxML-NG winner, never its replacement.
            call('iqtree3','support',*iq,'-t','best.nwk','-m',model,'-B',reps,'-wbt',
                 '--prefix','support_tree')
            boot = work/'support_tree.ufboot'
            call('iqtree3','project','-sup','best.nwk','-t',boot.name,'--prefix','mapped',
                 '-T',config['threads_per_locus'],'-seed',meta['seed'])
            supported = tree(work/'mapped.suptree',seqs)
        with boot.open() as handle:
            check(sum(line.count(';') for line in handle)==reps,'Incomplete UFBoot replicate file')
    else:
        call('iqtree3','support',*iq,'-te','best.nwk','-m',model,'-alrt','0','--prefix','support_tree')
        supported = tree(work/'support_tree.treefile',seqs)
    values = annotate(inferred,supported,method)
    dest = work/'result.nwk'
    Phylo.write(inferred,dest,'newick',format_branch_length='%1.17g',format_confidence='%1.12g')
    final = tree(dest,seqs)
    final_nodes = split_nodes(final)
    original = split_nodes(inferred)
    check(final_nodes.keys()==original.keys() and all(final_nodes[k].confidence==node.confidence
          for k,node in original.items()),'Support or split lost in serialization')
    meta.update(support=method,support_model=model,support_min=min(values),support_max=max(values),
                support_scale=100 if method=='ufboot' else 1,ufboot_replicates=reps,
                retained_splits=len(values),collapsed=0)
    atomic_json(work/'inference.json',meta)
    return meta


def guided_starts(work, seqs, call, threads, count):
    width = len(next(iter(seqs.values())))
    alignments = ['input.fa']
    for i in range(1,count):
        rng = random.Random(i)
        name = f'bs{i}.fa'
        write_alignment(work/name, seqs, [rng.randrange(width) for _ in range(width)])
        alignments.append(name)
    base = ['-s','0','-u','0','--chunk','1250','-t',threads]
    guide = []
    starts = []
    for phase in ('initial','guided'):
        for i, aln in enumerate(alignments):
            stem = f'{phase}{i}'
            dest = stem+'.nwk'
            opts = ['-r','1','--seed',1001+i] if phase == 'initial' else ['-r','0','-g','guide.nwk']
            call('caster-site', stem, *base, *opts, '-i',aln,'-o',dest)
            tree(work/dest,seqs,False)
            if phase == 'initial':
                guide.append((work/dest).read_text().strip())
            else:
                starts.append(dest)
        if phase == 'initial':
            (work/'guide.nwk').write_text('\n'.join(guide)+'\n')
    return starts


def search(work, seqs, config, runtime, seed):
    threads = config['threads_per_locus']
    selector, criterion = config['selector'], config['criterion']
    multi = config['route'] == 'caster_multi'
    write_alignment(work/'input.fa', seqs)
    if config.get('reference_hash'):
        check(sha256(work/'input.fa')==config['reference_hash'],'Reference locus alignment mismatch')

    def call(tool, stem, *args):
        runtime.launch([runtime.tool(tool),*args], work, stem)

    meta = dict(seed=seed,selector=selector,criterion=criterion,engine=config['engine'],
                route=config['route'],tips=len(seqs),columns=len(next(iter(seqs.values()))))
    iq = ['-s','input.fa','-st','DNA','-keep-ident','-T',threads,'-seed',seed]
    count = config['starts']
    starts = guided_starts(work,seqs,call,threads,count) if multi else [None]
    if multi:
        meta['unique_start_topologies'] = len({frozenset(splits(tree(work/p,seqs,False))) for p in starts})
    boot_opts = ['-B',config['ufboot_replicates'],'-wbt'] if config['support']=='ufboot' else []
    if selector == 'modeltest-ng':
        call('modeltest-ng','selector','-i','input.fa','-d','nt','-t','mp','-p',threads,'-o','mt')
        chosen, model = modeltest_report((work/'mt.out').read_text(),criterion,config['engine'])
        meta.update(selection=chosen,request_model=model)
    if selector == 'modelfinder':
        call('iqtree3','infer',*iq,*boot_opts,'-m','MFP','-merit',criterion,'--prefix','ml')
        report = (work/'ml.iqtree').read_text()
        found = re.search(r'(?im)^\s*Best-fit model according to '+re.escape(criterion)+r':\s*(\S+)',report)
        check(found, 'ModelFinder did not report the requested criterion')
        meta['model'] = found[1]
        best = work/'ml.treefile'
    elif config['engine']=='iqtree3':
        if re.match(r'^(?:TPM1|TPM[123]uf|K81uf|TN93ef|TIM[123](?:uf)?|TVMef)(?:\+|$)',model):
            model = iq_model(re.sub(r'\+G(?=\+|$)','+G4',model))
        call('iqtree3','infer',*iq,*boot_opts,'-m',model,'--prefix','ml')
        meta['model'] = model
        best = work/'ml.treefile'
    else:
        if selector == 'moose':
            opts = ['--model','DNA','--moose-options','criterion='+criterion.lower()]
        else:
            opts = ['--model',model]
        scores = []
        searches = 0
        for i, start in enumerate(starts):
            prefix = 'ml'+str(i)
            extra = ['--tree',start,'--brlen','scaled','--force'] if start else []
            if not multi and count!='auto':
                extra = ['--tree','rand{1}'+(',pars{'+str(count-1)+'}' if count>1 else '')]
            call('raxml-ng','infer'+str(i),'--search','--msa','input.fa',*opts,
                 '--prefix',prefix,'--threads',threads,'--seed',seed+i,*extra)
            tree(work/(prefix+'.raxml.bestTree'),seqs)
            log = (work/(prefix+'.raxml.log')).read_text()
            searches += search_count(log)
            values = re.findall(r'Final LogLikelihood:\s*([-+\d.eE,]+)',log)
            check(values, 'RAxML-NG log has no final likelihood')
            ll = float(values[-1].replace(',',''))
            check(math.isfinite(ll),'Non-finite likelihood')
            scores.append(ll)
        winner = max(range(len(scores)),key=scores.__getitem__)
        prefix = 'ml'+str(winner)+'.raxml.'
        best = work/(prefix+'bestTree')
        line = (work/(prefix+'bestModel')).read_text().strip()
        check(line and '\n' not in line, 'Expected a single fitted DNA model')
        fitted = line.split(',')[0].strip()
        model = re.sub(r'\{[^{}]+\}', '', fitted)
        check(re.fullmatch(r'[A-Za-z][A-Za-z0-9.+_-]*',model) and model != 'DNA', 'Invalid fitted model')
        meta.update(model=model,likelihoods=scores,best_index=winner)
        check(count=='auto' or count==searches,'Actual RAxML-NG search count differs from requested count')
        meta.update(ml_searches=searches)
        model = iq_model(fitted,(work/(prefix+'log')).read_text())
    if config['engine']=='iqtree3':
        model = meta['model']
        log = (work/'ml.log').read_text()
        nni = re.search(r'Do NNI search on (\d+) best initial trees',log)
        meta['iq_nni_candidates'] = int(nni[1]) if nni else None
    return add_support(work,seqs,meta,config,call,iq,best,model)
