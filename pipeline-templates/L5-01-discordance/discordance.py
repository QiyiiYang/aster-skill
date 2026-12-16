#!/usr/bin/env python3
"""Describe discordance without assigning a biological cause."""
import csv
import math
from pathlib import Path
import re
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from l5_common import (ASTRAL, check, fasta, integer, keys, label, main, note, parse,
                       positions, sequences, table, tips)
from l5_patterns import screen


def annotations(a):
    keys(a.opt,'')
    check(a.source in ASTRAL and all(re.search(fr'\bq{i}=',a.ref.read_text())
          for i in range(1,4)), 'Phytop requires q1/q2/q3 ASTRAL annotations')
    a.bind(['phytop'])

    def execute(w):
        a.run('phytop',['reference.nwk'],w)
        with (w/'reference.nwk.info.tsv').open() as f:
            rows = list(csv.DictReader(f,delimiter='\t'))
        check(rows and (w/'reference.nwk.pdf').read_bytes().startswith(b'%PDF'),'Missing Phytop output')
        for row in rows:
            q = [float(row[x]) for x in ('q1','q2','q3')]
            check(all(0<=v<=1 for v in q) and abs(sum(q)-1)<0.001,'Invalid quartet frequencies')
        return dict(nodes=len(rows),role='descriptive_only')
    return execute


def genes(a):
    o,m = a.opt,a.method
    opt = {'phyparts':'genes rooting_review','iqtree-concordance':'genes','densitree':'genes',
           'twisst':'genes coordinates groups','phlag':'genes coordinates edges iterations increment replicates'}
    keys(o,opt[m])
    ids,lines = a.genes(o['genes'],complete=m in ('phlag','twisst','densitree'))
    if m=='phyparts':
        a.rooted()
        note(o['rooting_review'])
        for s in lines:
            t = parse(s)
            check(len(t.root.clades)==2 and any(x.name==a.outgroup and x.is_terminal()
                  for x in t.root.clades),'Root PhyParts trees on the reference outgroup')
    if m in ('twisst','phlag'):
        coords = positions(a.file(o['coordinates']))
        check(ids==[r['locus'] for r in coords],'Coordinate order differs from tree order')
    if m=='twisst':
        groups = o['groups']
        check(isinstance(groups,dict) and len(groups)>=4 and
              all(label(k) and isinstance(v,list) and v for k,v in groups.items()),'Need four or more groups')
        flat = [x for group in groups.values() for x in group]
        check(set(flat)==a.names and len(flat)==len(a.names),'Every taxon must belong to one group')
    if m=='phlag':
        edges = [t.name for t in a.tree.get_nonterminals() if t.name and t!=a.tree.root]
        check(len(lines)>=2 and len(set(edges))==len(edges),'PHLAG needs multiple trees and unique edge labels')
        check(isinstance(o['edges'],list) and o['edges'] and set(o['edges'])<=set(edges)
              and len(set(o['edges']))==len(o['edges']), 'Select unique labelled internal branches')
        for e in o['edges']:
            label(e)
        for k in ('iterations','increment','replicates'):
            integer(o[k],k)
        check(len(set(r['reference_sequence'] for r in coords))==1,
              'Run PHLAG separately for each chromosome')
    alias = 'iqtree3' if m=='iqtree-concordance' else m
    a.bind([alias,'java'] if m in ('phyparts','densitree') else [alias])

    def execute(w):
        (w/'trees').mkdir()
        p = 'trees/genes.nwk'
        (w/p).write_text('\n'.join(lines)+'\n')
        index = [dict(locus=x,tree_index=i+1) for i,x in enumerate(ids)]
        if m in ('twisst','phlag'):
            for r,c in zip(index,coords):
                r.update({k:c[k] for k in ('reference_sequence','start0','end0')})
        if m=='iqtree-concordance':
            a.run(alias,['-t','reference.nwk','--gcf',p,'-T',a.cpus,'--prefix','gcf'],w)
            with (w/'gcf.cf.stat').open() as f:
                rows = list(csv.DictReader((x for x in f if not x.startswith('#')),delimiter='\t'))
            check(rows and any(float(r['gN'])>0 and all(0<=float(r[k])<=100
                  for k in ('gCF','gDF1','gDF2','gDFP')) for r in rows if r['gN']!='NA'),
                  'No decisive concordance result')
            table(w/'concordance.tsv',rows)
        elif m=='phyparts':
            a.run(alias,['-a','1','-d','trees','-m','reference.nwk','-o','conflict'],w)
            check((w/'conflict.hist').stat().st_size and (w/'conflict.node.key').stat().st_size,
                  'Missing conflict histogram')
            check(tips(parse((w/'conflict.concon.tre').read_text().splitlines()[0]))==a.names,
                  'Unexpected mapped taxa')
        elif m=='twisst':
            args = ['-t',p,'-w','weights.tsv','--method','complete']
            for k,v in groups.items():
                args.extend(['-g',k,','.join(v)])
            a.run(alias,args,w)
            with (w/'weights.tsv').open() as f:
                rows = list(csv.DictReader((x for x in f if not x.startswith('#')),delimiter='\t'))
            check(len(rows)==len(index),'Incomplete topology weights')
            for row,weights in zip(index,rows):
                values = {k:float(v) for k,v in weights.items()}
                total = sum(values.values())
                check(math.isfinite(total) and total>0 and min(values.values())>=0,'Invalid weights')
                row.update({k:v/total for k,v in values.items()})
        elif m=='phlag':
            a.run(alias,['-s','reference.nwk','-g',p,'-e',*o['edges'],'-L',o['iterations'],
                         '-l',o['increment'],'--n-replicates',o['replicates'],'-o','phlag.txt'],w)
            states,prob = [x.split(',') for x in (w/'phlag.txt').read_text().splitlines()
                           if x and not x.startswith('#')]
            check(len(states)==len(prob)==len(index),'Incomplete PHLAG output')
            for row,s,v in zip(index,states,prob):
                check(s in ('0','1') and 0<=float(v)<=1,'Undefined PHLAG output. Review focal-edge information and model fit.')
                row.update(state=s,probability=v)
        else:
            # Do not start an interactive Java process inside a batch allocation.
            import shlex
            (w/'open.sh').write_text('#!/bin/bash\ncd "$(dirname "$0")" || exit 1\nexec '+
                                     shlex.quote(a.tools[alias])+' '+p+'\n')
        table(w/'loci.tsv',index)
        return dict(loci=len(ids),visualization='manual' if m=='densitree' else None)
    return execute


def site_cf(a):
    o = a.opt
    keys(o,'alignment site_review quartets seed')
    note(o['site_review'])
    data = sequences(a.file(o['alignment']))
    check(set(data)==a.names,'sCF needs one sequence per reference tip')
    integer(o['quartets'],'quartets')
    integer(o['seed'],'seed')
    a.bind(['iqtree3'])

    def execute(w):
        fasta(w/'sites.fa',data)
        a.run('iqtree3',['-t','reference.nwk','-s','sites.fa','--scf',o['quartets'],
              '--seed',o['seed'],'-T',a.cpus,'--prefix','scf'],w)
        with (w/'scf.cf.stat').open() as f:
            rows = list(csv.DictReader((x for x in f if not x.startswith('#')),delimiter='\t'))
        check(any(float(r['sN'])>0 and all(0<=float(r[k])<=100 for k in ('sCF','sDF1','sDF2'))
                  for r in rows if r['sN']!='NA'),'No decisive site concordance result')
        table(w/'concordance.tsv',rows)
        return dict(rows=len(rows),statistic='sCF')
    return execute


def alignment(a):
    o = a.opt
    caster = a.method=='caster'
    keys(o,'alignment site_review loci seed chunk' if caster else 'alignment site_review reps model')
    note(o['site_review'])
    data = sequences(a.file(o['alignment']))
    check(set(data)==a.names,'Alignment and reference differ')
    n = len(next(iter(data.values())))
    if caster:
        rows = positions(a.file(o['loci']),matrix=True)
        check(int(rows[-1]['end1'])==n,'Matrix and locus coordinates differ')
        integer(o['seed'],'seed')
        integer(o['chunk'],'chunk')
        a.bind(['caster-site'])
    else:
        integer(o['reps'],'reps')
        check(re.fullmatch(r'[A-Za-z0-9+.{}_-]+',o['model']),'Invalid nucleotide model')
        a.bind(['quartetsampling','raxml-ng'])

    def execute(w):
        if not caster:
            (w/'matrix.phy').write_text(f'{len(data)} {n}\n'+''.join(f'{k} {v}\n' for k,v in data.items()))
            (w/'qs').mkdir()
            a.run('quartetsampling',['--tree','reference.nwk','--align','matrix.phy','--reps',o['reps'],
                '--threads',a.cpus,'--engine','raxml-ng','--engine-exec',a.tools['raxml-ng'],
                '--engine-model',o['model'],'--results-dir',w/'qs','--result-prefix','qs'],w)
            with (w/'qs/qs.node.scores.csv').open() as f:
                scores = [r for r in csv.DictReader(f) if r['node_label'] not in a.names]
            check(scores and (w/'qs/qs.labeled.tre').stat().st_size and
                  all(0<float(r['num_replicates'])<=o['reps'] and
                      (r['qc']=='NA' or -1<=float(r['qc'])<=1) for r in scores),
                  'Invalid Quartet Sampling results')
            return dict(nodes=len(scores))
        summary = []
        for i,r in enumerate(rows):
            w2 = w/f'window{i+1}'
            w2.mkdir()
            fasta(w2/'window.fa',{k:v[int(r['start1'])-1:int(r['end1'])] for k,v in data.items()})
            a.run('caster-site',['-C','-c',w/'reference.nwk','-i','window.fa','-o','score.nwk',
                  '-t',a.cpus,'-u',2,'--seed',o['seed'],'--chunk',o['chunk']],w2)
            tree = parse((w2/'score.nwk').read_text().strip())
            check(tips(tree)==a.names,'CASTER changed tips')
            def splits(t):
                return {frozenset((x,frozenset(a.names-x))) for n in t.get_nonterminals()
                        if 1<len(x:=frozenset(y.name for y in n.get_terminals()))<len(a.names)-1}
            check(splits(tree)==splits(a.tree),'CASTER changed the reference topology')
            count = len(summary)
            for node in tree.get_nonterminals():
                fields = dict(re.findall(r'\b([qs][123])=([^;\]]+)',node.name or node.comment or ''))
                if not fields:
                    continue
                values = {k:float(fields[k]) for k in ('q1','q2','q3','s1','s2','s3')}
                check(all(math.isfinite(v) for v in values.values()),'Nonfinite CASTER score')
                summary.append({**{k:r[k] for k in ('locus','reference_sequence','start0','end0')},
                    'clade':','.join(sorted(x.name for x in node.get_terminals())),**values})
            check(len(summary)>count,'Missing detailed CASTER scores')
        table(w/'scores.tsv',summary)
        return dict(windows=len(rows))
    return execute


METHODS = {'iqtree-scf':site_cf,'dstar':screen,'caster':alignment,'quartetsampling':alignment,'phytop':annotations,
           **dict.fromkeys(['phyparts','iqtree-concordance','twisst','densitree','phlag'],genes)}

if __name__=='__main__':
    raise SystemExit(main('L5-01',METHODS,__file__))
