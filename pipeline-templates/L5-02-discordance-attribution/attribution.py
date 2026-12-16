#!/usr/bin/env python3
"""Test discordance hypotheses and report evidence for expert review."""
import csv
import math
import json
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from l5_common import (adjust, check, integer, keys, main, note, number, parse, read_tsv,
                       resolve, table)
from l5_patterns import branch, screen
from l5_bpp import compare

R_SCRIPT = """
suppressPackageStartupMessages(library(MSCquartets))
args=commandArgs(trailingOnly=TRUE)
set.seed(as.integer(args[1]))
q=quartetTable(ape::read.tree("genes.nwk"))
# MSCquartets uses a one-hot taxon incidence matrix, followed by four counts.
nt=ncol(q)-4
labels=t(vapply(seq_len(nrow(q)),function(i) {
    taxa=colnames(q)[seq_len(nt)][q[i,seq_len(nt)]==1]
    stopifnot(length(taxa)==4)
    taxa
},character(4)))
colnames(labels)=paste0("t",1:4)
q=data.frame(labels,q[,nt+1:4,drop=FALSE],check.names=FALSE)
write.table(q,file="all_counts.tsv",quote=FALSE,sep="\\t",row.names=FALSE)
ids=which(rowSums(q[,5:7,drop=FALSE]) >= as.integer(args[2]))
stopifnot(length(ids)>0)
p=sapply(ids,function(i) {
  v=as.numeric(q[i,5:7])
  quartetTreeTest(v,model="T3",method="MLest",smallsample="bootstrap",
                  smallcounts="bootstrap",bootstraps=as.integer(args[3]))$p.value
})
out=data.frame(q[ids,,drop=FALSE],p=p,check.names=FALSE)
write.table(out,file="tested.tsv",quote=FALSE,sep="\\t",row.names=FALSE)
"""

JULIA = """
using SNaQ, PhyloNetworks, SparseArrays, LinearAlgebra
A=sparse([2.0 1;1 3])
@assert (cholesky(A)\\[3.,4.])≈ones(2)
net=snaq!(readnewick("reference.nwk"),readtableCF("cf.csv"),
          hmax=parse(Int,ARGS[1]),runs=parse(Int,ARGS[2]),seed=parse(Int,ARGS[3]),
          Nfail=parse(Int,ARGS[4]),filename="network")
@assert net.numtaxa==parse(Int,ARGS[5])
open("best.nwk","w") do io
    println(io,writenewick(net))
end
"""


def msc(a):
    o = a.opt
    keys(o,'genes seed min_decisive bootstraps correction')
    for k in ('seed','min_decisive','bootstraps'):
        check(integer(o[k],k)<2**31,'Outside R integer range')
    check(o['correction'] in ('BH','BY'),'Choose correction')
    ids,lines = a.genes(o['genes'])
    check(len(lines)>=o['min_decisive'],'Too few trees for the requested minimum')
    a.bind(['mscquartets'])

    def execute(w):
        (w/'genes.nwk').write_text('\n'.join(lines)+'\n')
        (w/'test.R').write_text(R_SCRIPT)
        a.run('mscquartets',['test.R',o['seed'],o['min_decisive'],o['bootstraps']],w)
        rows = read_tsv(w/'tested.tsv',['p','12|34','13|24','14|23'])
        cf = []
        for r in rows:
            names = list(r.values())[:4]
            check(len(set(names))==4 and set(names)<=a.names,'Quartet taxon mismatch')
            c = [int(r[k]) for k in ('12|34','13|24','14|23')]
            n = sum(c)
            check(min(c)>=0 and o['min_decisive']<=n<=len(lines),'Invalid quartet counts')
            r['p'] = float(r['p'])
            cf.append([*names,*[v/n for v in c],n])
        adjust(rows,o['correction'])
        table(w/'msc.tsv',rows)
        with (w/'cf.csv').open('w',newline='') as f:
            writer = csv.writer(f)
            writer.writerow(['t1','t2','t3','t4','CF12_34','CF13_24','CF14_23','ngenes'])
            writer.writerows(cf)
        return dict(model='T3',tested=len(rows),loci=len(ids),
                    limitation='Tests compatibility with a tree MSC across possible quartet resolutions')
    return execute


def network(a):
    o = a.opt
    keys(o,'cf msc_receipt_sha256 hmax runs seed nfail')
    path = a.file(o['cf'])
    if o['msc_receipt_sha256'] is not None:
        result = a.release(path.parent,o['msc_receipt_sha256'])
        check(path.name=='cf.csv' and result['method']=='mscquartets' and
              result['reference']==a.identity,'Mismatched MSCquartets result')
    else:
        check(not (path.parent/'complete.json').exists(),'Pin the MSCquartets receipt')
    check(type(o['hmax']) is int and o['hmax']>=0,'Specify nonnegative hmax')
    for k in ('seed','runs','nfail'):
        integer(o[k],k)
    seen = set()
    with path.open() as f:
        reader = csv.reader(f)
        check(next(reader,[])==['t1','t2','t3','t4','CF12_34','CF13_24','CF14_23','ngenes'],
              'Use the documented SNaQ concordance table')
        for r in reader:
            key = frozenset(r[:4])
            check(len(r)==8 and len(key)==4 and key not in seen,'Repeated or malformed quartet')
            seen.add(key)
            cf = list(map(float,r[4:7]))
            check(all(0<=v<=1 for v in cf) and abs(sum(cf)-1)<1e-5 and
                  number(float(r[7])), 'Invalid concordance factors')
    check(set().union(*seen)==a.names and len(a.names)>=5,'Need CF coverage for at least five reference tips')
    a.bind(['snaq'])

    def execute(w):
        (w/'cf.csv').write_bytes(path.read_bytes())
        (w/'fit.jl').write_text(JULIA)
        a.run('snaq',['fit.jl',o['hmax'],o['runs'],o['seed'],o['nfail'],len(a.names)],w)
        check((w/'best.nwk').read_text().strip().endswith(';') and
              (w/'network.out').stat().st_size,'Missing fitted network')
        return dict(quartets=len(seen),hmax=o['hmax'],network='best.nwk',
                    limitation='Compare replicated searches across reviewed hmax values')
    return execute


def quibl(a):
    o = a.opt
    keys(o,'genes steps likelihood_threshold gradient length_review')
    a.rooted()
    note(o['length_review'])
    integer(o['steps'],'steps')
    number(o['likelihood_threshold'])
    number(o['gradient'])
    ids,lines = a.genes(o['genes'],complete=True)
    for line in lines:
        tree = parse(line)
        check(all(n.branch_length is not None for n in tree.find_clades() if n!=tree.root),
              'QuIBL needs comparable branch lengths')
    a.bind(['quibl'])

    def execute(w):
        (w/'genes.nwk').write_text('\n'.join(lines)+'\n')
        (w/'quibl.ini').write_text(f"""[Input]
treefile: genes.nwk
numdistributions: 2
likelihoodthresh: {o['likelihood_threshold']}
numsteps: {o['steps']}
gradascentscalar: {o['gradient']}
totaloutgroup: {a.outgroup}
multiproc: True
maxcores: {a.cpus}
[Output]
OutputPath: quibl.csv
""")
        a.run('quibl',['quibl.ini'],w)
        with (w/'quibl.csv').open() as f:
            rows = list(csv.DictReader(f))
        check(len(rows)==3*math.comb(len(a.names)-1,3),'Incomplete triplet table')
        for r in rows:
            delta = float(r['BIC1Dist'])-float(r['BIC2Dist'])
            r['bic1_minus_bic2'] = delta if math.isfinite(delta) and int(r['count'])>0 else 'NA'
        table(w/'triplets.tsv',rows)
        return dict(loci=len(ids),rows=len(rows),limitation='A branch-length mixture is not a causal assignment')
    return execute


def error_review(a):
    o = a.opt
    keys(o,'genes assessment receipt_sha256 weak_below')
    check('release' in o['genes'],'Use paired L3-05 assessment and release')
    ids,lines = a.genes(o['genes'])
    path = resolve(o['assessment'],a.base)
    info = a.release(path,o['receipt_sha256'])
    handoff = json.loads((resolve(o['genes']['release'],a.base)/'handoff.json').read_text())
    check(info['review']==handoff['review'] and type(o['weak_below']) in (int,float)
          and 0<=o['weak_below']<=info['scale'],
          'Mismatched review or support threshold')
    data = read_tsv(path/'tree_metrics.tsv',['locus','support_mean','resolution','species'])
    metrics = {r['locus']:r for r in data}
    check(len(metrics)==len(data) and set(ids)<=metrics.keys(),'Assessment lacks unique locus metrics')
    a.bind([])

    def splits(tree, names):
        result = set()
        for clade in tree.get_nonterminals():
            x = {n.name for n in clade.get_terminals()} & names
            if min(len(x),len(names-x))>=2:
                result.add(frozenset(x if min(names) in x else names-x))
        return result

    def execute(w):
        rows = []
        for loc,line in zip(ids,lines):
            tree = parse(line)
            names = {x.name for x in tree.get_terminals()}
            ref = splits(a.tree,names)
            gene = splits(tree,names)
            discord = {x for x in gene if any(x-y and y-x and names-(x|y) for y in ref)}
            r = metrics[loc]
            check(int(r['species'])==len(names),'Assessment taxon count differs')
            weak = '' if not r['support_mean'] else int(float(r['support_mean'])<o['weak_below'])
            rows.append(dict(locus=loc,occupancy=len(names)/len(a.names),resolution=r['resolution'],
                support_mean=r['support_mean'],weak_mean=weak,splits=len(gene),
                shared=len(ref & gene),conflicting=len(discord),unresolved=len(gene-ref-discord)))
        table(w/'sensitivity.tsv',rows)
        return dict(loci=len(ids),support_scale=info['scale'],support_method=info['support_method'],
                    limitation='Review low support, occupancy, model fit and orthology jointly. No loci removed.')
    return execute


METHODS = {'dstar':screen,'dstar-branch':branch,'dstar-bpp':compare,'mscquartets':msc,
           'snaq':network,'quibl':quibl,'gene-error':error_review}

if __name__=='__main__':
    raise SystemExit(main('L5-02',METHODS,__file__))
