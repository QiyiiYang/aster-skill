"""MrBayes 3.2 nucleotide inference with explicit partition priors and review-only summaries."""
import csv
import io
import math
import re

from Bio import Phylo, SeqIO

from partition_models import SOURCE, SELECTION, check
from wga_runtime import integer
from workflow_io import atomic_json, read_tsv, sha256, write_tsv

FIELDS = SOURCE+SELECTION+('runs chains generations sample_every diagnose_every burnin_fraction '
                         'temperature swap_seed unequal_frequencies partition_rates priors').split()


def settings(cfg,blocks):
    for key in ('runs','chains','generations','sample_every','diagnose_every','swap_seed'):
        integer(cfg[key],key)
    check(cfg['runs']>=2 and cfg['chains']>=2,'Require at least two independent runs and two chains per run')
    check(cfg['swap_seed']!=cfg['seed'] and cfg['swap_seed']<2147483647,'Distinct swap seed required')
    n,s,d = (cfg[k] for k in ('generations','sample_every','diagnose_every'))
    check(n<2147483647 and n%d==0 and d%s==0 and n//s>=10 and n//d>=2,
          'Require complete sampling and diagnostic intervals')
    for key in ('temperature','burnin_fraction'):
        check(type(cfg[key]) in (int,float) and 0<cfg[key]<1,'Expected a fraction for '+key)
    check((n//s)*(1-cfg['burnin_fraction'])>=2,'Insufficient retained samples')
    check(cfg['priors']=='mrbayes_defaults' and cfg['unequal_frequencies'] in ('empirical','dirichlet'),
          'Confirm native priors and unequal base frequency treatment')
    check(cfg['partition_rates'] in ('fixed','variable') and
          (blocks>1 or cfg['partition_rates']=='fixed'),'Single block requires fixed relative rate')


def nexus(work,cfg,folder,meta,rows):
    aliases = {f't{i:07d}':sample for i,sample in enumerate(meta['samples'],1)}
    write_tsv(work/'taxa.tsv',['alias','sample'],(dict(alias=a,sample=s) for a,s in aliases.items()))
    with (work/'analysis.nex').open('w') as f:
        f.write('#NEXUS\nbegin data;\n')
        f.write(f"dimensions ntax={len(aliases)} nchar={meta['columns']};\n")
        f.write('format datatype=dna missing=? gap=-;\nmatrix\n')
        with (folder/'supermatrix.fasta').open() as src:
            for (alias,sample),rec in zip(aliases.items(),SeqIO.parse(src,'fasta'),strict=True):
                check(rec.id==sample and len(rec.seq)==meta['columns'],'Matrix labels or width changed')
                f.write(alias+' '+str(rec.seq)+'\n')
        f.write(';\nend;\nbegin mrbayes;\n')
        f.write('set autoclose=yes nowarn=yes usebeagle=no seed={seed} swapseed={swap_seed};\n'.format(**cfg))
        if len(rows)>1:
            for r in rows:
                f.write('charset '+r['block']+' = '+r['region']+';\n')
            f.write('partition selected='+str(len(rows))+':'+','.join(r['block'] for r in rows)+';\n')
            f.write('set partition=selected;\n')
            f.write('unlink statefreq=(all) revmat=(all) tratio=(all) shape=(all) pinvar=(all);\n')
            f.write('prset applyto=(all) ratepr='+cfg['partition_rates']+';\n')
        for i,r in enumerate(rows,1):
            scope = f' applyto=({i})' if len(rows)>1 else ''
            freq = 'fixed(equal)' if r['frequencies']=='equal' else (
                'fixed(empirical)' if cfg['unequal_frequencies']=='empirical' else 'dirichlet(1,1,1,1)')
            f.write('lset'+scope+' nst='+r['nst']+' rates='+r['mb_rates']+' ngammacat=4;\n')
            f.write('prset'+scope+' statefreqpr='+freq+';\n')
        burn = ' relburnin=yes burninfrac='+str(cfg['burnin_fraction'])
        f.write(('mcmcp filename=posterior nruns={runs} nchains={chains} ngen={generations} '
                 'samplefreq={sample_every} printfreq={diagnose_every} diagnfreq={diagnose_every} '
                 'temp={temperature} stoprule=no').format(**cfg)+burn+';\nmcmc;\n')
        f.write('sump filename=posterior'+burn+';\n')
        f.write('sumt filename=posterior contype=halfcompat'+burn+';\nend;\n')
    return aliases


def traces(work,cfg):
    interval = cfg['sample_every']
    expected = cfg['generations']//interval+1
    for i in range(1,cfg['runs']+1):
        for ext in ('p','t'):
            count = 0
            with (work/f'posterior.run{i}.{ext}').open() as f:
                for line in f:
                    match = re.match(r'^\s*(\d+)\s+' if ext=='p' else r'^\s*tree gen\.(\d+)\s+',line,re.I)
                    if match:
                        check(int(match[1])==interval*count,'Unexpected sampling sequence')
                        if ext=='p':
                            check(math.isfinite(float(line.split()[1])),'Nonfinite log likelihood')
                        count += 1
            check(count==expected,f'Incomplete posterior run {i} ({ext})')
    return expected


def consensus(work,aliases):
    source = (work/'posterior.con.tre').read_text()
    block = re.search(r'\btranslate\s+([^;]+);',source,re.I)
    check(block,'Missing consensus translation')
    translate = {}
    for line in block[1].split(','):
        idx,alias = line.split()
        check(idx not in translate and alias in aliases,'Unexpected consensus translation')
        translate[idx] = aliases[alias]
    check(sorted(translate.values())==sorted(aliases.values()),'Consensus map mismatch')
    trees = re.findall(r'\btree\s+\S+\s*=\s*([^;]+;)',source,re.I)
    check(len(trees)==1,'Missing or ambiguous majority-rule consensus')
    # Retain the native NEXUS. Only simplify annotations in the derived Newick.
    line = re.sub(r'\)\[&prob=([^,\]]+)[^\]]*\]',r')\1',trees[0])
    tree = Phylo.read(io.StringIO(re.sub(r'\[[^\]]*\]','',line)),'newick')
    tips = tree.get_terminals()
    check(sorted(t.name for t in tips)==sorted(translate),'Consensus tip mismatch')
    for tip in tips:
        tip.name = translate[tip.name]
    for node in tree.find_clades():
        if node is tree.root:
            continue
        check(node.branch_length is not None and math.isfinite(node.branch_length)
              and node.branch_length>=0,'Invalid consensus branch length')
        if not node.is_terminal():
            check(node.confidence is not None and 0<=node.confidence<=1,'Invalid posterior probability')
    Phylo.write(tree,work/'consensus.pending.nwk','newick',format_confidence='%1.10g',format_branch_length='%1.12g')
    return len(tree.get_nonterminals())-1


def diagnostics(work):
    text = (work/'mrbayes.log').read_text(errors='replace')
    asdsf = re.findall(r'Average standard deviation of split frequencies\s*=\s*([0-9.eE+-]+)',text)
    with (work/'posterior.pstat').open() as f:
        rows = list(csv.DictReader((line for line in f if not line.startswith('[')),delimiter='\t'))
    check(rows and {'minESS','PSRF'}<=rows[0].keys(),'Missing MrBayes diagnostics')
    def values(key):
        result = []
        for row in rows:
            try:
                x = float(row[key])
            except (ValueError,TypeError):
                continue
            if math.isfinite(x):
                result.append(x)
        return result
    ess,psrf = values('minESS'),values('PSRF')
    return dict(asdsf=float(asdsf[-1]) if asdsf else None,min_ess=min(ess,default=None),
                max_psrf=max(psrf,default=None),min_psrf=min(psrf,default=None),
                missing_ess=len(rows)-len(ess),missing_psrf=len(rows)-len(psrf))


def infer(work,cfg,folder,meta,runtime,approved):
    rows = read_tsv(approved/'models.tsv',['block','region','nst','mb_rates','frequencies'])
    settings(cfg,len(rows))
    aliases = nexus(work,cfg,folder,meta,rows)
    with runtime:
        runtime.preflight(work,['mb'])
        runtime.launch([runtime.tool('mb'),'analysis.nex'],work,'mrbayes')
    count = traces(work,cfg)
    splits = consensus(work,aliases)
    report = diagnostics(work)
    atomic_json(work/'diagnostics.json',report)
    return dict(status='pending_convergence_review',dataset=meta['dataset'],engine='mb',
                samples=len(aliases),matrix_sha256=meta['matrix_sha256'],selection_sha256=cfg['selection_sha256'],
                partitions=len(rows),draws_per_run_before_burnin=count,internal_splits=splits,
                support='posterior_probability',scale=1,diagnostics=report,
                tree_sha256=sha256(work/'consensus.pending.nwk'))
