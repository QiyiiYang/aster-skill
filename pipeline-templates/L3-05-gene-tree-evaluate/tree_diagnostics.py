"""Tree and alignment diagnostics. Never use reference agreement as a selection rule."""
from __future__ import annotations

import itertools
import math
import re
from statistics import mean, pstdev

from Bio import Phylo, SeqIO
import numpy as np

from workflow_io import PipelineError, file_info, sha256, write_tsv
from wga_runtime import resolve


def check(ok, message):
    if not ok:
        raise PipelineError(message)


def options(cfg, base, meta, loci, inputs, historical=()):
    diag = cfg.get('diagnostics', {})
    check(isinstance(diag,dict) and set(diag)<={'outgroup','reference_tree','saturation'},
          'Choose outgroup, reference_tree and/or saturation explicitly')
    outgroup = diag.get('outgroup')
    if outgroup is not None:
        check(isinstance(outgroup,list) and outgroup and all(isinstance(x,str) and x for x in outgroup)
              and len(set(outgroup))==len(outgroup), 'Specify a nonempty outgroup with distinct IDs')
    reference = None
    if diag.get('reference_tree') is not None:
        path = resolve(diag['reference_tree'],base)
        diag["reference_tree"] = str(path)
        inputs.append(file_info(path))
        check(path.read_text().strip().endswith(';'), 'Incomplete RF reference')
        check(path.read_text().count(';')==1, 'Require exactly one RF reference')
        reference = Phylo.read(path,'newick')
        names = [c.name for c in reference.get_terminals()]
        check(all(names) and len(names)==len(set(names)) and len(names)>=4, 'Invalid RF reference tips')
    check(meta['copy_state']=='single' or (reference is None and outgroup is None),
          'Species outgroup and species RF are not applicable to unresolved family copies')
    if outgroup:
        check(set(outgroup)<({tip for e in loci.values() for tip in e['tips']} | set(historical)), 'Unknown outgroup or no ingroup')
    check(type(diag.get('saturation',False)) is bool, 'saturation must be a boolean')
    return dict(outgroup=set(outgroup or []),reference=reference,saturation=diag.get('saturation',False))


def alignment(entry, preserve_case=False):
    path = entry['msa']
    check(sha256(path)==entry['msa_sha256'], 'Alignment changed: '+str(path))
    seqs = {}
    for rec in SeqIO.parse(path,'fasta'):
        check(rec.description==rec.id and rec.id in entry['ids'], 'Unexpected sequence: '+rec.id)
        tip = entry['ids'][rec.id]
        seq = str(rec.seq).upper()
        check(tip not in seqs and set(seq)<=set('ACGTNRYSWKMBDHV-?') and set(seq)&set('ACGT'),
              'Duplicate, empty or invalid sequence: '+rec.id)
        if entry['kind']=='cds':
            check(len(seq)%3==0 and all('-' not in seq[i:i+3] or seq[i:i+3]=='---'
                  for i in range(0,len(seq),3)), 'Invalid CDS alignment: '+rec.id)
        seqs[tip] = str(rec.seq) if preserve_case else seq
    check(seqs.keys()==entry['tips'].keys() and len({len(x) for x in seqs.values()})==1,
          'Alignment and tree tips or widths differ: '+str(path))
    return seqs


def merge(left, right):
    """Combine (count, mean, sum of squared deviations) without subtracting large squares."""
    a, x, u = left
    b, y, v = right
    if not a:
        return right
    if not b:
        return left
    return a+b, x+(y-x)*b/(a+b), u+v+(x-y)**2*a*b/(a+b)


def distances(tree, seqs):
    # Pair path moments by lowest common ancestor. Materialize leaf paths only
    # for the opt-in pairwise p-distance calculation.
    moments, paths = {}, {}
    pairs = (0,0.,0.)
    xy = xx = 0.
    used = 0
    if seqs is not None:
        data = {}
        for name, seq in seqs.items():
            encoded = np.frombuffer(seq.encode('ascii'),dtype=np.uint8)
            data[name] = encoded, np.isin(encoded,[65,67,71,84])
    for node in tree.find_clades(order='postorder'):
        if node.is_terminal():
            moments[node] = (1,0.,0.)
            if seqs is not None:
                paths[node] = {node.name:0.}
            continue
        accum = (0,0.,0.)
        leaves = {}
        for c in node.clades:
            b,y,v = moments.pop(c)
            y += c.branch_length
            a,x,u = accum
            if a:
                pairs = merge(pairs,(a*b,x+y,b*u+a*v))
            accum = merge(accum,(b,y,v))
            if seqs is not None:
                group = {k:d+c.branch_length for k,d in paths.pop(c).items()}
                for i,j in itertools.product(leaves,group):
                    s,si = data[i]
                    t,tj = data[j]
                    valid = si & tj
                    width = np.count_nonzero(valid)
                    if width:
                        d = leaves[i]+group[j]
                        xy += d*np.count_nonzero(valid & (s!=t))/width
                        xx += d*d
                        used += 1
                leaves.update(group)
        moments[node] = accum
        if seqs is not None:
            paths[node] = leaves
    n,avg,m2 = pairs
    return dict(patristic_mean=avg,patristic_sd=math.sqrt(m2/n),patristic_pairs=n,
                saturation=xy/xx if used>=2 and xx>0 else '',
                saturation_pairs=used if seqs is not None else '',
                saturation_state='off' if seqs is None else 'ok' if used>=2 and xx>0 else 'insufficient_pairs_or_distance')


def dvmc(tree, names, outgroup):
    """SD of ingroup paths from its end of the unique outgroup edge."""
    if not outgroup:
        return '', 'off'
    if not outgroup<=names:
        return '', 'missing_outgroup'
    inside = names-outgroup
    if len(inside)<2:
        return '', 'insufficient_ingroup'
    edges,groups = {},{}
    start = None
    for node in tree.find_clades(order='postorder'):
        edges[node] = {}
        groups[node] = {node.name} if node.is_terminal() else set()
        for c in node.clades:
            edges[node][c] = edges[c][node] = c.branch_length
            side = groups.pop(c)
            if side==outgroup:
                start = (node,c)
            if side==inside:
                start = (c,node)
            groups[node].update(side)
    if start is None:
        return '', 'outgroup_not_separated'
    stack = [(*start,0.)]
    values = []
    while stack:
        node,prev,d = stack.pop()
        if node.is_terminal():
            values.append(d)
        stack.extend((c,node,d+w) for c,w in edges[node].items() if c is not prev)
    return pstdev(values), 'ok'


def splits(tree, common):
    groups, result = {}, set()
    for node in tree.find_clades(order='postorder'):
        side = ({node.name} & common) if node.is_terminal() else set()
        for c in node.clades:
            side.update(groups.pop(c))
        groups[node] = side
        if 1<len(side)<len(common)-1:
            pair = (frozenset(side),frozenset(common-side))
            result.add(min(pair,key=lambda x:(len(x),min(x))))
    return result


def extend(row, tree, entry, supports, internal, lengths, opts):
    n = row['tips']
    total = row['total_length']
    row.update(support_sd=pstdev(supports) if supports else '',
               internal_mean=mean(internal) if internal else '',internal_sd=pstdev(internal) if internal else '',
               terminal_mean=mean(lengths.values()),terminal_sd=pstdev(lengths.values()),
               evo_rate=total/n,treeness=math.fsum(internal)/total if total else '')
    row.update(distances(tree,alignment(entry) if opts['saturation'] else None))
    row['dvmc'],row['dvmc_state'] = dvmc(tree,set(lengths),opts['outgroup'])
    row.update(rf_distance='',rf_shared='',rf_state='off')
    ref = opts['reference']
    if ref is not None:
        common = set(lengths)&{c.name for c in ref.get_terminals()}
        row.update(rf_shared=len(common),rf_state='insufficient_overlap')
        if len(common)>=4:
            diff = splits(tree,common)^splits(ref,common)
            row.update(rf_distance=len(diff)/(2*(len(common)-3)),rf_state='ok')


# Support, reference-tree agreement and automatic outlier counts are diagnostic only.
ALLOWED = set('tips species observed_species_fraction multicopy_species internal_splits quartet_splits '
              'positive_quartet_splits resolution zero_internal total_length diameter terminal_median '
              'terminal_max internal_mean internal_sd terminal_mean terminal_sd patristic_mean patristic_sd '
              'evo_rate treeness dvmc saturation'.split())


def compare(work, profiles, metrics, review):
    check(isinstance(profiles,dict), 'profiles must be a named object')
    check(len({x.casefold() for x in profiles})==len(profiles), 'Profile names must be distinct')
    if not profiles:
        return
    summaries = []
    for name, rules in profiles.items():
        check(re.fullmatch(r'[A-Za-z][A-Za-z0-9_-]*',name) and isinstance(rules,dict)
              and set(rules)<=ALLOWED,'Invalid profile or metric. Support and RF cannot drive exclusions')
        for key, bounds in rules.items():
            check(isinstance(bounds,list) and len(bounds)==2 and any(x is not None for x in bounds)
                  and all(x is None or (type(x) in (float,int) and math.isfinite(x)) for x in bounds)
                  and (None in bounds or bounds[0]<=bounds[1]), 'Invalid inclusive bounds: '+key)
        decisions, failed, missing, informative = [],0,0,0
        for row in metrics:
            absent, outside = [],[]
            for key,(lo,hi) in rules.items():
                v = row[key]
                if v=='':
                    absent.append(key)
                elif (lo is not None and v<lo) or (hi is not None and v>hi):
                    outside.append(key)
            state = 'pending' if absent or row['treeshrink_candidates'] else 'exclude' if outside else 'keep'
            failed += state=='exclude'
            missing += state=='pending'
            informative += state=='keep' and row['quartet_splits']>0
            reason = 'outside='+','.join(outside) if outside else ''
            if absent:
                reason += ' unavailable='+','.join(absent)
            if row['treeshrink_candidates']:
                reason = ''
            decisions.append(dict(review=review,locus=row['locus'],decision=state,reason=reason,
                                  profile=name))
        write_tsv(work/('proposal.'+name+'.tsv'),list(decisions[0]),decisions)
        summaries.append(dict(profile=name,keep=len(metrics)-failed-missing,exclude=failed,pending=missing,
                              kept_with_quartet_split=informative))
    write_tsv(work/'profile_summary.tsv',list(summaries[0]),summaries)
