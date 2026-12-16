"""Explicit rooted quartet screens and branch-directed D* summaries."""
import math
import numpy as np
from l5_common import (adjust, check, fasta, integer, keys, label, note, positions,
                       read_tsv, sequences, sha256, table)


def matrix(a):
    o = a.opt
    note(o['site_review'])
    path = a.file(o['alignment'])
    data = sequences(path)
    if o['mapping'] is None:
        mapping = {k:k for k in data}
    else:
        rows = read_tsv(a.file(o['mapping']),['sample','species'])
        mapping = {r['sample']:r['species'] for r in rows}
        check(len(mapping)==len(rows) and set(mapping)==set(data),'Map every sample exactly once')
    check(set(mapping.values())==a.names, 'Sample/species map differs from reference')
    if a.source=='waster':
        check(o['ascertainment']=='verified_variant_only' or o['ascertainment']=='verified_all_sites',
              'Verify WASTER ascertainment and tool compatibility')
    else:
        note(o['ascertainment'])
    return data,mapping,sha256(path)


def branch(a):
    keys(a.opt,'alignment mapping site_review ascertainment focal')
    a.rooted()
    data,mapping,fp = matrix(a)
    focal = a.opt['focal']
    check(focal=='all' or (isinstance(focal,list) and len(focal)==2 and
          all(label(x) for x in focal) and focal[0]!=focal[1]),'Specify all or [src,tgt]')
    a.bind(['dstar-branch'])

    def execute(w):
        fasta(w/'data.fa',data)
        args = []
        if a.opt['mapping'] is not None:
            (w/'map').write_text(''.join(f'{k}\t{v}\n' for k,v in mapping.items()))
            args = ['-a','map']
        a.run('dstar-branch',args+['data.fa','reference.nwk','branches.tsv',a.cpus],w)
        rows = read_tsv(w/'branches.tsv',['src','tgt','abba','baba','bbaa','dstar','direction','outgroup'])
        selected = [r for r in rows if focal=='all' or [r['src'],r['tgt']]==focal]
        check(selected and all(math.isfinite(float(r[k])) for r in selected
                               for k in ('abba','baba','bbaa','dstar')), 'Missing or undefined focal branch result')
        table(w/'selected.tsv',selected)
        return dict(alignment_sha256=fp,rows=len(selected),statistic='D*',localization=False)
    return execute


def bootstrap(values, settings, clock):
    # Rows hold corrected ABBA minus BABA and the number of valid sites.
    # Reusing the seed pairs the draws for all quartets over the same blocks.
    arr = np.asarray(values,dtype=float)
    counts = arr[:,1]
    check(len(arr)>=2 and np.all(counts>0), 'Need two or more usable resampling units')
    theta = arr[:,0].sum()/counts.sum()
    rng = np.random.default_rng(settings['seed'])
    total = settings['replicates']
    size = max(1,min(1024,500000//len(arr)))
    n,mean,m2,tail = 0,0.,0.,0
    for start in range(0,total,size):
        clock()
        draw = arr[rng.integers(len(arr),size=(min(size,total-start),len(arr)))].sum(axis=1)
        x = draw[:,0]/draw[:,1]
        diff = x-theta
        test = settings['tail']
        tail += int(np.sum(abs(diff)>=abs(theta) if test=='two-sided'
                           else diff>=theta if test=='right' else diff<=theta))
        delta = float(x.mean())-mean
        m2 += float(x.var())*len(x)+delta**2*n*len(x)/(n+len(x))
        n += len(x)
        mean += delta*len(x)/n
    se = math.sqrt(m2/(n-1))
    check(se>0 and math.isfinite(se),'Zero or undefined bootstrap variance')
    return dict(theta=float(theta),se=se,z=float(theta/se),p=(tail+1)/(total+1),
                units=len(arr),kish=float(counts.sum()**2/(counts@counts)))


def screen(a):
    o = a.opt
    keys(o,'alignment mapping site_review ascertainment quartets uncertainty')
    a.rooted()
    data,mapping,fp = matrix(a)
    length = len(next(iter(data.values())))
    qs = read_tsv(a.file(o['quartets']),['id','P1','P2','P3','Po'])
    names = ['P1','P2','P3','Po']
    check(len(set(label(q['id']) for q in qs))==len(qs),'Duplicate quartet ID')
    for q in qs:
        t = [q[x] for x in names]
        check(len(set(t))==4 and set(t)<=a.names and t[3]==a.outgroup and
              t[2] not in {c.name for c in a.tree.common_ancestor(t[:2]).get_terminals()},
              'Quartet must match rooted reference ((P1,P2),P3),Po')
    settings = o['uncertainty']
    blocks = []
    if settings is not None:
        keys(settings,'unit blocks seed replicates tail correction rationale')
        note(settings['rationale'])
        integer(settings['seed'],'seed')
        check(integer(settings['replicates'],'replicates')>=2 and
              settings['tail'] in ('left','right','two-sided') and
              settings['correction'] in ('BH','BY'), 'Check bootstrap settings')
        unit = settings['unit']
        check(unit in ('physical','locus','exchangeable') and
              (a.source!='waster' or unit=='exchangeable'), 'Invalid or unavailable block type')
        path = a.file(settings['blocks'])
        if unit=='physical':
            blocks = positions(path,matrix=True,independent=True)
        else:
            blocks = read_tsv(path,['locus','start1','end1'])
        cursor = 1
        check(len(blocks)>=2 and len(set(label(r['locus']) for r in blocks))==len(blocks),
              'Supply at least two distinct blocks')
        for r in blocks:
            check(int(r['start1'])==cursor<=int(r['end1']),'Blocks must tile the alignment')
            cursor = int(r['end1'])+1
        check(cursor==length+1,'Incomplete block tiling')
        check(len(mapping)==len(a.names),'Per-site bootstrap requires one sequence per species')
    a.bind(['dstar'])

    def execute(w):
        results = []
        for i,q in enumerate(qs):
            folder = w/f'q{i+1}'
            folder.mkdir()
            groups = {q[n]:n for n in names}
            subset = {k:v for k,v in data.items() if mapping[k] in groups}
            (folder/'mapping.txt').write_text(''.join(
                f'{k}\t{groups[mapping[k]]}\n' for k in subset))

            def count(seq,stem):
                width = len(next(iter(seq.values())))
                fasta(folder/'input.fa',seq)
                output = folder/(stem+'.tsv')
                a.run('dstar',['input.fa','mapping.txt',width],folder,stem,output)
                fields = ['c*ABBA','c*BABA','c*AABB','D*','QuartetCnt']
                rows = read_tsv(output,['pos',*fields])
                check(len(rows)==1 and int(rows[0]['pos'])==0,'Expected one global Dstar row')
                x,y,z,d,n = [float(rows[0][k]) for k in fields]
                check(all(map(math.isfinite,(x,y,z,n))) and n>0, 'Undefined pattern counts')
                return dict(abba=x,baba=y,aabb=z,dstar=d,quartet_count=n)

            global_result = count(subset,'global')
            check(math.isfinite(global_result['dstar']) and
                  sum(global_result[k] for k in ['abba','baba','aabb'])>0,'Undefined global D*')
            row = {k:q[k] for k in ['id',*names]}
            row.update(global_result)
            if blocks:
                raw,values = [],[]
                for j,r in enumerate(blocks):
                    lo,hi = int(r['start1'])-1,int(r['end1'])
                    seq = {k:v[lo:hi] for k,v in subset.items()}
                    valid = sum(all(x in 'ACGT' for x in col) for col in zip(*seq.values()))
                    check(valid>0,'No complete sites in '+r['locus'])
                    stats = count(seq,'block'+str(j+1))
                    check(stats['quartet_count']==valid, 'Native and complete-site counts differ')
                    raw.append(dict(locus=r['locus'],start1=lo+1,end1=hi,valid=valid,**stats))
                    values.append((stats['abba']-stats['baba'],valid))
                table(folder/'units.tsv',raw)
                row.update(bootstrap(values,settings,a.remaining))
                fasta(folder/'input.fa',subset)
            results.append(row)
        if settings:
            adjust(results,settings['correction'])
            results.sort(key=lambda x:(x['q'],x['p'],x['id']))
        table(w/'quartets.tsv',results)
        return dict(alignment_sha256=fp,quartets=len(qs),uncertainty=settings,
                    statistic='D*',z_target='block_corrected_contrast_per_valid_site' if blocks else None)
    return execute
