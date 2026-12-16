#!/usr/bin/env python3
"""Compare pre-tree WGA filters, then export one explicitly reviewed set."""
from collections import Counter, defaultdict
from contextlib import ExitStack
from itertools import compress, groupby
import json
from pathlib import Path
import shutil
from statistics import median
import sys

from Bio import SeqIO
import sequence_metrics as metrics
from wga_io import sample_names
from wga_window_io import fasta, named, require, rows, run, writer
from workflow_io import atomic_json, sha256

PROFILE = ('name min_acgt missing_ge median_fraction min_site_occupancy '
           'min_species min_occupancy min_reference_coverage min_effective_columns '
           'min_pi min_pair_overlap max_maffilter_removed').split()
METRICS = ('alignment_length effective_columns samples_with_acgt sample_occupancy '
           'acgt_cells gap_cells unknown_cells iupac_cells no_acgt_columns invariant_columns '
           'variable_columns biallelic_columns triallelic_columns tetraallelic_columns '
           'parsimony_informative_columns_records pi_density mean_entropy_records '
           'gc_fraction nrcfv_records pair_overlap_min pairs_without_overlap').split()
KEY = ['scheme','profile','locus']
MAP = KEY + 'start0 end0 raw_start0 raw_end0 unit unit_start0 unit_end0'.split()


def validate(cfg, evidence):
    named(cfg['profiles'], PROFILE)
    require(cfg['pairwise'] in ('all','off'), 'Choose all/off for pairwise statistics')
    for p in cfg['profiles']:
        for key in PROFILE[1:]:
            v = p[key]
            if v is None and key not in ('min_species','min_occupancy'):
                continue
            if key in ('min_acgt','min_species','min_effective_columns','min_pi','min_pair_overlap'):
                require(type(v) is int and v >= 0, f'Expected nonnegative integer for {key}')
            else:
                require(type(v) in (int,float) and 0 <= v <= 1, f'Expected fraction for {key}')
        require(p['min_species'] >= 4, 'Minimum is four species')
        require(p['min_pair_overlap'] is None or cfg['pairwise'] == 'all', 'Enable pairwise overlap first')
        require(p['max_maffilter_removed'] is None or evidence, 'Need matching MafFilter evidence')


class Sink:
    """Retain aggregate metrics only. Per-column decisions have their own compact map."""
    def writerow(self, row):
        pass


def measure(w, data, cohort, pairwise):
    if not data:
        values = dict.fromkeys(METRICS, 0)
        for key in ('pi_density','mean_entropy_records','gc_fraction','nrcfv_records',
                    'pair_overlap_min','pairs_without_overlap'):
            values[key] = None
        return values
    ids = list(data)
    entry = dict(dataset_id=w['scheme'],locus=w['locus'],sequence_kind='nt',samples=cohort)
    sink = Sink()
    report = metrics.summarize(entry,ids,[s.upper() for s in data.values()],ids,None,
                               sink,sink,sink,sink,pairwise)
    report['effective_columns'] = report['alignment_length']-report['no_acgt_columns']
    report['pi_density'] = metrics.ratio(report['parsimony_informative_columns_records'],report['effective_columns'])
    return {k:report[k] for k in METRICS}


def screen(key, p, seqs, stats, cohort, sinks):
    present = [r['acgt_bases'] for r in stats.values() if r['acgt_bases']]
    middle = median(present) if present else 0
    selected, reasons = {}, defaultdict(list)
    for sample, s in seqs.items():
        r = stats[sample]
        n = r['acgt_bases']
        if not n:
            reasons[sample].append('no_acgt')
        if n < (p['min_acgt'] or 0):
            reasons[sample].append('short')
        if p['missing_ge'] is not None and r['gap_unknown_fraction'] >= p['missing_ge']:
            reasons[sample].append('missing')
        if n < middle*(p['median_fraction'] or 0):
            reasons[sample].append('below_median_fraction')
        if not reasons[sample]:
            selected[sample] = s
    mask = bytearray()
    if selected:
        for col in zip(*[s.upper() for s in selected.values()]):
            called = sum(c in 'ACGT' for c in col)
            mask.append(0 if not called else 1 if called/len(selected) < (p['min_site_occupancy'] or 0) else 2)
    else:
        mask = bytearray(len(next(iter(seqs.values()))))
    keep = bytes(v == 2 for v in mask)
    clean = {}
    for sample, s in seqs.items():
        after = ''.join(compress(s, keep)) if sample in selected else ''
        n = sum(after.upper().count(b) for b in 'ACGT')
        if n:
            clean[sample] = after
        elif sample in selected:
            reasons[sample].append('no_acgt_after_sites')
        sinks['samples'].writerow(dict(**key,sample=sample,**stats[sample],median_acgt=middle,
                                      after_acgt=n,decision=','.join(reasons[sample]) or 'keep'))
    return clean, mask, len(selected)


def trace(key, mask, parts, sinks):
    """Intersect retained raw runs with the raw->unit map. Also audit removed runs."""
    cursor = pos = idx = 0
    for code, group in groupby(mask):
        end = pos + sum(1 for _ in group)
        sinks['sites'].writerow(dict(**key,raw_start0=pos,raw_end0=end,
                                    decision=('no_acgt','low_occupancy','keep')[code]))
        while pos < end:
            part = parts[idx]
            bound = int(part['window_end0'])
            stop = min(end,bound)
            require(int(part['window_start0']) <= pos < stop, 'Invalid column map')
            if code == 2:
                a = int(part['unit_start0']) + pos-int(part['window_start0'])
                sinks['maps'].writerow(dict(**key,start0=cursor,end0=cursor+stop-pos,raw_start0=pos,
                                           raw_end0=stop,unit=part['unit'],unit_start0=a,unit_end0=a+stop-pos))
                cursor += stop-pos
            pos = stop
            idx += int(stop == bound)
    require(idx == len(parts), 'Incomplete column trace')
    return cursor


def gates(w, p, m):
    reasons = []
    for field, metric in [('min_species','samples_with_acgt'), ('min_occupancy','sample_occupancy'),
                          ('min_effective_columns','effective_columns'), ('min_pi','parsimony_informative_columns_records'),
                          ('min_pair_overlap','pair_overlap_min')]:
        if p[field] is not None and (m[metric] is None or m[metric] < p[field]):
            reasons.append(field)
    if float(w['reference_coverage']) < (p['min_reference_coverage'] or 0):
        reasons.append('min_reference_coverage')
    if p['max_maffilter_removed'] is not None and float(w['maffilter_removed_fraction']) > p['max_maffilter_removed']:
        reasons.append('max_maffilter_removed')
    if not m['variable_columns']:
        reasons.append('no_variation')
    return reasons


def compare(cfg, paths, work, out):
    root = paths['extract_dir']
    meta = json.loads((root/'coordinates.json').read_text())
    validate(cfg,meta['maffilter_evidence'])
    cohort = sample_names(root/'sample_map.tsv')
    require(meta['one_sample_per_species'] is True, 'Species identity must be confirmed')
    shutil.copyfile(root/'sample_map.tsv',work/'sample_map.tsv')
    atomic_json(work/'coordinates.json',meta)
    summary = defaultdict(Counter)
    distributions = defaultdict(lambda: defaultdict(list))
    with ExitStack() as stack:
        def sink(name, fields):
            return writer(stack, work/(name+'.tsv.gz'), KEY+fields)
        sinks = dict(samples=sink('sample_decisions',['sample',*metrics.sequence_stats('A'),'median_acgt','after_acgt','decision']),
                     sites=sink('site_decisions',['raw_start0','raw_end0','decision']),
                     maps=writer(stack,work/'filtered_maps.tsv.gz',MAP))
        report = sink('metrics',['phase',*METRICS])
        decisions = None
        groups = groupby(rows(root/'window_maps.tsv.gz'), lambda r:r['locus'])
        for w in rows(root/'windows.tsv'):
            locus, scheme = w['locus'], w['scheme']
            if decisions is None:
                decisions = writer(stack,work/'decisions.tsv',[*w,'profile','after_rows','after_sites',
                    'filtered_columns','variable','pi','warning','decision','reasons'])
            if w['state'] == 'extracted':
                source = root/'windows'/w['unit']/(locus+'.fasta')
                with source.open() as handle:
                    seqs = {r.id:str(r.seq) for r in SeqIO.parse(handle,'fasta')}
                require(list(seqs) == cohort and all(len(s)==int(w['alignment_columns']) for s in seqs.values()),
                        'Cohort or alignment mismatch')
                name, group = next(groups, (None,()))
                require(name == locus, 'Missing window map')
                parts = list(group)
                stats = {sample:metrics.sequence_stats(s.upper()) for sample,s in seqs.items()}
                before = measure(w,seqs,cohort,cfg['pairwise'])
                report.writerow(dict(scheme=scheme,profile='',locus=locus,phase='before',**before))
            for p in cfg['profiles']:
                profile = p['name']
                key = dict(scheme=scheme,profile=profile,locus=locus)
                counts = summary[scheme,profile]
                counts['total'] += 1
                if w['state'] != 'extracted':
                    counts[w['state']] += 1
                    decisions.writerow(dict(**w,profile=profile,decision='skip',reasons=w['state']))
                    continue
                counts['evaluated'] += 1
                clean, mask, nrows = screen(key,p,seqs,stats,cohort,sinks)
                size = trace(key,mask,parts,sinks)
                m = measure(w,clean,cohort,cfg['pairwise'])
                require(size == m['alignment_length'], 'Filtered map width mismatch')
                report.writerow(dict(**key,phase='after',**m))
                rejected = gates(w,p,m)
                pi = m['parsimony_informative_columns_records']
                decisions.writerow(dict(**w,profile=profile,after_rows=nrows,after_sites=len(clean),
                    filtered_columns=size,variable=m['variable_columns'],pi=pi,warning='' if pi else 'zero_pi',
                    decision='reject' if rejected else 'pass',reasons=','.join(rejected)))
                if rejected:
                    counts['rejected'] += 1
                    continue
                counts['passed'] += 1
                vals = distributions[scheme,profile]
                for k,v in [('effective_columns',size),('occupancy',m['sample_occupancy']),('pi',pi)]:
                    vals[k].append(v)
                fasta(work/'candidates'/profile/w['unit']/(locus+'.fasta'), clean)
        require(next(groups,None) is None, 'Unexpected window map')
        cols = 'total partial_dropped empty evaluated rejected passed'.split()
        compare_out = writer(stack,work/'comparison.tsv',['scheme','profile',*cols,'pass_fraction',
                             'median_effective_columns','median_occupancy','median_pi'])
        for (scheme,profile), c in summary.items():
            values = distributions[scheme,profile]
            compare_out.writerow(dict(scheme=scheme,profile=profile,**{k:c[k] for k in cols},
                pass_fraction=c['passed']/c['total'],**{'median_'+k:median(v) for k,v in values.items()}))
    require(summary, 'No windows')
    return dict(combinations=len(summary),comparison_sha256=sha256(work/'comparison.tsv'),
                evaluation_state='awaiting_selection',tree_ready=False)


def select(cfg, paths, work, out):
    root = paths['compare_dir']
    scheme, profile = cfg['scheme'], cfg['profile']
    require(cfg['user_confirmed'] is True, 'Review and confirm a single scheme/profile first')
    require(sha256(root/'comparison.tsv') == cfg['comparison_sha256'], 'Review table changed')
    require(type(cfg['allow_overlapping']) is bool, 'Confirm overlap policy')
    count = 0
    with ExitStack() as stack:
        manifest = writer(stack, work/'l3_inputs.tsv',
                          'dataset_id locus path sequence_kind profile reference_sequence start0 end0 overlapping'.split())
        maps = writer(stack,work/'filtered_maps.tsv.gz',MAP)
        ids = writer(stack,work/'sequence_map.tsv','locus record_id sample'.split())
        selected = set()
        for r in rows(root/'decisions.tsv'):
            if (r['scheme'],r['profile'],r['decision']) != (scheme,profile,'pass'):
                continue
            overlap = r['mode'] == 'sliding'
            require(not overlap or cfg['allow_overlapping'], 'Overlapping windows need explicit approval')
            locus = r['locus']
            src = root/'candidates'/profile/r['unit']/(locus+'.fasta')
            rel = Path('alignments')/src.name
            (work/'alignments').mkdir(exist_ok=True)
            shutil.copyfile(src,work/rel)
            with src.open() as handle:
                for record in SeqIO.parse(handle,'fasta'):
                    ids.writerow(dict(locus=locus,record_id=record.id,sample=record.id))
            manifest.writerow(dict(dataset_id=scheme,locus=locus,path=str(out/rel),sequence_kind='nt',profile=profile,
                         reference_sequence=r['reference_sequence'],start0=r['start0'],end0=r['end0'],overlapping=int(overlap)))
            selected.add(locus)
            count += 1
        require(count and count == len(selected), 'No unique passing windows for this selection')
        for r in rows(root/'filtered_maps.tsv.gz'):
            if r['profile'] == profile and r['locus'] in selected:
                maps.writerow(r)
    for name in ('coordinates.json','sample_map.tsv'):
        shutil.copyfile(root/name,work/name)
    return dict(selected=count,scheme=scheme,profile=profile,evaluation_state='selected',trees_inferred=False)


if __name__ == '__main__':
    commands = dict(compare=('extract_dir profiles pairwise'.split(),compare),
                    select=('compare_dir scheme profile comparison_sha256 user_confirmed allow_overlapping'.split(),select))
    sys.exit(run(commands,[Path(__file__),Path(metrics.__file__)],[sys.version,metrics.BIO_VERSION]))
