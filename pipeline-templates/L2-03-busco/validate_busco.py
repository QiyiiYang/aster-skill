#!/usr/bin/env python3
"""Validate BUSCO short-summary counts against its full marker table."""
from collections import Counter, defaultdict
from pathlib import Path
import re
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from workflow_io import PipelineError

def busco_summary(folder):
    summaries = []
    labels = [('S','Complete and single-copy BUSCOs'),('D','Complete and duplicated BUSCOs'),
              ('C','Complete BUSCOs'),('F','Fragmented BUSCOs'),('M','Missing BUSCOs'),('total','Total BUSCO groups searched')]
    for path in folder.rglob('short_summary*.txt'):
        counts = {}
        for line in path.read_text().splitlines():
            for key,label in labels:
                m = re.match(r'^\s*(\d+)\s+'+re.escape(label)+r'\b',line)
                if m: counts[key] = int(m[1])
        if len(counts)==6: summaries.append(counts)
    if not summaries or any(s!=summaries[0] for s in summaries):
        raise PipelineError('Missing or inconsistent BUSCO short summaries')
    c = summaries[0]
    if not c['total'] or c['C']!=c['S']+c['D'] or c['C']+c['F']+c['M']!=c['total']:
        raise PipelineError('BUSCO counts do not reconcile')
    full = list(folder.rglob('full_table.tsv'))
    if len(full)!=1: raise PipelineError('Expected one offline lineage BUSCO full_table.tsv')
    markers = defaultdict(set)
    for line in full[0].read_text().splitlines():
        if not line or line.startswith('#'): continue
        fields = line.split('\t')
        if len(fields)<2 or fields[1] not in ('Complete','Duplicated','Fragmented','Missing'):
            raise PipelineError('Invalid BUSCO full table')
        markers[fields[0]].add(fields[1])
    expected = dict(Complete=c['S'],Duplicated=c['D'],Fragmented=c['F'],Missing=c['M'])
    if any(len(v)!=1 for v in markers.values()) or Counter(next(iter(v)) for v in markers.values())!=Counter({k:v for k,v in expected.items() if v}):
        raise PipelineError('BUSCO full table does not match short summary')
    return {**c,**{k+'_pct':100*c[k]/c['total'] for k in ('C','S','D','F','M')}}

