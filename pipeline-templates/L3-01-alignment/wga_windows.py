#!/usr/bin/env python3
"""Slice mapped WGA by forward reference coordinates, never by FASTA offsets."""
from array import array
from bisect import bisect_right
from contextlib import ExitStack
import heapq
import json
from pathlib import Path
import shutil
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from wga_io import AppendFiles, maf_blocks, sample_names
from wga_runtime import integer
from wga_window_io import fasta, named, require, rows, run, writer
from workflow_io import atomic_json

SCHEME = 'name mode width step search tail'.split()
WINDOW = ('scheme mode locus unit reference_sequence start0 end0 physical_bp '
          'reference_bp reference_coverage alignment_columns insertion_columns '
          'maffilter_removed_bp maffilter_removed_fraction unaligned_bp '
          'search_score state').split()
MAP = 'locus window_start0 window_end0 unit unit_start0 unit_end0'.split()


def validate(config):
    named(config['schemes'], SCHEME)
    require(config['one_sample_per_species'] is True, 'Confirm exactly one sample per species')
    require(config['insertions'] in ('left', 'right', 'drop'), 'Choose left/right/drop')
    for s in config['schemes']:
        width, step = (integer(s[k], k) for k in ('width', 'step'))
        require(s['tail'] in ('keep', 'drop'), 'Choose keep/drop for terminal partial windows')
        if s['mode'] == 'best':
            require(width <= integer(s['search'], 'search') <= step, 'Require width <= search <= step')
        else:
            mode = 'fixed' if step == width else 'spaced' if step > width else 'sliding'
            require(s['search'] is None and s['mode'] == mode, 'Mode conflicts with window geometry')


class Wrapped:
    """Seek only requested slices in convert_maf's 80-column FASTA."""
    def __init__(self, handle, names, width):
        self.handle = handle
        self.offsets = {}
        for name in names:
            header = handle.readline()
            require(header.rstrip() == b'>' + name.encode(), 'Unexpected FASTA record order')
            self.nl = 2 if header.endswith(b'\r\n') else 1
            self.offsets[name] = handle.tell()
            handle.seek(width + ((width + 79)//80)*self.nl, 1)
        require(handle.tell() == handle.seek(0, 2), 'Unexpected converted FASTA width')

    def get(self, parts):
        result = {}
        for name, offset in self.offsets.items():
            chunks = []
            for a, b in parts:
                start = a + (a//80)*self.nl
                end = b + ((b-1)//80)*self.nl
                self.handle.seek(offset + start)
                seq = b''.join(self.handle.read(end-start).splitlines())
                require(len(seq) == b-a, 'Invalid FASTA slice')
                chunks.append(seq)
            result[name] = b''.join(chunks).decode('ascii')
        return result


def partition(root, evidence, ref, samples, units, tmp):
    """One pass over RLE files. Spool only reference runs per unit."""
    spool = AppendFiles()
    try:
        for r in rows(root/'genome_maps.tsv.gz'):
            if r['sample'] != ref:
                continue
            require(r['strand'] == '+' and units[r['genome_sequence']] == r['locus'], 'Bad reference run')
            spool.write(tmp/(r['locus']+'.ref'), ' '.join(r[k] for k in
                        ('alignment_start0','alignment_end0','genome_start0','genome_end0')) + '\n')
        for r in rows(root/'reference_gap_anchors.tsv.gz'):
            spool.write(tmp/(r['locus']+'.gap'), ' '.join(r[k] or '-1' for k in
                        ('alignment_start0','alignment_end0','left_reference_pos0','right_reference_pos0')) + '\n')
        if evidence:
            source = json.loads((root/'source_maf.json').read_text())['sha256']
            receipt = json.loads((evidence/'complete.json').read_text())
            require(receipt['outputs']['retained.maf.gz']['sha256'] == source, 'Wrong MafFilter evidence')
            if receipt['result']['discarded_columns']:
                for block in maf_blocks(evidence/'discarded.maf.gz', ref, samples):
                    r = block.rows[0]
                    if r.contig in units and r.size:
                        spool.write(tmp/(units[r.contig]+'.drop'), f'{r.start} {r.start+r.size}\n')
    finally:
        spool.close()


def numbers(path, gap=False):
    if path.exists():
        with path.open() as handle:
            for line in handle:
                yield (*map(int, line.split()), gap)


class Index:
    """Compact per-contig sorted runs. Insertions occupy their anchor for lookup only."""
    def __init__(self, tmp, unit, width, length, policy, audit):
        self.starts, self.ends, self.cols, self.sizes = (array('q') for _ in range(4))
        frontier = 0
        for a,b,x,y,gap in heapq.merge(numbers(tmp/(unit+'.ref')), numbers(tmp/(unit+'.gap'), True)):
            require(a == frontier and a < b, 'Reference map partition error')
            frontier = b
            if gap:
                reason = 'disjoint' if x >= 0 and y >= 0 and y != x+1 else 'unanchored' if x == y == -1 else 'anchored'
                anchor = x if policy == 'left' and x >= 0 or y < 0 else y
                use = policy != 'drop' and reason == 'anchored'
                audit.writerow(dict(unit=unit, unit_start0=a, unit_end0=b, left0=x, right0=y,
                                    anchor0=anchor if use else '', reason=reason, action='assign' if use else 'drop'))
                if not use:
                    continue
                x, y = anchor, anchor+1
            else:
                require(y-x == b-a, 'Reference run length mismatch')
            require(0 <= x < y <= length and (not self.ends or y >= self.ends[-1]), 'Invalid reference order')
            self.starts.append(x)
            self.ends.append(y)
            self.cols.append(a)
            self.sizes.append(-(b-a) if gap else b-a)
        require(frontier == width, 'Incomplete reference map')
        self.drop_start, self.drop_end = array('q'), array('q')
        for a,b,_ in numbers(tmp/(unit+'.drop')):
            require(0 <= a < b <= length and (not self.drop_end or a >= self.drop_end[-1]), 'Bad discard order')
            self.drop_start.append(a)
            self.drop_end.append(b)

    def removed(self, start, end):
        total = 0
        for i in range(bisect_right(self.drop_end, start), len(self.drop_end)):
            if self.drop_start[i] >= end:
                break
            total += min(end,self.drop_end[i])-max(start,self.drop_start[i])
        return total

    def slice(self, start, end, score_only=False):
        parts, positions = [], array('q')
        covered = 0
        for i in range(bisect_right(self.ends, start), len(self.ends)):
            x, y, a, n = self.starts[i], self.ends[i], self.cols[i], self.sizes[i]
            if x >= end:
                break
            if n < 0:
                if score_only:
                    continue
                b = a-n
            else:
                b = a + min(y,end)-x
                a += max(x,start)-x
                covered += b-a
                if score_only:
                    positions.extend(range(max(x,start)-start, min(y,end)-start))
            if parts and parts[-1][1] == a:
                parts[-1] = (parts[-1][0], b)
            else:
                parts.append((a,b))
        return parts, covered, positions


def best(index, reader, origin, limit, width):
    parts, _, positions = index.slice(origin, limit, True)
    scores = [0]*(limit-origin)
    for seq in reader.get(parts).values():
        for i, base in zip(positions, seq.upper()):
            scores[i] += base in 'ACGT'
    value = peak = sum(scores[:width])
    offset = 0
    for i in range(width, len(scores)):
        value += scores[i]-scores[i-width]
        if value > peak:
            peak, offset = value, i-width+1
    return origin+offset, peak/(width*len(reader.offsets))


def extract(config, paths, work, out):
    validate(config)
    root = paths['convert_dir']
    evidence = paths.get('maffilter_dir')
    ref = json.loads((root/'coordinate_contract.json').read_text())['reference']
    samples = sample_names(root/'sample_map.tsv')
    shutil.copyfile(root/'sample_map.tsv', work/'sample_map.tsv')
    units = {r['reference_sequence']:r['locus'] for r in rows(root/'alignment_inputs.tsv')}
    lengths = {r['locus']:int(r['reference_bp']) for r in rows(root/'reference_lengths.tsv')}
    total = emitted = 0
    with ExitStack() as stack:
        tmp = Path(stack.enter_context(tempfile.TemporaryDirectory(dir=work)))
        partition(root, evidence, ref, samples, units, tmp)
        audit = writer(stack, work/'insertions.tsv.gz', 'unit unit_start0 unit_end0 left0 right0 anchor0 reason action'.split())
        listing = writer(stack, work/'windows.tsv', WINDOW)
        maps = writer(stack, work/'window_maps.tsv.gz', MAP)
        stats = writer(stack, work/'statistics_inputs.tsv', 'dataset_id locus path sequence_kind'.split())
        ids = writer(stack, work/'sequence_map.tsv', 'locus record_id sample'.split())
        for r in rows(root/'alignment_inputs.tsv'):
            unit, columns = r['locus'], int(r['alignment_columns'])
            length = lengths[unit]
            index = Index(tmp, unit, columns, length, config['insertions'], audit)
            with (root/'alignments'/(unit+'.fasta')).open('rb') as handle:
                reader = Wrapped(handle, samples, columns)
                for s in config['schemes']:
                    for origin in range(0, length, s['step']):
                        total += 1
                        start, score = origin, ''
                        width = min(s['width'], length-origin)
                        skip = width < s['width'] and s['tail'] == 'drop'
                        if s['mode'] == 'best' and not skip:
                            start, score = best(index, reader, origin, min(length,origin+s['search']), width)
                        end = start+width
                        locus = f"{s['name']}.{unit}.{start}.{end}"
                        parts, covered, _ = index.slice(start, end)
                        size = sum(b-a for a,b in parts)
                        removed = index.removed(start,end) if evidence else None
                        before = covered+(removed or 0)
                        require(before <= width, 'Discard/retained physical coverage mismatch')
                        state = 'partial_dropped' if skip else 'extracted' if covered else 'empty'
                        listing.writerow(dict(scheme=s['name'], mode=s['mode'], locus=locus, unit=unit,
                            reference_sequence=r['reference_sequence'], start0=start,end0=end,physical_bp=width,
                            reference_bp=covered,reference_coverage=covered/width,alignment_columns=size,
                            insertion_columns=size-covered,maffilter_removed_bp=removed if evidence else 'NA',
                            maffilter_removed_fraction=removed/before if evidence and before else 'NA',
                            unaligned_bp=width-before if evidence else 'NA', search_score=score,state=state))
                        if state != 'extracted':
                            continue
                        emitted += 1
                        rel = Path('windows')/unit/(locus+'.fasta')
                        fasta(work/rel, reader.get(parts))
                        stats.writerow(dict(dataset_id=s['name'],locus=locus,path=str(out/rel),sequence_kind='nt'))
                        for sample in samples:
                            ids.writerow(dict(locus=locus,record_id=sample,sample=sample))
                        cursor = 0
                        for a,b in parts:
                            maps.writerow(dict(locus=locus,window_start0=cursor,window_end0=cursor+b-a,
                                               unit=unit,unit_start0=a,unit_end0=b))
                            cursor += b-a
            del index
    atomic_json(work/'coordinates.json',dict(convert_dir=str(root),reference=ref,coordinate_system='forward 0-based half-open',
                maffilter_evidence=bool(evidence), one_sample_per_species=True, tree_ready=False))
    return dict(windows=total, extracted=emitted, evaluation_state='pending',tree_ready=False)


if __name__ == '__main__':
    fields = 'convert_dir maffilter_dir one_sample_per_species insertions schemes'.split()
    sys.exit(run({'extract': (fields,extract)}, [Path(__file__)], sys.version))
