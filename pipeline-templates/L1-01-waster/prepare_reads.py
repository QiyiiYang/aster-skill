#!/usr/bin/env python3
"""Prepare paired FASTQ for WASTER: verified decompression and BBMerge.

Adapted from waster_id/r1/scripts/15_bbmerge_resume.py (2026-12-03).
No production dataset, software path, cohort size, or scheduler is hard-coded.
"""
from __future__ import annotations

import argparse
from contextlib import contextmanager
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
import sys
import tempfile
import threading
import time

SCHEMA = 1
FIELDS = {'sample', 'r1', 'r2', 'taxon', 'expected_r1_bytes', 'expected_r2_bytes'}


class PreparationError(ValueError):
    pass


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        while block := stream.read(8 * 1024 * 1024):
            h.update(block)
    return h.hexdigest()


def snapshot(path):
    s = path.stat()
    return {'path': str(path), 'bytes': s.st_size, 'mtime_ns': s.st_mtime_ns}


def atomic_json(path, value):
    temp = path.with_name(path.name + '.partial')
    temp.write_text(json.dumps(value, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    os.replace(temp, path)


def clean_label(value, field):
    if not value or value.startswith('-') or any(c.isspace() or c in "(),:;[]'\"/\\" for c in value):
        raise PreparationError(f'Unsafe {field}: {value!r}')
    if value in {'.', '..'}:
        raise PreparationError(f'Unsafe {field}: {value!r}')
    return value


def manifest(path, output):
    rows, samples = [], set()
    with path.open(encoding='utf-8-sig', newline='') as stream:
        reader = csv.DictReader(stream, delimiter='\t')
        headers = reader.fieldnames or []
        if len(headers) != len(set(headers)) or not {'sample', 'r1', 'r2'} <= set(headers) or set(headers) - FIELDS:
            raise PreparationError('Manifest needs sample, r1, r2; optional taxon and expected_r1_bytes/expected_r2_bytes')
        for line, row in enumerate(reader, 2):
            if None in row or any(v is None for v in row.values()):
                raise PreparationError(f'Malformed TSV row {line}')
            sample = clean_label(row['sample'], 'sample')
            if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', sample):
                raise PreparationError(f'Sample must use ASCII letters, digits, dot, dash or underscore: {sample}')
            if sample in samples:
                raise PreparationError(f'Duplicate sample: {sample}')
            samples.add(sample)
            taxon = clean_label(row.get('taxon') or sample, 'taxon')
            item = {'sample': sample, 'taxon': taxon, 'expected': {}}
            for key in ('r1', 'r2'):
                if not row[key]:
                    raise PreparationError(f'Missing {key} in row {line}')
                source = Path(row[key])
                source = (source if source.is_absolute() else path.parent / source).resolve(strict=True)
                if not source.is_file() or not source.stat().st_size:
                    raise PreparationError(f'Not a non-empty input file: {source}')
                if source == output or output in source.parents:
                    raise PreparationError(f'Input inside output directory: {source}')
                item[key] = source
                expected = row.get(f'expected_{key}_bytes', '')
                if expected:
                    if not expected.isdigit() or int(expected) <= 0:
                        raise PreparationError(f'Bad expected byte count in row {line}')
                    item['expected'][key] = int(expected)
            if item['r1'] == item['r2']:
                raise PreparationError(f'R1 and R2 are the same file: {sample}')
            rows.append(item)
    if not rows:
        raise PreparationError('Empty manifest')
    return rows


@contextmanager
def fastq_file(path):
    with path.open('rb') as raw:
        is_gzip = raw.read(2) == b'\x1f\x8b'
    if path.suffix.lower() == '.gz' and not is_gzip:
        raise PreparationError(f'Invalid gzip header: {path}')
    opener = gzip.open if is_gzip else open
    with opener(path, 'rb') as stream:
        yield stream


def record(stream):
    header = stream.readline()
    if not header:
        return None
    seq, plus, quality = stream.readline(), stream.readline(), stream.readline()
    if not header.startswith(b'@') or len(header.rstrip(b'\r\n')) <= 1 or not plus.startswith(b'+'):
        raise PreparationError('Invalid FASTQ header or separator')
    seq, quality = seq.rstrip(b'\r\n'), quality.rstrip(b'\r\n')
    if not seq or len(seq) != len(quality) or any(c < 33 or c > 126 for c in quality):
        raise PreparationError('Truncated FASTQ, unequal sequence/quality lengths, or non-Phred+33 quality')
    if any(c not in b'ACGTURYSWKMBDHVNacgturyswkmbdhvn' for c in seq):
        raise PreparationError('Invalid nucleotide in FASTQ')
    # Normalize CRLF and an absent final LF, without stripping meaningful bytes.
    return header.rstrip(b'\r\n') + b'\n', seq + b'\n', plus.rstrip(b'\r\n') + b'\n', quality + b'\n'


def mate_id(rec, mate):
    fields = rec[0][1:].strip().split()
    token = fields[0]
    if token.endswith((b'/1', b'/2')):
        if not token.endswith(b'/' + str(mate).encode()):
            raise PreparationError('Wrong mate orientation in read identifier')
        token = token[:-2]
    if len(fields) > 1 and fields[1].startswith((b'1:', b'2:')) and not fields[1].startswith(str(mate).encode() + b':'):
        raise PreparationError('Wrong Illumina mate orientation')
    return token


def pairs(r1, r2):
    with fastq_file(r1) as left, fastq_file(r2) as right:
        while True:
            a, b = record(left), record(right)
            if a is None and b is None:
                return
            if a is None or b is None or mate_id(a, 1) != mate_id(b, 2):
                raise PreparationError('Mate identifiers or record counts differ')
            yield a, b


def inspect_fastq(path, interleaved=False):
    count, lengths = 0, {}
    with path.open('rb') as stream:
        while (a := record(stream)) is not None:
            reads = [a]
            if interleaved:
                b = record(stream)
                if b is None or mate_id(a, 1) != mate_id(b, 2):
                    raise PreparationError('Invalid interleaved unmerged output')
                reads.append(b)
            for rec in reads:
                n = len(rec[1]) - 1
                count += 1
                lengths[n] = lengths.get(n, 0) + 1
    return count, lengths


def free_space(path, required=0):
    if shutil.disk_usage(path).free < required + 64 * 1024 * 1024:
        raise PreparationError(f'Insufficient free space in {path}')


def decompress(row, work):
    # Copy original decoded bytes exactly; validation is a separate synchronized pass.
    result, total = {}, 0
    for key in ('r1', 'r2'):
        target = work / f'{key.upper()}.fq'
        h, written = hashlib.sha256(), 0
        with fastq_file(row[key]) as stream, target.open('xb') as out:
            while block := stream.read(8 * 1024 * 1024):
                free_space(work, len(block))
                out.write(block)
                h.update(block)
                written += len(block)
        if key in row['expected'] and row['expected'][key] != written:
            raise PreparationError(f'Decoded size differs for {key}')
        result[target.name] = {'bytes': written, 'sha256': h.hexdigest()}
        total += written
    n = sum(1 for _ in pairs(work/'R1.fq', work/'R2.fq'))
    if not n:
        raise PreparationError('No read pairs')
    return {'pairs': n, 'decoded_bytes': total, 'files': result}


def executable(value):
    found = shutil.which(value)
    if not found:
        raise PreparationError(f'Executable not found: {value}')
    return str(Path(found).resolve())


def tool_command(args):
    if args.bbtools_jar:
        jar = Path(args.bbtools_jar).resolve(strict=True)
        command = [executable(args.java), '-ea', f'-Xmx{args.heap}', '-cp', str(jar), 'jgi.BBMerge']
        tool = {'java': snapshot(Path(command[0])), 'jar': snapshot(jar), 'jar_sha256': sha256(jar)}
    else:
        command = [executable(args.bbmerge), f'-Xmx{args.heap}']
        tool = {'launcher': snapshot(Path(command[0])), 'launcher_sha256': sha256(command[0])}
    return command, tool


def bbmerge(row, work, args, base):
    merged, unmerged = work/'merged.fq', work/'unmerged.fq'
    command = base + ['in=stdin.fq', 'interleaved=t', f'out={merged}', f'outu={unmerged}',
                      f'ihist={work / "ihist.txt"}', f'threads={args.threads}', 'overwrite=f']
    n, decoded, timed_out = 0, {'r1': 0, 'r2': 0}, threading.Event()
    atomic_json(work/'command.json', command)
    with (work/'bbmerge.log').open('wb') as log:
        proc = subprocess.Popen(command, stdin=subprocess.PIPE, stdout=log, stderr=log,
                                start_new_session=os.name == 'posix')
        def stop():
            if proc.poll() is None:
                if os.name == 'posix':
                    try:
                        os.killpg(proc.pid, signal.SIGKILL)
                    except ProcessLookupError:
                        pass
                else:
                    proc.kill()
        def expire():
            timed_out.set()
            stop()
        timer = threading.Timer(args.timeout, expire)
        timer.daemon = True
        timer.start()
        try:
            for a, b in pairs(row['r1'], row['r2']):
                proc.stdin.write(b''.join(a + b))
                decoded['r1'] += sum(map(len, a))
                decoded['r2'] += sum(map(len, b))
                n += 1
            proc.stdin.close()
            rc = proc.wait()
        except BaseException:
            stop()
            proc.wait()
            raise
        finally:
            timer.cancel()
            if not proc.stdin.closed:
                try:
                    proc.stdin.close()
                except BrokenPipeError:
                    pass
    if timed_out.is_set() or rc or not n:
        raise PreparationError(f'BBMerge failed, timed out, or received no pairs (exit={rc})')
    # gzip EOF/CRC was checked by consuming both source streams completely.
    # Expected raw byte counts apply to the lossless decompression stage only.
    text = (work/'bbmerge.log').read_text(encoding='utf-8', errors='replace')
    reported = re.search(r'^Pairs:\s+(\d+)', text, re.M)
    joined = re.search(r'^Joined:\s+(\d+)', text, re.M)
    if not reported or not joined or int(reported[1]) != n or re.search(r'(?i)\b(?:exception|error)\b', text):
        raise PreparationError('BBMerge log missing or inconsistent pair statistics')
    m, ml = inspect_fastq(merged)
    u, ul = inspect_fastq(unmerged, interleaved=True)
    if m != int(joined[1]) or m > n or u != 2*(n-m):
        raise PreparationError('BBMerge output read counts do not conserve input pairs')
    free_space(work, merged.stat().st_size + unmerged.stat().st_size)
    final = work/'waster.fq'
    h = hashlib.sha256()
    with final.open('xb') as out:
        for source in (merged, unmerged):
            with source.open('rb') as stream:
                while block := stream.read(8*1024*1024):
                    out.write(block)
                    h.update(block)
    with (work/'read_lengths.tsv').open('w', encoding='utf-8', newline='') as stream:
        writer = csv.writer(stream, delimiter='\t')
        writer.writerow(['kind', 'length_bp', 'reads'])
        for kind, lengths in [('merged', ml), ('unmerged', ul)]:
            writer.writerows((kind, length, lengths[length]) for length in sorted(lengths))
    # These are newly produced staging files, never user input or previous results.
    merged.unlink()
    unmerged.unlink()
    return {'pairs': n, 'joined': m, 'unmerged_reads': u, 'output_reads': m+u,
            'merge_percent': 100*m/n,
            'files': {'waster.fq': {'bytes': final.stat().st_size, 'sha256': h.hexdigest()}}}


def check_completed(dest, signature):
    marker = dest/'complete.json'
    if not marker.is_file():
        raise PreparationError(f'Existing directory has no completion marker: {dest}')
    result = json.loads(marker.read_text(encoding='utf-8'))
    if result.get('signature') != signature:
        raise PreparationError(f'Stale source, parameters or tool: {dest}')
    for name, expected in result['files'].items():
        path = dest/name
        if not path.is_file() or path.stat().st_size != expected['bytes'] or sha256(path) != expected['sha256']:
            raise PreparationError(f'Completed output changed: {path}')
    return result


def publish(output, rows, stage):
    # Called only after the entire selected manifest has completed successfully.
    if stage == 'decompress':
        name, header = 'decompressed.tsv', ['sample', 'taxon', 'r1', 'r2']
        values = [[r['sample'],r['taxon'],str(output/r['sample']/'R1.fq'),str(output/r['sample']/'R2.fq')] for r in rows]
    else:
        name, header = 'waster_input.tsv', None
        values = [[r['taxon'],str(output/r['sample']/'waster.fq')] for r in rows]
    temp = output/(name+'.partial')
    with temp.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        if header:
            writer.writerow(header)
        writer.writerows(values)
    os.replace(temp, output/name)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=['decompress', 'bbmerge'])
    parser.add_argument('--manifest', required=True, type=Path)
    parser.add_argument('--output-dir', required=True, type=Path)
    parser.add_argument('--resume', action='store_true', help='Verify sources, options and output SHA-256 before skipping')
    parser.add_argument('--threads', type=int, default=1)
    parser.add_argument('--heap', default='1g', help='Java heap, e.g. 1g or 4g')
    parser.add_argument('--timeout', type=float, default=3600, help='BBMerge wall time per sample in seconds')
    parser.add_argument('--bbmerge', default='bbmerge.sh')
    parser.add_argument('--java', default='java')
    parser.add_argument('--bbtools-jar', help='Use java -cp JAR jgi.BBMerge instead of the shell launcher')
    args = parser.parse_args(argv)
    if args.threads < 1 or args.timeout <= 0 or not re.fullmatch(r'[1-9][0-9]*[mMgG]', args.heap):
        parser.error('threads/timeout must be positive; heap must be positive integer + m/g')
    output = args.output_dir.resolve()
    if any(c.isspace() for c in str(output)):
        parser.error('Output path must have no whitespace for WASTER native lists')
    rows = manifest(args.manifest.resolve(strict=True), output)
    base, tool = tool_command(args) if args.stage == 'bbmerge' else ([], {})
    config = {'schema': SCHEMA, 'stage': args.stage, 'script_sha256': sha256(Path(__file__)),
              'threads': args.threads, 'heap': args.heap, 'timeout': args.timeout, 'tool': tool}
    output.mkdir(parents=True, exist_ok=True)
    lock = output/'.prepare.lock'
    try:
        lock.mkdir()
    except FileExistsError:
        raise PreparationError(f'Preparation lock exists: {lock}; confirm no worker is running before removing it')
    try:
        atomic_json(lock/'owner.json', {'pid': os.getpid(), 'config': config})
        # An existing published cohort cannot silently become a different selection.
        cohort = {'config': config, 'rows': [{'sample':r['sample'], 'taxon':r['taxon'],
                  'sources':{k:snapshot(r[k]) for k in ('r1','r2')}, 'expected':r['expected']} for r in rows]}
        plan = output/'plan.json'
        if plan.exists():
            if json.loads(plan.read_text(encoding='utf-8')) != cohort:
                raise PreparationError('Output directory belongs to different sources, cohort, options or code')
            if not args.resume:
                raise PreparationError('Existing plan: use --resume or a new output directory')
            # Withhold the old public list/marker while checking resumed outputs.
            # Preserve them in history rather than leaving a stale success visible.
            published = [output/'complete.json', output/('decompressed.tsv' if args.stage == 'decompress' else 'waster_input.tsv')]
            if any(x.exists() for x in published):
                history = output/'history'/str(time.time_ns())
                history.mkdir(parents=True)
                for item in published:
                    if item.exists():
                        item.rename(history/item.name)
        else:
            if any(x.name != lock.name for x in output.iterdir()):
                raise PreparationError('Non-empty output directory has no matching plan')
            atomic_json(plan, cohort)
        results = []
        for row in rows:
            signature = {'config':config, 'sample':row['sample'], 'taxon':row['taxon'],
                         'sources':{k:snapshot(row[k]) for k in ('r1','r2')}, 'expected':row['expected']}
            dest = output/row['sample']
            if dest.exists():
                result = check_completed(dest, signature)
                print(f'SKIP {row["sample"]}: SHA-256 verified', flush=True)
            else:
                work = Path(tempfile.mkdtemp(prefix=f'.{row["sample"]}.partial-', dir=output))
                started = time.monotonic()
                print(f'START {args.stage} {row["sample"]}', flush=True)
                try:
                    free_space(work)
                    result = decompress(row, work) if args.stage == 'decompress' else bbmerge(row, work, args, base)
                    if signature['sources'] != {k:snapshot(row[k]) for k in ('r1','r2')}:
                        raise PreparationError('Source changed during processing')
                    result.update(signature=signature, seconds=time.monotonic()-started)
                    atomic_json(work/'complete.json', result)
                    work.rename(dest)
                except BaseException as exc:
                    atomic_json(work/'failure.json', {'error':str(exc), 'signature':signature})
                    raise
                print(f'DONE {row["sample"]}: {result["pairs"]} pairs', flush=True)
            results.append(result)
        publish(output, rows, args.stage)
        atomic_json(output/'complete.json', {'stage':args.stage, 'samples':len(rows),
                    'status':'COMPLETE', 'pairs':sum(x['pairs'] for x in results), 'config':config})
        print(f'COMPLETE {args.stage}: {len(rows)} samples', flush=True)
    finally:
        (lock/'owner.json').unlink(missing_ok=True)
        lock.rmdir()
    return 0


if __name__ == '__main__':
    try:
        sys.exit(main())
    except (PreparationError, OSError, EOFError, subprocess.SubprocessError) as exc:
        print(f'ERROR: {exc}', file=sys.stderr)
        sys.exit(1)
