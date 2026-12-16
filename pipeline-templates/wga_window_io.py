"""Shared guarded I/O for independent physical-window stages."""
import argparse
import csv
import gzip
import json
from pathlib import Path
import signal
import sys

from workflow_io import PipelineError, atomic_json, digest, file_info, output_hashes, stage
from wga_runtime import code_inputs, config_file, resolve, resources


def require(condition, message):
    if not condition:
        raise PipelineError(message)


def rows(path):
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt', encoding='utf-8', newline='') as handle:
        yield from csv.DictReader(handle, delimiter='\t')


def writer(stack, path, fields):
    opener = gzip.open if path.suffix == '.gz' else open
    handle = stack.enter_context(opener(path, 'wt', encoding='utf-8', newline=''))
    sink = csv.DictWriter(handle, fieldnames=fields, delimiter='\t', lineterminator='\n')
    sink.writeheader()
    return sink


def fasta(path, records):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', encoding='ascii') as handle:
        for name, seq in records.items():
            handle.write('>' + name + '\n' + seq + '\n')


def named(items, fields):
    from wga_io import NAME
    require(isinstance(items, list) and items, 'Explicit nonempty choices required')
    seen = set()
    for item in items:
        require(isinstance(item, dict) and set(item) == set(fields), f'Expected fields {fields}')
        key = item['name']
        require(isinstance(key, str) and NAME.fullmatch(key) and len(key) <= 50 and key not in seen,
                'Use unique short scheme/profile names')
        seen.add(key)


def run(commands, scripts, version):
    parser = argparse.ArgumentParser()
    parser.add_argument('--step', choices=commands, required=True)
    parser.add_argument('--config', type=Path, required=True)
    parser.add_argument('--output-dir', type=Path, required=True)
    parser.add_argument('--resume', action='store_true')
    parser.add_argument('--allow-local', action='store_true')
    args = parser.parse_args()
    try:
        fields, action = commands[args.step]
        config = config_file(args.config, ['schema_version', 'resources', *fields])
        out = args.output_dir.resolve()
        resources(config['resources'], out, args.allow_local)

        def expired(*_):
            raise PipelineError('Window stage exceeded timeout_seconds')

        signal.signal(signal.SIGALRM, expired)
        signal.alarm(config['resources']['timeout_seconds'])
        paths, receipts = {}, {}
        for key in fields:
            if not key.endswith('_dir') or (key == 'maffilter_dir' and config[key] is None):
                continue
            root = resolve(config[key], args.config.resolve().parent)
            require(not out.is_relative_to(root), 'Keep output outside receipt-bound inputs')
            receipt = root/'complete.json'
            expected = json.loads(receipt.read_text())['outputs']
            require(expected == output_hashes(root), f'Changed upstream stage: {root}')
            paths[key] = root
            receipts[key] = file_info(receipt)
        plan = dict(step=args.step, config=config, inputs=receipts, version=version,
                    code=code_inputs([Path(__file__), *scripts]), output=str(out))

        def execute(work):
            atomic_json(work/'plan.json', plan)
            return action(config, paths, work, out)

        print(json.dumps(stage(out, digest(plan), execute, args.resume), sort_keys=True))
    except (OSError, ValueError, KeyError, TypeError, csv.Error) as exc:
        print(f'ERROR: {exc}', file=sys.stderr)
        return 2
    finally:
        signal.alarm(0)
    return 0
