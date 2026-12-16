"""Resolve explicit task choices without importing analysis packages."""
from __future__ import annotations

import json
from pathlib import Path

CATALOG = Path(__file__).resolve().parents[1] / 'environment-setup-wizard' / 'dependencies.json'


def catalog():
    data = json.loads(CATALOG.read_text(encoding='utf-8'))
    if data['schema_version'] != 1:
        raise ValueError('Unsupported dependency catalog')
    return data


def requirements(tasks):
    if not isinstance(tasks, list) or not tasks or not all(isinstance(t, str) for t in tasks):
        raise ValueError('Supply one or more task IDs')
    data = catalog()
    ids = sorted(set(tasks))
    unknown = set(ids) - data['tasks'].keys()
    if unknown:
        raise ValueError('Unknown task(s): ' + ', '.join(sorted(unknown)))
    records = [data['tasks'][t] for t in ids]
    for row in records:
        if 'requires_one' in row and len(set(ids).intersection(row['requires_one'])) != 1:
            raise ValueError('Select exactly one of ' + ', '.join(row['requires_one']))
    def collect(field):
        return {item for record in [data['driver'], *records] for item in record.get(field, [])}
    tools = sorted(collect('tools'))
    imports = sorted(collect('imports'))
    locks = collect('locks') | {data['packages'].get(t, t) for t in tools}
    locks.update(data['imports'][name] for name in imports)
    minimum = max([r.get('python_min', data['driver']['python_min']) for r in records],
                  key=lambda v: tuple(map(int, v.split('.'))))
    return dict(tasks=ids, tools=tools, imports=imports, locks=sorted(locks), python_min=minimum,
                candidate_profiles=sorted({r.get('profile', '3.10') for r in records}),
                probe_flags={t:data['probe_flags'].get(t) for t in tools},
                manual_checks=[r['manual'] for r in records if 'manual' in r])


def scope_runtime(runtime, tasks):
    """Derive a subset without changing the source inventory or runner context."""
    plan = requirements(tasks)
    if 'tasks' in runtime and not set(tasks).issubset(runtime['tasks']):
        raise ValueError('Requested tasks exceed the recorded runtime scope')
    missing = set(plan['tools']) - runtime['tools'].keys()
    if missing:
        raise ValueError('Missing required runtime tools: ' + ', '.join(sorted(missing)))
    versions = runtime.get('versions', {})
    return dict(runtime, tasks=plan['tasks'],
                tools={name:runtime['tools'][name] for name in plan['tools']},
                versions={name:versions[name] for name in plan['locks'] if name in versions})
