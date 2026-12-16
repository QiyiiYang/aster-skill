"""Managed OrthoFinder 3.2 phases; checkpoint mutations require matching hashes."""
from __future__ import annotations

import json
import re
from pathlib import Path
import shutil
import tempfile
import time

from workflow_io import PipelineError, atomic_json, execute, output_hashes

STOP = dict(searches='-op', orthogroups='-og', gene_trees='-ogt', species_tree='-ost')
RESTART = dict(searches='-b', orthogroups='-fg', gene_trees='-fgt', species_tree='-fst')


def phase_plan(cfg, labels):
    if cfg['mode'] == 'full':
        return [dict(name='full', added=labels, samples=labels)]
    core, batches = cfg.get('core_samples'), cfg.get('assign_batches')
    if not isinstance(core, list) or len(core) < 2 or not isinstance(batches, list) or not batches:
        raise PipelineError('core_assign requires explicit core_samples (at least two) and ordered assign_batches')
    plan, seen = [], []
    for index, added in enumerate([core, *batches]):
        if not isinstance(added, list) or not added or any(not isinstance(s, str) for s in added):
            raise PipelineError('Each core/batch must be a nonempty explicit sample list')
        seen.extend(added)
        plan.append(dict(name='core' if index == 0 else f'assign-{index:04d}', added=added, samples=list(seen)))
    if len(set(seen)) != len(seen) or set(seen) != set(labels):
        raise PipelineError('Core and batches must be a disjoint exact partition of the manifest')
    # A full-set tree cannot be silently pruned to the core or intermediate batches.
    if cfg['species_tree']['source'] != 'internal':
        raise PipelineError('core_assign currently requires internal species trees; external trees remain supported in full mode')
    return plan


def infer_phases(out, prepared, binary, cfg, signature, labels, resume, stop_after, restart_from,
                 summarize, parse_tree):
    final = out / 'inference.json'
    progress = out / 'native-progress.json'
    if final.exists():
        receipt = json.loads(final.read_text())
        work = out / receipt['attempt']
        if not resume or receipt['signature'] != signature or output_hashes(work) != receipt['outputs']:
            raise PipelineError('Changed native output/checkpoint; use a new output directory')
        if stop_after or restart_from:
            raise PipelineError('Completed inference cannot be restarted as an unfinished stage')
        return work / receipt['result']
    plan = phase_plan(cfg, labels)
    if progress.exists():
        state = json.loads(progress.read_text())
        work = out / state['attempt']
        if not resume or state['signature'] != signature or state['plan'] != plan or output_hashes(work) != state['outputs']:
            raise PipelineError('Changed native progress/checkpoint; refuse native mutation')
    else:
        if restart_from:
            raise PipelineError('No managed native checkpoint to restart')
        attempts = out / 'attempts'
        attempts.mkdir(exist_ok=True)
        work = Path(tempfile.mkdtemp(prefix='native-', dir=attempts))
        state = dict(signature=signature, attempt=str(work.relative_to(out)), plan=plan, phases=[], outputs={})

    def save():
        state['outputs'] = output_hashes(work)
        atomic_json(progress, state)

    def verify_completed(allow_caches=False):
        for phase in state['phases']:
            if phase['status'] != 'complete':
                continue
            current = output_hashes(work / phase['result'])
            original = phase['hashes']
            if any(current.get(k) != v for k, v in original.items()):
                raise PipelineError('Previously completed core/batch was changed')
            added = {k: v for k, v in current.items() if k not in original}
            if added:
                if not allow_caches or any(not re.fullmatch(
                        r'WorkingDirectory/profile_sequences\.[0-9]+_(?:km\.fa|kmeans\.fa\.dmnd)', k) for k in added):
                    raise PipelineError('Unexpected addition to a completed core/batch')
                phase.setdefault('native_profile_cache_additions', {}).update(added)
                phase['hashes'] = current

    for index, spec in enumerate(plan):
        verify_completed()
        phase = state['phases'][index] if index < len(state['phases']) else None
        if phase and phase['status'] == 'complete':
            continue
        if phase is None:
            phase = dict(name=spec['name'], status='new')
            state['phases'].append(phase)
            inputs = work / spec['name'] / 'proteomes'
            inputs.mkdir(parents=True)
            for sample in spec['added']:
                shutil.copyfile(prepared / 'proteomes' / (sample + '.fa'), inputs / (sample + '.fa'))
        else:
            inputs = work / spec['name'] / 'proteomes'
        if phase['status'] != 'new':
            result = work / phase['result'] if phase.get('result') else None
            if result is None or not (result / 'WorkingDirectory/run_state.json').is_file():
                raise PipelineError('No recoverable native run_state; preserve this attempt and use a new output')
            native = json.loads((result / 'WorkingDirectory/run_state.json').read_text())
            if native.get('version') != 1 or native.get('run', {}).get('analysis') != ('core' if index == 0 else 'assign'):
                raise PipelineError('Unexpected OrthoFinder native checkpoint identity')
            previous = phase.get('stopped_after')
            start = restart_from or previous
            if start is None:
                raise PipelineError('Failed phase needs explicitly reviewed --restart-from searches (or a recorded stopped stage)')
            order = list(STOP)
            if start != 'searches' and (previous is None or order.index(start) > order.index(previous)):
                raise PipelineError('Cannot claim an unrecorded completed native stage')
            if stop_after and order.index(stop_after) <= order.index(start):
                raise PipelineError('stop-after must be later than the resumed checkpoint')
            command = [binary, RESTART[start], str(result)]
        else:
            if restart_from:
                raise PipelineError('restart-from applies only to the first unfinished existing phase')
            if index == 0:
                command = [binary, '-f', str(inputs), '-M', 'msa', '-S', 'diamond']
                if cfg['species_tree']['source'] == 'external':
                    tree = cfg['species_tree']
                    normalized = work / spec['name'] / 'species_tree.nw'
                    from Bio import Phylo
                    Phylo.write(parse_tree(tree['path'], labels, tree.get('label_map')), normalized, 'newick')
                    command += ['-s', str(normalized)]
            else:
                command = [binary, '--assign', str(inputs), '--core', str(work / state['phases'][index-1]['result'])]
        command += ['-t', str(cfg['search_threads']), '-a', str(cfg['analysis_threads'])]
        if stop_after:
            command += [STOP[stop_after]]
        before = {p for p in work.rglob('Results_*') if p.is_dir()}
        stem = 'invocation-' + str(time.time_ns())
        phase['status'] = 'running'
        # Before a SIGKILL, progress stays deliberately nonmatching rather than blessing partial output.
        save()
        try:
            execute(command, work, stem, cfg['timeout'])
            created = {p for p in work.rglob('Results_*') if p.is_dir()} - before
            if len(created) > 1 or not created and not phase.get('result'):
                raise PipelineError('Ambiguous/missing native result directory')
            result = next(iter(created)) if created else work / phase['result']
            phase['result'] = str(result.relative_to(work))
            verify_completed(allow_caches=True)
            if stop_after:
                if not (result / 'WorkingDirectory/run_state.json').is_file():
                    raise PipelineError('Native stop did not produce run_state.json')
                phase.update(status='stopped', stopped_after=stop_after)
                save()
                return None
            summarize(result, spec['samples'])
            phase.update(status='complete', hashes=output_hashes(result))
            phase.pop('stopped_after', None)
            save()
            restart_from = None
        except BaseException as exc:
            created = {p for p in work.rglob('Results_*') if p.is_dir()} - before
            if len(created) == 1:
                phase['result'] = str(next(iter(created)).relative_to(work))
            phase.update(status='failed', error=str(exc))
            # An interrupted assign can already have built its core's native profiles.
            # Record only the same narrow, additive cache exception as on success.
            try:
                verify_completed(allow_caches=True)
            except PipelineError as integrity_error:
                phase['integrity_error'] = str(integrity_error)
            atomic_json(work / (stem + '.failure.json'), dict(error=str(exc)))
            save()
            raise
    result = work / state['phases'][-1]['result']
    atomic_json(final, dict(signature=signature, attempt=state['attempt'], result=str(result.relative_to(work)),
                            outputs=output_hashes(work)))
    return result
