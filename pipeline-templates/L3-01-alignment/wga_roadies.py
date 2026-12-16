"""Run the native de novo ROADIES workflow in a private task directory."""
from __future__ import annotations

import json
import math
import os
import re
import shutil
from pathlib import Path

from Bio import Phylo

from wga_io import text_input
import roadies_preflight
from wga_runtime import integer, resolve
from workflow_io import PipelineError, atomic_json, digest, file_info, sha256, write_tsv

FIELDS = {'genomes', 'roadies_root', 'mode', 'converge', 'deep', 'mask_status',
          'settings', 'reference_tree', 'approval_sha256', 'checkpoint_dir'}
COUNTS = {'LENGTH', 'GENE_COUNT', 'MAX_DUP', 'STEPS', 'NUM_INSTANCES'}
PERCENT = {'COVERAGE', 'CONTINUITY', 'IDENTITY', 'IDENTITY_DEEP'}
FRACTION = {'UPPER_CASE', 'FILTERFRAGMENTS', 'MASKSITES', 'SUPPORT_THRESHOLD'}


def check_tree(path, samples):
    try:
        tree = Phylo.read(path, 'newick')
    except (ValueError, Phylo.NewickIO.NewickError) as exc:
        raise PipelineError(f'Invalid ROADIES Newick: {path}') from exc
    tips = [c.name for c in tree.get_terminals()]
    if (len(tips) != len(samples) or set(tips) != set(samples)
            or not path.read_text().strip().endswith(';')):
        raise PipelineError('ROADIES tree must have exactly one tip per input species')
    return sum(len(c.clades) > 2 for c in tree.get_nonterminals() if c is not tree.root)


def sources(root, deep, converge):
    files = [Path('run_roadies.py'), Path('config/config.yaml'), Path('workflow/Snakefile'),
             Path('workflow/scripts')/('converge.py' if converge else 'noconverge.py')]
    if deep:
        files.append(Path('HOXD55.q'))
    if not root.is_dir() or any(not (root/f).is_file() for f in files):
        raise PipelineError('Incomplete ROADIES installation for selected mode')
    for folder in ('workflow', 'config'):
        for p in (root/folder).rglob('*'):
            if p.is_file() and '__pycache__' not in p.parts and p.suffix != '.pyc':
                files.append(p.relative_to(root))
    return sorted(set(files))


def prepare(config, base, rows, inputs, runtime, output):
    if config['mode'] not in ('accurate', 'balanced', 'fast'):
        raise PipelineError('Choose a de novo ROADIES mode: accurate, balanced or fast')
    if any(type(config[k]) is not bool for k in ('deep', 'converge')):
        raise PipelineError('Explicit deep and converge booleans required')
    if config['mask_status'] not in ('softmasked', 'unmasked', 'hardmasked', 'mixed'):
        raise PipelineError('Specify the reviewed assembly mask status')
    if not re.fullmatch(r'[A-Za-z0-9_./-]+', str(output)):
        raise PipelineError('ROADIES invokes shell commands internally. Use a simple absolute POSIX workspace path')
    ids = [r['sample'] for r in rows]
    paths = [r['genome_fasta'] for r in rows]
    if (len(ids) < 4 or any(not re.fullmatch('[A-Za-z][A-Za-z0-9_]*', x) for x in ids)
            or len(set(paths)) != len(ids)):
        raise PipelineError('Use at least four distinct assemblies with unique species IDs [A-Za-z][A-Za-z0-9_]*')
    settings = config['settings']
    if not isinstance(settings, dict) or set(settings) != COUNTS | PERCENT | FRACTION:
        raise PipelineError('Explicit ROADIES settings required: '+', '.join(sorted(COUNTS | PERCENT | FRACTION)))
    for key in COUNTS:
        integer(settings[key], key)
    for key in PERCENT | FRACTION:
        value = settings[key]
        if type(value) not in (int, float) or not math.isfinite(value) or not 0 <= value <= (100 if key in PERCENT else 1):
            raise PipelineError('Invalid ROADIES threshold: '+key)
    if not any(r['summary']['bases'] >= settings['LENGTH'] for r in rows):
        raise PipelineError('Requested fragment exceeds every assembly length')
    if min(settings['IDENTITY'], settings['IDENTITY_DEEP']) == 0:
        raise PipelineError('Positive ROADIES identity thresholds required')
    cpus = config['resources']['cpus']
    if settings['NUM_INSTANCES'] > cpus or cpus % settings['NUM_INSTANCES']:
        raise PipelineError('NUM_INSTANCES must divide the allocated CPU count')
    root = resolve(config['roadies_root'], base)
    if output.is_relative_to(root):
        raise PipelineError('Keep task outputs outside the ROADIES installation')
    checkpoint_dir=None
    if config['converge']:
        raw=config['checkpoint_dir']
        if not isinstance(raw,str) or not raw.strip():
            raise PipelineError('Iterative ROADIES requires a user-selected shared checkpoint_dir')
        checkpoint_dir=(base/raw).resolve() if not Path(raw).is_absolute() else Path(raw).resolve()
        if checkpoint_dir==output or output.is_relative_to(checkpoint_dir) or checkpoint_dir.is_relative_to(output):
            raise PipelineError('Keep ROADIES checkpoints separate from task output')
        task_root=os.environ.get('ASTER_TASK_ROOT')
        if task_root and checkpoint_dir.is_relative_to(Path(task_root).resolve()):
            raise PipelineError('checkpoint_dir must be on persistent shared storage outside ASTER_TASK_ROOT')
    elif config['checkpoint_dir'] is not None:
        raise PipelineError('Set checkpoint_dir to null for a single-run ROADIES job')
    files = sources(root, config['deep'], config['converge'])
    tracked = [file_info(root/f) if (root/f).stat().st_size else
               dict(path=str(root/f), size=0, sha256=sha256(root/f)) for f in files]
    inputs.extend(tracked)
    ref = None
    if config['reference_tree'] is not None:
        ref = resolve(config['reference_tree'], base)
        check_tree(ref, ids)
        inputs.append(file_info(ref))
    # The launcher runs its children as "python" from its own installation.
    # Use a fresh copy, absolute interpreter and a matching nested interpreter.
    python = runtime.tool('python')
    nested = shutil.which('python', path=':'.join(runtime.value['path_entries']))
    if not nested or not Path(nested).samefile(python):
        raise PipelineError('Runtime PATH must resolve python to the bound ROADIES interpreter')
    native = dict(settings, GENOMES='assemblies', OUT_DIR='output_files', ALL_OUT_DIR='converge_files',
                  REFERENCE='comparison.nwk' if ref else None, REF_DIR=None, GROUP_CSV='', SCORES='HOXD55.q')
    args = ['run_roadies.py', '--cores', str(cpus), '--mode', config['mode'], '--config', 'config/config.yaml']
    if not config['converge']:
        args.append('--noconverge')
    if config['deep']:
        args.append('--deep')
    execution = roadies_preflight.bind(runtime, config['mode'], cpus, settings['NUM_INSTANCES'])
    sampler_path=root/roadies_preflight.SAMPLER
    execution['sampler']={'path':str(sampler_path),'sha256':sha256(sampler_path)}
    review = dict(execution=execution, dataset_id=config['dataset_id'], mode=config['mode'], mask_status=config['mask_status'],
                  resources=config['resources'], config=native, command=[python, *args],
                  genomes=rows, versions=config['tool_versions'], probes=config['version_probes'], comparison=str(ref) if ref else None,
                  checkpoint_dir=str(checkpoint_dir) if checkpoint_dir else None,
                  input_hashes={x['path']:x['sha256'] for x in inputs[1:]},
                  product='unrooted_species_tree', strategy='native_de_novo_uniform_sampling')
    if config['approval_sha256'] is not None and config['approval_sha256'] != digest(review):
        raise PipelineError('ROADIES plan changed. Preview again before running')
    return dict(review=review, files=files, root=root, ref=ref, checkpoint_dir=checkpoint_dir)


def checkpoint_identity(config,base,inputs,code,data):
    by_path={record['path']:record for record in inputs}
    manifest=resolve(config['genomes'],base)
    stable_config=dict(config)
    stable_config['approval_sha256']=None
    stable_config['genomes']='genomes.tsv'
    stable_config['runtime_file']='runtime.json'
    stable_config['roadies_root']='ROADIES'
    stable_config.pop('resources',None)
    reference_hash=None
    if data['ref']:
        reference_hash=by_path[str(data['ref'])]['sha256']
    stable_config['reference_tree']=None
    native_genomes=[]
    for row in data['review']['genomes']:
        native_genomes.append(dict(sample=row['sample'],sha256=by_path[row['genome_fasta']]['sha256'],
                                   summary=row['summary']))
    relevant_inputs=[dict(size=x['size'],sha256=x['sha256']) for x in inputs
                     if x['path']!=str(manifest) and x is not inputs[0]]
    tool_hashes={name:value['sha256'] for name,value in data['review']['execution']['tools'].items()}
    sampler_hash=data['review']['execution']['sampler']['sha256']
    payload=dict(config=stable_config,reference_tree_sha256=reference_hash,
                 inputs=relevant_inputs,code=[dict(size=x['size'],sha256=x['sha256']) for x in code],
                 genomes=native_genomes,tools=tool_hashes,
                 sampler_sha256=sampler_hash,versions=config['tool_versions'],probes=config['version_probes'],
                 native_config=data['review']['config'])
    return digest(payload)


def run(work, data, runtime, config):
    review = data['review']
    atomic_json(work/'roadies_review.json', review)
    if config['approval_sha256'] is None:
        return dict(state='pending', review_sha256=digest(review))
    job = work/'native'
    job.mkdir()
    for f in data['files']:
        (job/f).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(data['root']/f, job/f)
    if data['ref']:
        shutil.copyfile(data['ref'], job/'comparison.nwk')
    # JSON is a YAML subset. The native convergence driver may rewrite this copy.
    atomic_json(job/'config/config.yaml', review['config'])
    if data['checkpoint_dir']:
        data['checkpoint_dir'].mkdir(parents=True,exist_ok=True)
    (job/'assemblies').mkdir()
    samples = []
    for row in review['genomes']:
        samples.append(row['sample'])
        with text_input(row['genome_fasta']) as src, (job/'assemblies'/(row['sample']+'.fa')).open('w', encoding='ascii') as dst:
            shutil.copyfileobj(src, dst)
    preflight=roadies_preflight.check(work, data, runtime)
    data['checkpoint_signature']=digest(dict(base=data.get('checkpoint_signature'),
                                             sampler=preflight['sampler_sha256'],
                                             libraries=preflight['library_sha256']))
    restored = roadies_preflight.restore(job/'converge_files', work, config, samples,
                                         data.get('checkpoint_signature'), data['checkpoint_dir'])
    if restored:
        atomic_json(work/'resume_checkpoint.json', restored)
    try:
        runtime.launch(review['command'], job, 'roadies')
    except Exception as exc:
        saved=None
        if config['converge']:
            try:
                saved=roadies_preflight.publish(job/'converge_files',data['checkpoint_dir'],samples,
                                                review['config']['GENE_COUNT'],review['config']['SUPPORT_THRESHOLD'],
                                                data.get('checkpoint_signature'))
            except Exception as checkpoint_error:
                saved={'checkpoint_error':str(checkpoint_error)}
        log=(job/'roadies.log').read_text(errors='replace') if (job/'roadies.log').exists() else str(exc)
        raise PipelineError('ROADIES native run failed: '+log[-2000:]+('\\nCheckpoint '+json.dumps(saved) if saved else '')) from exc
    if config['converge']:
        published=roadies_preflight.publish(job/'converge_files',data['checkpoint_dir'],samples,
                                            review['config']['GENE_COUNT'],review['config']['SUPPORT_THRESHOLD'],
                                            data.get('checkpoint_signature'))
        if published:
            atomic_json(work/'resume_checkpoint.json',dict(path=str(data['checkpoint_dir']/data['checkpoint_signature']),
                        signature=data['checkpoint_signature'],completed_iterations=published['completed_iterations'],
                        files_verified=len(published['files'])))
    current = job/'output_files'
    tree = current/'roadies.nwk'
    stats = current/'roadies_stats.nwk'
    unresolved = check_tree(tree, samples)
    file_info(stats)
    # During convergence the final tree combines ALL iterations, not just the last.
    if config['converge']:
        merged = job/'converge_files/master_gt.nwk'
        mapping = job/'converge_files/master_map.txt'
    else:
        merged = current/'genetrees/gene_tree_merged.nwk'
        mapping = current/'genes/mapping.txt'
    file_info(mapping)
    count = 0
    with merged.open() as handle:
        for line in handle:
            if line.strip():
                if not line.strip().endswith(';'):
                    raise PipelineError('Incomplete ROADIES gene tree record')
                count += 1
    if not count:
        raise PipelineError('ROADIES returned no gene trees')
    # Individual alignments belong to the current iteration only. They are not
    # coordinate windows, and are not necessarily represented in the merged set.
    loci = sorted((current/'genes').glob('*.fa.aln'))
    if loci:
        write_tsv(work/'current_alignments.tsv', ['path','bytes','evaluation_state'],
                  (dict(path=p.relative_to(work).as_posix(), bytes=p.stat().st_size,
                        evaluation_state='pending') for p in loci))
    iteration_summary = roadies_preflight.evaluate(job/'converge_files' if config['converge'] else None,
                                                   samples, tree, merged, mapping, current/'roadies_stats.nwk',
                                                   review['config']['SUPPORT_THRESHOLD'], review['config']['GENE_COUNT'],
                                                   current/'samples/out.fa')
    if iteration_summary:
        atomic_json(work/'iteration_evaluation.json', iteration_summary)
        write_tsv(work/'iteration_summary.tsv', list(iteration_summary['iterations'][0]), iteration_summary['iterations'])
        sampling=[dict(iteration=row['iteration'],sampled_fragments=row['sampled_fragments'],
                       gene_trees=row['new_gene_trees'],cumulative_gene_trees=row['cumulative_gene_trees'],
                       sampled_to_tree_ratio=(round(row['new_gene_trees']/row['sampled_fragments'],6)
                                              if row['sampled_fragments'] else None))
                  for row in iteration_summary['iterations']]
        write_tsv(work/'sampling_summary.tsv',list(sampling[0]),sampling)
        branches=[]
        distances=[]
        for row in iteration_summary['iterations']:
            for split,support in json.loads(row['branch_support']).items():
                branches.append(dict(iteration=row['iteration'],split=split,local_posterior=support,
                                     high_support=support>=review['config']['SUPPORT_THRESHOLD']))
            if row['topology_rf_symmetric_difference'] is not None:
                distances.append(dict(iteration=row['iteration'],rf_symmetric_difference=row['topology_rf_symmetric_difference']))
        if branches: write_tsv(work/'branch_support.tsv',list(branches[0]),branches)
        if distances: write_tsv(work/'topology_distance.tsv',list(distances[0]),distances)
        atomic_json(work/'convergence_report.json',iteration_summary)
    products = dict(species_tree=tree, statistics=stats, gene_trees=merged, copy_map=mapping)
    for kind,name in [('iteration_evaluation','iteration_evaluation.json'),
                      ('iteration_summary','iteration_summary.tsv'),('sampling_summary','sampling_summary.tsv'),
                      ('branch_support','branch_support.tsv'),('topology_distance','topology_distance.tsv'),
                      ('evaluation','convergence_report.json'),('preflight','roadies_preflight.json'),
                      ('resume_checkpoint','resume_checkpoint.json')]:
        path=work/name
        if path.is_file(): products[kind]=path
    rows = [dict(dataset_id=config['dataset_id'], kind=kind, path=p.relative_to(work).as_posix(),
                 sha256=sha256(p), evaluation_state='pending') for kind,p in products.items()]
    write_tsv(work/'roadies_outputs.tsv', list(rows[0]), rows)
    return dict(state='complete', evaluation_state='pending', rooted=False, species=len(samples),
                gene_tree_records=count, current_alignment_files=len(loci), nonroot_polytomies=unresolved, manifest='roadies_outputs.tsv')
