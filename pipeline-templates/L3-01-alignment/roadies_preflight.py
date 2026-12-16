"""Validate bound ROADIES tools, native products and recoverable iterations."""
import csv
from io import StringIO
import json
import math
import os
import re
from pathlib import Path
import shutil
import subprocess
import tempfile
import time
from Bio import Phylo
from workflow_io import PipelineError, atomic_json, sha256

SAMPLER=Path('workflow/scripts/sampling/build/sampling')

def bind(runtime, mode, cpus, instances):
    value=runtime.value
    env=value['env']
    prefix=str(Path(value['prefix']).resolve()) if value['prefix'] else str(Path(runtime.tool('python')).resolve().parent.parent)
    if mode!='fast':
        declared=env.get('CONDA_PREFIX')
        if declared and Path(declared).resolve()!=Path(prefix).resolve():
            raise PipelineError('PASTA CONDA_PREFIX conflicts with selected Python runtime')
        env['CONDA_PREFIX']=prefix
    if prefix:
        lib=str(Path(prefix)/'lib')
        if Path(lib).is_dir():
            entries=[x for x in env.get('LD_LIBRARY_PATH','').split(':') if x and x!=lib]
            env['LD_LIBRARY_PATH']=':'.join([lib,*entries])
    names=['snakemake','lastz_40','astral-pro3']
    names += ['mashtree'] if mode=='fast' else ['run_pasta.py','run_seqtools.py','mafft','raxml-ng' if mode=='accurate' else 'FastTree']
    tools={}
    for name in names:
        path=shutil.which(name,path=os.pathsep.join(value['path_entries']))
        if not path: raise PipelineError(f'Missing ROADIES {mode} executable: {name}')
        tools[name]=dict(path=path,sha256=sha256(path))
    return dict(tools=tools,prefix=prefix,library_path=env.get('LD_LIBRARY_PATH'),instances=instances,
                threads_per_instance=cpus//instances,cores=cpus)


PROBE=r"""
import json,shutil,subprocess,sys
from pathlib import Path
expected=json.loads(sys.argv[1])
for name,path in expected.items():
 actual=shutil.which(name)
 if not actual or not Path(actual).samefile(path): sys.exit(f'{name} PATH mismatch: {actual} != {path}')
sampler=Path(sys.argv[2])
if sys.platform.startswith('linux') and shutil.which('ldd'):
 with sampler.open('rb') as f: elf=f.read(4)==b'\\x7fELF'
 if elf:
  p=subprocess.run(['ldd',str(sampler)],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
  print(p.stdout,flush=True)
  if 'not found' in p.stdout: sys.exit('Unresolved sampler libraries')
p=subprocess.run([str(sampler),'--help'],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
print(p.stdout)
if p.returncode and not ('usage' in p.stdout.lower() or 'options' in p.stdout.lower()):
 sys.exit('ROADIES sampler failed its help probe')
"""


def check(work,data,runtime):
 sampler=data['root']/SAMPLER
 if not sampler.is_file() or not os.access(sampler,os.X_OK): raise PipelineError(f'Missing ROADIES sampler: {sampler}')
 expected={k:v['path'] for k,v in data['review']['execution']['tools'].items()}
 with tempfile.TemporaryDirectory(dir=work) as tmp:
  staged=Path(tmp)/SAMPLER;staged.parent.mkdir(parents=True);shutil.copy2(sampler,staged)
  try: runtime.launch([runtime.tool('python'),'-c',PROBE,json.dumps(expected),str(staged)],work,'roadies_preflight',timeout=45)
  except (subprocess.SubprocessError,OSError) as exc:
   log=(work/'roadies_preflight.log').read_text(errors='replace') if (work/'roadies_preflight.log').exists() else str(exc)
   raise PipelineError('ROADIES runtime preflight failed: '+log[-1600:]) from exc
 log=(work/'roadies_preflight.log').read_text(errors='replace')
 libraries={}
 for line in log.splitlines():
  match=re.search(r'=>\s+(/\S+)\s+\(',line)
  if match:
   path=Path(match.group(1))
   if path.is_file():
    checksum=sha256(path)
    libraries[path.name+':'+checksum]=checksum
 atomic_json(work/'roadies_preflight.json',dict(data['review']['execution'],sampler_sha256=sha256(sampler),
             library_sha256=libraries))
 return dict(sampler_sha256=sha256(sampler),library_sha256=libraries)


def _completed_rounds(root):
    good=[]
    for i in range(9):
        path=root/f'iteration_{i:02}.nwk'
        if not path.is_file():break
        try:_timepoint(root,i)
        except PipelineError:break
        required=[root/f'iteration_{i:02}_stats.nwk',
                  root/f'iteration_{i:02}/gene_tree_merged.nwk',
                  root/f'iteration_{i:02}/mapping.txt',
                  root/f'iteration_{i:02}/freqQuad.csv',
                  root/f'iteration_{i:02}/output_files/samples/out.fa']
        if any(not p.is_file() for p in required):break
        good.append(path)
    return good


def _checkpoint_files(root,good):
    keep=['time_stamps.csv','master_gt.nwk','master_map.txt']
    for p in good:keep.extend([p.name,p.stem+'_stats.nwk'])
    for i in range(len(good)):
        n=f'iteration_{i:02}'
        keep += [f'{n}/gene_tree_merged.nwk',f'{n}/mapping.txt',f'{n}/freqQuad.csv',
                 f'{n}/output_files/samples/out.fa']
    return keep


def _verify_checkpoint(folder,signature):
    receipt=json.loads((folder/'manifest.json').read_text())
    if receipt.get('signature')!=signature:raise PipelineError('ROADIES checkpoint signature mismatch')
    for name,digest in receipt.get('files',{}).items():
        path=folder/'converge_files'/name
        if not path.is_file() or sha256(path)!=digest:
            raise PipelineError(f'ROADIES checkpoint integrity failure: {name}')
    return receipt


def publish(root,checkpoint_dir,samples,initial,threshold,signature):
    if not checkpoint_dir or not signature or not root.is_dir():return None
    good=_completed_rounds(root)
    if not good:return None
    target=checkpoint_dir/signature
    previous=None
    if target.exists():
        prior=_verify_checkpoint(target,signature)
        old_count=prior.get('completed_iterations',0)
        if len(good)<old_count:return prior
        existing_files=prior.get('files',{})
        keep=_checkpoint_files(root,good)
        current_hashes={name:sha256(root/name) for name in keep if (root/name).is_file()}
        if len(good)==old_count and current_hashes==existing_files:return prior
        previous=checkpoint_dir/(signature+'.previous-'+str(time.time_ns()))
    final=root/good[-1].name;merged=root/'master_gt.nwk';mapping=root/'master_map.txt'
    stats=root/(good[-1].stem+'_stats.nwk')
    summary=evaluate(root,samples,final,merged,mapping,stats,threshold,initial)
    keep=_checkpoint_files(root,good)
    staging=Path(tempfile.mkdtemp(prefix='.'+signature+'.partial-',dir=checkpoint_dir))
    try:
        copied=staging/'converge_files'
        for name in keep:
            source=root/name
            if not source.is_file():raise PipelineError(f'Missing completed checkpoint payload: {source}')
            dest=copied/name;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(source,dest)
        hashes={name:sha256(copied/name) for name in keep}
        atomic_json(staging/'manifest.json',dict(signature=signature,completed_iterations=len(good),
                    iterations=summary['iterations'],files=hashes))
        if previous:target.rename(previous)
        try:staging.rename(target)
        except BaseException:
            if previous and previous.exists() and not target.exists():previous.rename(target)
            raise
    except BaseException:
        raise
    return _verify_checkpoint(target,signature)


def restore(target,work,config,samples,signature,checkpoint_dir):
    if not config['converge'] or not signature or not checkpoint_dir:return None
    source=checkpoint_dir/signature
    if not source.is_dir():return None
    receipt=_verify_checkpoint(source,signature)
    root=source/'converge_files';good=_completed_rounds(root)
    if len(good)!=receipt['completed_iterations']:
        raise PipelineError('ROADIES checkpoint iteration count does not match its receipt')
    initial=config['settings']['GENE_COUNT'];threshold=config['settings']['SUPPORT_THRESHOLD']
    temp_config=target.parent/'config/config.yaml'
    tree=root/good[-1].name;merged=root/'master_gt.nwk';mapping=root/'master_map.txt'
    stats=root/(good[-1].stem+'_stats.nwk')
    summary=evaluate(root,samples,tree,merged,mapping,stats,threshold,initial)
    for name in _checkpoint_files(root,good):
        source_file=root/name;dest=target/name
        dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(source_file,dest)
    # ROADIES mutates GENE_COUNT in memory/config beginning with its third iteration.
    native_config=json.loads(temp_config.read_text());native_config['GENE_COUNT']=initial
    atomic_json(temp_config,native_config)
    return dict(path=str(source),signature=signature,completed_iterations=len(good),
                validated_rounds=summary['iterations'],files_verified=len(receipt['files']))


def evaluate(root,samples,final_tree,merged,mapping,stats_tree,threshold=.95,initial_gene_count=None,sample_fasta=None):
    """Validate ROADIES products and summarize completed native convergence rounds."""
    final = Phylo.read(final_tree, 'newick')
    tips = [c.name for c in final.get_terminals()]
    if len(tips) != len(samples) or set(tips) != set(samples):
        raise PipelineError('Final ROADIES tree tips differ from the input species')
    stat = Phylo.read(stats_tree, 'newick')
    if {c.name for c in stat.get_terminals()} != set(samples):
        raise PipelineError('ROADIES statistics tree tips differ from inputs')
    trees = list(Phylo.parse(merged, 'newick'))
    if not trees:
        raise PipelineError('ROADIES returned no gene trees')
    mapped = {}
    for line in Path(mapping).read_text().splitlines():
        fields = line.split()
        if len(fields) != 2:
            raise PipelineError('Malformed ROADIES copy map')
        copy, species = fields
        if species not in samples or (copy in mapped and mapped[copy] != species):
            raise PipelineError('Invalid or inconsistent ROADIES copy map')
        mapped[copy] = species
    observed = set()
    for gene in trees:
        for leaf in gene.get_terminals():
            if leaf.name not in mapped:
                raise PipelineError(f'Gene tree leaf missing from copy map: {leaf.name}')
            observed.add(mapped[leaf.name])
    if observed != set(samples):
        raise PipelineError('Cumulative copy map does not cover every input species')

    if root is None:
        sampled=sum(line.startswith('>') for line in Path(sample_fasta).open()) if sample_fasta and Path(sample_fasta).is_file() else None
        return dict(iterations=[dict(iteration=1,sampled_fragments=sampled,new_gene_trees=len(trees),
                                     cumulative_gene_trees=len(trees),high_support_percent=None,
                                     topology_rf_symmetric_difference=None,branch_support='{}')],
                    final_gene_trees=len(trees),single_iteration=True,
                    sampled_to_tree_ratio=(round(len(trees)/sampled,6) if sampled else None),
                    conclusion='Single-run mode. Native iterative convergence was not requested.')
    history = []
    previous_splits = None
    cumulative = 0
    initial = int(initial_gene_count or json.loads((root.parent/'config/config.yaml').read_text())['GENE_COUNT'])
    for i, newick in enumerate(_completed_rounds(root)):
        number = int(newick.stem.removeprefix('iteration_'))
        if number != i:
            raise PipelineError('ROADIES iteration history has a gap')
        tree_path = root/newick.stem/'gene_tree_merged.nwk'
        map_path = root/newick.stem/'mapping.txt'
        freq_path = root/newick.stem/'freqQuad.csv'
        required = [tree_path, map_path, freq_path, root/(newick.stem+'_stats.nwk')]
        if any(not p.is_file() for p in required):
            raise PipelineError(f'Incomplete ROADIES iteration checkpoint: {newick.stem}')
        round_trees = list(Phylo.parse(tree_path, 'newick'))
        sample_fasta = root/newick.stem/'output_files/samples/out.fa'
        if not sample_fasta.is_file():
            raise PipelineError(f'Missing sampled FASTA for iteration {i+1}')
        with sample_fasta.open() as handle:
            sampled = sum(line.startswith('>') for line in handle)
        expected_sampled = initial * (2 ** max(0, i-1))
        if sampled != expected_sampled:
            raise PipelineError(f'Iteration {i+1} sampled {sampled} fragments, expected {expected_sampled}')
        cumulative += len(round_trees)
        if cumulative > len(trees):
            raise PipelineError('Iteration tree totals exceed cumulative trees')
        individual = Phylo.read(newick, 'newick')
        round_tips = [c.name for c in individual.get_terminals()]
        if len(round_tips) != len(samples) or set(round_tips) != set(samples):
            raise PipelineError(f'Iteration {i+1} tips differ from input species')
        qrows = list(csv.reader(StringIO(freq_path.read_text()), delimiter='\t'))
        if len(qrows) % 3 or any(len(row) < 4 for row in qrows):
            raise PipelineError(f'Malformed quartet support file for iteration {i+1}')
        support = [float(row[3]) for row in qrows[::3]]
        if any(not math.isfinite(x) or not 0 <= x <= 1 for x in support):
            raise PipelineError(f'Invalid quartet posterior probability in iteration {i+1}')
        if len(support) != max(0, len(samples)-3):
            raise PipelineError(f'Unexpected number of quartet supports for iteration {i+1}')
        splits = _splits(individual)
        if len(splits) != len(support) or sorted(round(x, 6) for x in splits.values()) != sorted(round(x, 6) for x in support):
            raise PipelineError(f'Iteration {i+1} support does not match its ASTRAL-Pro tree')
        high = 100.0*sum(x >= threshold for x in support)/len(support) if support else 100.0
        if round(high, 6) != round(float(_timepoint(root, i)[2]), 6):
            raise PipelineError(f'Iteration {i+1} support percentage differs from native convergence log')
        clade_sets = set(splits)
        rf = None if previous_splits is None else len(clade_sets ^ previous_splits)
        cumulative_hash = len(round_trees)
        elapsed = float(_timepoint(root, i)[4]) if len(_timepoint(root,i)) > 4 else None
        history.append(dict(iteration=i+1, sampled_fragments=sampled, new_gene_trees=cumulative_hash, quartet_support_count=len(support), elapsed_seconds=elapsed,
                            cumulative_gene_trees=cumulative, high_support_percent=high,
                            topology_rf_symmetric_difference=rf,
                            branch_support=json.dumps(splits, sort_keys=True)))
        previous_splits = clade_sets
    if not history:
        raise PipelineError('No complete ROADIES convergence rounds found')
    if cumulative != len(trees):
        raise PipelineError('Iteration tree totals differ from cumulative gene tree file')
    last=history[-1];previous=history[-2] if len(history)>1 else None
    final_round_tree=Phylo.read(root/f'iteration_{len(history)-1:02}.nwk','newick')
    if _splits(final)!=_splits(final_round_tree):raise PipelineError('Published ROADIES tree topology differs from the final accumulated round')
    if last['high_support_percent']==100:reason='all_internal_branches_high_support'
    elif previous and abs(last['high_support_percent']-previous['high_support_percent'])<1:reason='high_support_percent_stable'
    elif len(history)>=9:reason='native_iteration_limit'
    else:reason='native_completed'
    final_splits=_splits(final_round_tree)
    return dict(iterations=history, final_gene_trees=len(trees), native_stop_reason=reason,
                high_support_percentage_step=round(100/max(1,last['quartet_support_count']),6),
                topology_summary=dict(identical_all_rounds=all(x['topology_rf_symmetric_difference'] in (None,0) for x in history), cumulative_final_trees=len(trees)),
                caution='The native stopping rule summarizes changes in the high-support percentage. Inspect every branch and sampling stability before biological interpretation.',
                low_support_branches=[dict(split=k,local_posterior=v) for k,v in final_splits.items() if v < threshold])


def _splits(tree):
    all_tips = {c.name for c in tree.get_terminals()}
    out = {}
    for clade in tree.get_nonterminals():
        subset = frozenset(c.name for c in clade.get_terminals())
        complement = frozenset(all_tips-subset)
        # The root and terminal edges do not define an internal unrooted split.
        if len(subset) < 2 or len(complement) < 2:
            continue
        if (len(complement), tuple(sorted(complement))) < (len(subset), tuple(sorted(subset))):
            subset = complement
        label = ' + '.join(sorted(subset))
        try:
            out[label] = float(clade.confidence if clade.confidence is not None else clade.name)
        except (ValueError, TypeError):
            raise PipelineError('ROADIES iteration tree is missing branch support labels')
    return out


def _timepoint(root, iteration):
    for line in (root/'time_stamps.csv').read_text().splitlines():
        row = line.split(',')
        if len(row) >= 3 and row[0].isdigit() and int(row[0]) == iteration:
            return row
    raise PipelineError(f'Missing ROADIES timestamp for iteration {iteration}')
