#!/usr/bin/env python3
"""Reviewed tree sets to explicit ASTRAL variants and precision stages."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import sys
import subprocess
import time

from Bio import Phylo

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from workflow_io import PipelineError, atomic_json, digest, file_info, output_hashes, sha256, stage
from wga_runtime import Runtime, config_file, resolve, resources

FIELDS = {'schema_version', 'user_confirmed', 'input_dir', 'copy_state',
          'has_weights', 'astral_variant', 'wastral_mode', 'external_support',
          'runtime_file', 'tool_versions', 'version_probes', 'resources'}
VARIANTS = {'astral4', 'astral4_int128'}
MODES = {'none', 'standard', 'fixed_precise', 'nni_precise'}
INT128_TAXA_THRESHOLD = 5000
PRECISE_TAXA_THRESHOLD = 2000


def require(condition, message):
    if not condition:
        raise PipelineError(message)


def tree_tips(tree):
    tips, stack = [], [tree.root]
    while stack:
        clade = stack.pop()
        if clade.clades:
            stack.extend(clade.clades)
        else:
            tips.append(clade.name)
    require(len(tips) >= 4 and all(tips) and len(tips) == len(set(tips)),
            'Tree requires at least four distinct named tips')
    return set(tips)


def read_trees(path):
    try:
        with path.open(encoding='utf-8') as handle:
            for tree in Phylo.parse(handle, 'newick'):
                yield tree
    except (ValueError, Phylo.NewickIO.NewickError) as exc:
        raise PipelineError('Malformed Newick: '+str(path)) from exc


def one_tree(path, expected):
    trees = iter(read_trees(path))
    tree = next(trees, None)
    require(tree is not None and next(trees, None) is None,
            'Require exactly one output species tree: '+str(path))
    require(tree_tips(tree) == expected, 'Species-tree tips differ from input species')
    return tree


def splits(tree):
    """Unrooted bipartitions using integer bitsets and an iterative traversal."""
    names = sorted(tree_tips(tree))
    indices = {name: 1 << i for i, name in enumerate(names)}
    all_bits = (1 << len(names))-1
    masks, result = {}, set()
    stack = [(tree.root, False)]
    while stack:
        clade, visited = stack.pop()
        if not visited:
            stack.append((clade, True))
            stack.extend((child, False) for child in clade.clades)
            continue
        mask = indices[clade.name] if not clade.clades else 0
        for child in clade.clades:
            mask |= masks.pop(child)
        masks[clade] = mask
        size = mask.bit_count()
        if 1 < size < len(names)-1:
            result.add(min(mask, all_bits ^ mask))
    return result


def validate_config(cfg):
    require(cfg['user_confirmed'] is True, 'Confirm the complete analysis plan first')
    require(isinstance(cfg['copy_state'], str) and isinstance(cfg['wastral_mode'], str)
            and (cfg['astral_variant'] is None or isinstance(cfg['astral_variant'], str))
            and (cfg['external_support'] is None or isinstance(cfg['external_support'], str)),
            'Method and support selectors must be strings or the documented null values')
    require(cfg['copy_state'] in {'single', 'multi'}, 'copy_state must be single or multi')
    require(type(cfg['has_weights']) is bool, 'has_weights must be a boolean')
    require(cfg['wastral_mode'] in MODES, 'Choose an explicit wastral_mode')
    require(cfg['external_support'] in {None, 'ufboot', 'alrt'},
            'external_support must be null, ufboot or alrt')
    if cfg['copy_state'] == 'multi':
        require(cfg['astral_variant'] is None and cfg['wastral_mode'] == 'none'
                and cfg['has_weights'] is False and cfg['external_support'] is None,
                'Multi-copy uses ASTRAL-Pro3 with null astral_variant and no wASTRAL mode')
        return ['astral-pro3']
    require(cfg['astral_variant'] in VARIANTS, 'Choose astral4 or astral4_int128 explicitly')
    require(cfg['has_weights'] == (cfg['wastral_mode'] != 'none'),
            'has_weights and wastral_mode disagree')
    require(cfg['has_weights'] or cfg['external_support'] is None,
            'Unweighted inference does not accept external_support')
    tools = [cfg['astral_variant']]
    if cfg['has_weights']:
        tools.append('wastral')
    if cfg['wastral_mode'] in {'fixed_precise', 'nni_precise'}:
        tools.append('wastral_precise')
    return tools


def check_release(root, receipt):
    outputs = receipt.get('outputs')
    required = {'handoff.json', 'decisions.tsv', 'all_gene_trees.nwk', 'gene_to_species.tsv'}
    require(isinstance(outputs, dict) and required <= outputs.keys()
            and output_hashes(root) == outputs, 'L3-05 release changed or incomplete')


def inspect_inputs(cfg, base):
    root = resolve(cfg['input_dir'], base)
    trees, mapping = root/'all_gene_trees.nwk', root/'gene_to_species.tsv'
    inputs = [file_info(trees)]
    reviewed = (root/'handoff.json').exists()
    handoff = None
    if reviewed:
        handoff = json.loads((root/'handoff.json').read_text())
        receipt = json.loads((root/'complete.json').read_text())
        require(receipt['result'] == handoff and handoff['copy_state'] == cfg['copy_state']
                and handoff['gate'] in {'warning', 'normal'}
                and type(handoff['informative']) is int and handoff['informative'] > 0,
                'Invalid L3-05 release, tree count or copy state')
        for path, field in ((trees, 'tree_sha256'), (mapping, 'map_sha256')):
            require(sha256(path) == handoff[field], 'L3-05 tree list or mapping changed')
        check_release(root, receipt)
        inputs.extend(file_info(root/name) for name in ('handoff.json', 'complete.json'))
        require(cfg['external_support'] is None, 'L3-05 supplies support units; external_support must be null')
    else:
        require(not any((root/name).exists() for name in
                        ('gene_trees.tsv', 'support.json', 'decisions.tsv', 'complete.json')),
                'Use a reviewed L3-05 release for L3-04 trees')
    gene_map = {}
    if reviewed or cfg['copy_state'] == 'multi':
        inputs.append(file_info(mapping))
        for line in mapping.read_text().splitlines():
            fields = line.split('\t')
            require(len(fields) == 2 and all(fields) and fields[0] not in gene_map,
                    'Require unique headerless gene-to-species mapping')
            gene_map[fields[0]] = fields[1]
    support = []
    if cfg['has_weights']:
        flag = handoff['wastral_flag'] if reviewed else {'ufboot': '-S', 'alrt': '-L'}.get(cfg['external_support'])
        require(flag in {'-S', '-L'}, 'Weighted external trees require explicit support units')
        support = [flag]
    species, count, informative, max_leaves = set(), 0, 0, 0
    for tree in read_trees(trees):
        tips = tree_tips(tree)
        if gene_map:
            require(tips <= gene_map.keys(), 'Gene tree has unmapped tips')
            units = {gene_map[t] for t in tips}
        else:
            units = tips
        require(len(units) >= 4, 'Input tree has fewer than four species')
        if cfg['copy_state'] == 'single':
            require(units == tips, 'Single-copy tree labels must be species IDs')
        if support:
            scale = 100 if support == ['-S'] else 1
            stack = [tree.root]
            while stack:
                node = stack.pop()
                stack.extend(node.clades)
                require(node.branch_length is None or
                        (math.isfinite(node.branch_length) and node.branch_length >= 0),
                        'Weighted tree has invalid branch length')
                if node is not tree.root and node.clades:
                    require(node.confidence is not None and math.isfinite(node.confidence)
                            and 0 <= node.confidence <= scale,
                            'Weighted tree has missing or out-of-range internal support')
        count += 1
        # External sets must be reviewed independently. Count non-star trees;
        # the L3-05 release supplies the authoritative informative-family count.
        informative += bool(splits(tree))
        max_leaves = max(max_leaves, len(tips))
        species.update(units)
    require(count > 0, 'Require a nonempty input tree set')
    if reviewed:
        require(count == handoff['kept'], 'L3-05 retained tree count mismatch')
        informative = handoff['informative']
    require(informative > 0, 'Require at least one informative tree')
    if reviewed:
        minimum = handoff.get('min_informative_trees')
        require(minimum is None or (type(minimum) is int and minimum >= 1
                                   and informative >= minimum),
                'Reviewed set fails its confirmed minimum informative-tree count')
    warnings = ['Tree count alone does not establish adequacy; review taxon coverage, '
                'locus independence and information before inference']
    if cfg['copy_state'] == 'single' and len(species) > 5000 and cfg['astral_variant'] == 'astral4':
        warnings.append('More than 5000 species: astral4 integer overflow risk; consider astral4_int128')
    if cfg['has_weights'] and len(species) > 2000:
        warnings.append('More than 2000 species: standard wASTRAL precision risk, including first-stage topology')
    return dict(trees=trees, mapping=mapping, species=species, support=support,
                receipt=receipt if reviewed else None,
                inputs=inputs, metrics=dict(trees=count, informative=informative,
                species=len(species), max_gene_tree_leaves=max_leaves), warnings=warnings)


def check_precision_scope(cfg, metrics):
    """Keep expensive precision variants out of ordinary-size workflows."""
    if cfg['copy_state'] != 'single':
        return
    if cfg['astral_variant'] == 'astral4_int128':
        require(metrics['species'] > INT128_TAXA_THRESHOLD,
                'astral4_int128 is reserved for more than 5000 species; use astral4')
    if cfg['wastral_mode'] in {'fixed_precise', 'nni_precise'}:
        require(metrics['species'] > PRECISE_TAXA_THRESHOLD,
                'wastral_precise is reserved for more than 2000 species; use standard')


def infer(cfg, base, output, resume=False, allow_local=False):
    needed = validate_config(cfg)
    resources(cfg['resources'], output, allow_local)
    data = inspect_inputs(cfg, base)
    check_precision_scope(cfg, data['metrics'])
    runtime_path = resolve(cfg['runtime_file'], base)
    runtime = Runtime(runtime_path, cfg['tool_versions'], cfg['version_probes'],
                      cfg['resources']['timeout_seconds'])
    require(set(cfg['tool_versions']) == set(needed), 'Pin exactly the selected tools and their version probes')
    for name in needed:
        runtime.tool(name)
    common = Path(__file__).resolve().parents[1]
    provenance = data['inputs'] + runtime.track() + [file_info(Path(__file__))]
    provenance.extend(file_info(common/name) for name in
                      ('workflow_io.py', 'wga_runtime.py', 'execution_context.py'))
    signature = digest(dict(config=cfg, inputs=provenance))
    for warning in data['warnings']:
        print('WARNING: '+warning, file=sys.stderr)

    def action(work):
        started = time.monotonic()
        commands, outputs = [], {}
        with runtime:
            runtime.preflight(work, needed)

            def run(name, filename, extra=()):
                path = work/filename
                cmd = [runtime.tool(name), '-i', str(data['trees']), '-o', str(path),
                       '-t', str(cfg['resources']['cpus']), *extra]
                commands.append(cmd)
                remaining = cfg['resources']['timeout_seconds']-(time.monotonic()-started)
                require(remaining > 0, 'Total inference timeout exceeded')
                runtime.launch(cmd, work, path.stem, timeout=remaining)
                tree = one_tree(path, data['species'])
                outputs[filename] = sha256(path)
                return path, tree

            changed = None
            if cfg['copy_state'] == 'multi':
                final, _ = run('astral-pro3', 'astral_pro.nwk', ['-a', str(data['mapping'])])
            else:
                final, _ = run(cfg['astral_variant'], cfg['astral_variant']+'.nwk')
                if cfg['has_weights']:
                    guide, first = run('wastral', 'wastral.nwk', data['support'])
                    final = guide
                    mode = cfg['wastral_mode']
                    if mode in {'fixed_precise', 'nni_precise'}:
                        require(len(splits(first)) == len(data['species'])-3,
                                'High-precision stage requires a fully resolved first-stage tree')
                        fixed = mode == 'fixed_precise'
                        args = ['-C', '-c', str(guide)] if fixed else ['-g', str(guide), '-r', '0', '-s', '0']
                        final, second = run('wastral_precise',
                            'wastral_fixed_precise.nwk' if fixed else 'wastral_nni_precise.nwk',
                            [*data['support'], *args])
                        changed = splits(first) != splits(second)
                        require(not fixed or not changed, 'Fixed-topology precise stage changed topology')
            # Reject mutations of the released input or executable during inference.
            require([file_info(Path(x['path'])) for x in provenance] == provenance,
                    'Input, runtime or executable changed during inference')
            if data['receipt'] is not None:
                check_release(data['trees'].parent, data['receipt'])
        result = dict(state='complete', copy_state=cfg['copy_state'],
            astral_variant=cfg['astral_variant'], wastral_mode=cfg['wastral_mode'],
            metrics=data['metrics'], warnings=data['warnings'], commands=commands,
            topology_changed=changed, final_tree=final.name, outputs=outputs,
            elapsed_seconds=time.monotonic()-started)
        atomic_json(work/'summary.json', result)
        return result

    return stage(output, signature, action, resume)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, required=True)
    parser.add_argument('--output-dir', type=Path, required=True)
    parser.add_argument('--resume', action='store_true')
    parser.add_argument('--allow-local', action='store_true')
    args = parser.parse_args()
    try:
        cfg = config_file(args.config, FIELDS)
        result = infer(cfg, args.config.resolve().parent, args.output_dir.resolve(),
                       args.resume, args.allow_local)
        print(json.dumps(result))
        return 0
    except (PipelineError, OSError, ValueError, KeyError, subprocess.SubprocessError) as exc:
        print('ERROR: '+str(exc), file=sys.stderr)
        return 1


if __name__ == '__main__':
    raise SystemExit(main())
