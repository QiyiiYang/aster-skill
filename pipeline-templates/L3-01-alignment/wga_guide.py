"""Prepare reviewed genome guides for Progressive Cactus and MULTIZ/ROAST."""
from __future__ import annotations

import io
import json
import math
from pathlib import Path
import re

from Bio import Phylo
from Bio.Phylo.Newick import Clade

from workflow_io import PipelineError, atomic_json, digest, file_info, read_tsv, sha256
from wga_io import sample_names
from wga_runtime import resolve

FIELDS = {'tree', 'samples', 'source', 'targets', 'rooting', 'required_clades',
          'lengths', 'approval_sha256'}


def group(value, samples, minimum=1):
    if (not isinstance(value, list) or not all(isinstance(x, str) for x in value)
            or len(value) < minimum or len(set(value)) != len(value)
            or not set(value) < set(samples)):
        raise PipelineError('Expected a nonempty proper group of unique cohort names')
    return set(value)


def number(value):
    return type(value) in (int, float) and math.isfinite(value) and value > 0


def project(node, mapping, weighted):
    """Induce the cohort subtree. Suppress unary nodes, preserving path lengths."""
    if node.is_terminal():
        if node.name not in mapping:
            return None
        node.name = mapping[node.name]
    else:
        children = [project(c, mapping, weighted) for c in node.clades]
        node.clades = [c for c in children if c is not None]
        if not node.clades:
            return None
        if len(node.clades) == 1:
            child = node.clades[0]
            if weighted:
                child.branch_length += node.branch_length
            return child
        node.name = None
    node.confidence = node.comment = None
    return node


def reroot(root, outgroup, fraction, weighted):
    """Find either orientation of an edge split, independent of Newick display root."""
    edges = {}
    counts = {}
    for node in root.find_clades(order='postorder'):
        edges[node] = {c: c.branch_length for c in node.clades}
        for child in node.clades:
            edges[child][node] = child.branch_length
        counts[node] = (int(node.name in outgroup), 1) if node.is_terminal() else (
            sum(counts[c][0] for c in node.clades), sum(counts[c][1] for c in node.clades))
    k, n = counts[root]
    # Suppress the former degree-two root before splitting the complete edge.
    if len(root.clades) == 2:
        a, b = root.clades
        length = edges[a].pop(root) + edges[b].pop(root)
        edges[a][b] = edges[b][a] = length
        del edges[root]

    def orient(node, parent, length):
        children = [orient(c, node, d) for c, d in edges[node].items() if c is not parent]
        return Clade(branch_length=length, name=node.name, clades=children)

    for child in edges:
        if counts[child] not in ((k, k), (0, n-k)):
            continue
        # The only neighbour outside the original child subtree is its parent
        # (or its former sibling if we just suppressed the old root).
        parent = next(x for x in edges[child] if x not in child.clades)
        a, b = (child, parent) if counts[child] == (k, k) else (parent, child)
        length = edges[a][b]
        side = length * fraction if weighted else 0
        return Clade(clades=[orient(a, b, side), orient(b, a, length-side)])
    raise PipelineError('No edge separates the selected outgroup; review topology or outgroup')


def render(node, roast=False, root=True):
    if node.is_terminal():
        value = node.name
    else:
        value = '(' + (' ' if roast else ',').join(render(c, roast, False) for c in node.clades) + ')'
    if not roast and not root:
        if not math.isfinite(node.branch_length):
            raise PipelineError('Nonfinite length after subtree projection')
        value += ':' + repr(float(node.branch_length))
    return value


def prepare(config, base, inputs):
    targets = config['targets']
    if (not isinstance(targets, list) or not targets or
            any(t not in ('cactus', 'roast') for t in targets) or len(set(targets)) != len(targets)):
        raise PipelineError('Select cactus, roast or both, without duplicates')
    if config['source'] not in ('supplied', 'waster', 'single_copy_ml', 'user_topology'):
        raise PipelineError('Specify the reviewed tree source')
    weighted = 'cactus' in targets
    lengths = config['lengths']
    if weighted:
        if (not isinstance(lengths, dict) or set(lengths) != {'units', 'basis', 'branch_scale'}
                or lengths['units'] != 'substitutions_per_site' or not number(lengths['branch_scale'])
                or not isinstance(lengths['basis'], str) or not lengths['basis'].strip()):
            raise PipelineError('Cactus requires substitutions_per_site, length basis and positive branch_scale')
    elif lengths is not None:
        raise PipelineError('ROAST-only requires lengths=null; it consumes topology only')

    path = resolve(config['tree'], base)
    cohort = resolve(config['samples'], base)
    inputs.extend([file_info(path), file_info(cohort)])
    samples = sample_names(cohort)
    rows = read_tsv(cohort, ['sample'])
    mapping = {r.get('tree_tip', r['sample']): r['sample'] for r in rows}
    if len(samples) < 2 or len(mapping) != len(samples) or any(not x.strip() for x in mapping):
        raise PipelineError('Require at least two samples and a one-to-one tree_tip mapping')

    raw = path.read_text(encoding='utf-8-sig').strip()
    unrooted = re.search(r'\[\s*&U\s*\]', raw, re.I)
    if raw.count(';') != 1 or not raw.endswith(';') or (unrooted and config['rooting'] == {'mode':'keep'}):
        raise PipelineError('Supply one terminated Newick; explicitly unrooted trees require an outgroup')
    try:
        tree = Phylo.read(io.StringIO(raw), 'newick')
    except (ValueError, Phylo.NewickIO.NewickError) as exc:
        raise PipelineError('Malformed guide tree: '+str(exc)) from exc
    tips = [c.name for c in tree.get_terminals()]
    if not all(tips) or len(set(tips)) != len(tips):
        raise PipelineError('Expected unique, nonempty input tree tips')
    missing = set(mapping) - set(tips)
    if missing:
        raise PipelineError('Missing requested tree tips: '+', '.join(sorted(missing)))
    for node in tree.find_clades():
        if len(node.clades) == 1:
            raise PipelineError('Unary branches in the input guide require review')
        if node is tree.root or not weighted:
            node.branch_length = 0.0
        elif node.branch_length is None or not math.isfinite(node.branch_length) or node.branch_length < 0:
            raise PipelineError('Cactus requires finite nonnegative lengths; estimate on the fixed topology first')
    old_root = tree.root
    root = project(tree.root, mapping, weighted)
    root.branch_length = None
    rooting = config['rooting']
    if rooting != {'mode':'keep'}:
        if (not isinstance(rooting, dict) or set(rooting) != {'mode','outgroup','outgroup_fraction'}
                or rooting['mode'] != 'outgroup'):
            raise PipelineError('Confirm existing root or specify outgroup and outgroup_fraction')
        outgroup = group(rooting['outgroup'], samples)
        fraction = rooting['outgroup_fraction']
        if (weighted and not (number(fraction) and fraction < 1)) or (not weighted and fraction is not None):
            raise PipelineError('Specify a fraction in (0,1) for Cactus; null for ROAST-only')
        root = reroot(root, outgroup, fraction, weighted)

    if not isinstance(config['required_clades'], list):
        raise PipelineError('Confirm a list of required clades, including [] when none')
    for names in config['required_clades']:
        expected = group(names, samples, 2)
        if {c.name for c in root.common_ancestor(*names).get_terminals()} != expected:
            raise PipelineError('Required clade absent after rooting: '+', '.join(names))
    multifurcations = sum(len(c.clades) > 2 for c in root.find_clades())
    branches = [c.branch_length for c in root.find_clades() if c is not root]
    review = dict(dataset_id=config['dataset_id'], source=config['source'], targets=targets,
                  tree_sha256=inputs[-2]['sha256'], cohort_sha256=inputs[-1]['sha256'],
                  tip_to_sample=mapping, removed_tips=sorted(set(tips)-set(mapping)),
                  rooting=rooting, root_children=[sorted(t.name for t in c.get_terminals()) for c in root.clades],
                  required_clades=config['required_clades'], multifurcations=multifurcations,
                  lengths=lengths, warnings=[])
    if old_root is not root and rooting == {'mode':'keep'}:
        review['warnings'].append('Pruning removed the original root. Confirm the retained cohort MRCA as root.')
    if weighted:
        review['cactus_newick'] = render(root)+';'
        review['edge_range'] = [min(branches), max(branches)]
        if min(branches) == 0:
            review['warnings'].append('Zero length edges retained; review resolution and scale.')
        if config['source'] == 'waster':
            review['warnings'].append('Check SNP panel ascertainment and branch scale before using WASTER lengths.')
    if 'roast' in targets:
        if any('-' in name for name in samples):
            review['warnings'].append('ROAST cannot use hyphens. Agree on aliases in the cohort and pairwise MAFs.')
        elif multifurcations:
            review['warnings'].append('ROAST blocked by polytomies. Supply a reviewed binary topology.')
        else:
            review['roast_tree'] = render(root, roast=True)
    approval = config['approval_sha256']
    if approval is not None and approval != digest(review):
        raise PipelineError('Approval does not match the current guide review; repeat preview')
    if approval and 'roast' in targets and 'roast_tree' not in review and not weighted:
        raise PipelineError('ROAST cannot release this guide: '+review['warnings'][-1])
    return review


def publish(work, review, approval):
    atomic_json(work/'guide_review.json', review)
    result = dict(review_sha256=digest(review), state='pending', released=[])
    if not approval:
        return result
    if 'cactus_newick' in review:
        tree = work/'cactus.nwk'
        tree.write_text(review['cactus_newick']+'\n', encoding='utf-8')
        atomic_json(work/'guide_inputs.json', dict(dataset_id=review['dataset_id'],
                    tree_sha256=sha256(tree), approval_sha256=approval))
        result['released'].append('cactus')
    if 'roast_tree' in review:
        (work/'roast.tree').write_text(review['roast_tree']+'\n', encoding='utf-8')
        result['released'].append('roast')
    result['state'] = 'approved' if len(result['released']) == len(review['targets']) else 'partial'
    return result


def checked_guide(path, config, inputs):
    """Keep direct user Newick support; bind generated guides to their review."""
    if path.suffix != '.json':
        if path.name != 'cactus.nwk' or not path.with_name('guide_inputs.json').exists():
            return path
        handoff = path.with_name('guide_inputs.json')
    else:
        handoff = path
    review_path = handoff.with_name('guide_review.json')
    tree = handoff.with_name('cactus.nwk')
    inputs.extend([file_info(handoff), file_info(review_path)])
    receipt = json.loads(handoff.read_text(encoding='utf-8'))
    review = json.loads(review_path.read_text(encoding='utf-8'))
    if (receipt['dataset_id'] != config['dataset_id'] or review['dataset_id'] != config['dataset_id']
            or receipt['approval_sha256'] != digest(review) or receipt['tree_sha256'] != sha256(tree)
            or review['cactus_newick'] != tree.read_text().strip()
            or review['lengths']['branch_scale'] != config['branch_scale']):
        raise PipelineError('Guide review, dataset, tree or branch scale changed')
    return tree
