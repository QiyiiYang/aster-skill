"""Shared L5 inputs, evidence checks, runtime bindings and atomic publication."""
from __future__ import annotations

import argparse
from io import StringIO
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import time

import Bio
from Bio import Phylo, SeqIO
import numpy as np

from workflow_io import (PipelineError, atomic_json, digest, file_info, output_hashes,
                         read_tsv, sha256, stage, write_tsv)
from wga_runtime import Runtime, config_file, integer, resolve, resources

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent/'scripts'))
from task_requirements import scope_runtime

FIELDS = {'schema_version','user_confirmed','reference','method','options','runtime_file',
          'resources','question','review'}
ASTRAL = {'astral4','astral4_int128','wastral','wastral_fixed_precise',
          'wastral_nni_precise','astral-pro3'}
SITE = {'caster-site','caster-pair','svdquartets'}


def check(ok, message):
    if not ok:
        raise PipelineError(message)


def keys(d, fields):
    expected = set(fields.split())
    check(isinstance(d, dict) and set(d) == expected, 'Expected exactly '+str(sorted(expected)))


def label(value):
    check(isinstance(value, str) and re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', value),
          f'Expected a simple identifier, got {value!r}')
    return value


def note(value):
    check(isinstance(value,str) and value.strip().lower() not in
          {'', 'unknown', 'pending', 'tbd', 'unconfirmed'}, 'Explicit review text is required')
    return value


def number(value, low=0):
    check(type(value) in (float,int) and math.isfinite(value) and value > low,
          f'Expected finite number above {low}')
    return value


def tips(tree):
    names = [label(t.name) for t in tree.get_terminals()]
    check(len(names) >= 4 and len(names)==len(set(names)), 'Need at least four distinct tips')
    for clade in tree.find_clades():
        check(len(clade.clades)!=1 and (clade.branch_length is None or
              math.isfinite(clade.branch_length) and clade.branch_length>=0),
              'Unary vertex or invalid branch length')
    return set(names)


def parse(line):
    check(line.endswith(';'), 'Expected one complete Newick tree')
    try:
        return Phylo.read(StringIO(line), 'newick')
    except Phylo.NewickIO.NewickError as exc:
        raise PipelineError('Malformed or multiple Newick trees') from exc


def table(path, rows):
    check(rows, 'Empty result table: '+path.name)
    write_tsv(path, list(rows[0]), rows)


def adjust(rows, method):
    check(method in ('BH','BY'), 'Select BH or BY')
    ordered = sorted(rows, key=lambda r:r['p'])
    n = len(rows)
    factor = sum(1/i for i in range(1,n+1)) if method=='BY' else 1
    q = 1.0
    for i in range(n,0,-1):
        row = ordered[i-1]
        check(0 <= row['p'] <= 1, 'Invalid probability')
        q = min(q, row['p']*n*factor/i)
        row['q'] = q


def positions(path, matrix=False, independent=False):
    cols = ['locus','reference_sequence','start0','end0']
    rows = read_tsv(path, cols + (['start1','end1'] if matrix else []))
    seen, last, cursor = set(), {}, 1
    for r in rows:
        name = label(r['locus'])
        check(name not in seen, 'Duplicate locus')
        seen.add(name)
        chrom = label(r['reference_sequence'])
        a,b = int(r['start0']),int(r['end0'])
        check(0 <= a < b and a >= last.get(chrom,0), 'Unordered or overlapping coordinates')
        last[chrom] = b if independent else a+1
        if matrix:
            check(int(r['start1'])==cursor and int(r['end1'])>=cursor, 'Invalid matrix tiling')
            cursor = int(r['end1'])+1
    return rows


def sequences(path):
    data = {}
    for rec in SeqIO.parse(path,'fasta'):
        seq = str(rec.seq).upper()
        check(rec.id not in data and re.fullmatch('[ACGTRYSWKMBDHVN?-]+',seq)
              and re.search('[ACGT]',seq), 'Duplicate, empty or invalid DNA sequence: '+rec.id)
        data[label(rec.id)] = seq
    check(data and len(set(map(len,data.values())))==1,'Empty or ragged alignment')
    return data


def fasta(path, data):
    with path.open('w') as f:
        for k,v in data.items():
            f.write(f'>{k}\n{v}\n')


class Analysis:
    def __init__(self, cfg, base, module, out):
        self.cfg, self.base, self.module, self.out = cfg, base, module, out
        self.method,self.opt = cfg['method'],cfg['options']
        self.inputs, self.commands, self.releases = {}, [], {}
        self.cpus = cfg['resources']['cpus']
        self.timeout = cfg['resources']['timeout_seconds']
        ref = cfg['reference']
        keys(ref,'method tree origin receipt_sha256 outgroup')
        self.source = ref['method']
        check(self.source in ASTRAL|SITE|{'waster'}, 'Ineligible species-tree origin')
        if self.source=='waster':
            check(module=='L5-02' and self.method in {'dstar','dstar-branch','dstar-bpp'},
                  'WASTER bypasses L5-01 and has no coordinate or gene-tree route')
        note(ref['origin'])
        self.ref = self.file(ref['tree'])
        native_waster = self.source=='waster' and ref['receipt_sha256'] is not None
        if native_waster:
            self.waster_release(ref)
        elif ref['receipt_sha256'] is not None:
            result = self.release(self.ref.parent,ref['receipt_sha256'])
            filename = result['final_tree']
            method = result.get('method') or Path(filename).stem.replace('astral_pro','astral-pro3')
            check(method==self.source and filename==self.ref.name and
                  result.get('state',result.get('status'))=='complete', 'L4 method/tree mismatch')
        else:
            check(not (self.ref.parent/'complete.json').exists(), 'Pin the available L4 receipt')
        self.tree = parse(self.ref.read_text().strip())
        self.names = tips(self.tree)
        self.outgroup = ref['outgroup']
        if self.outgroup is not None:
            check(self.outgroup in self.names, 'Outgroup missing from reference')
        if native_waster:
            check(self.outgroup, 'Confirm the WASTER outgroup before rooting')
            self.tree.root_with_outgroup(self.outgroup)
            self.rooted()
        self.rerooted = native_waster
        self.identity = dict(method=self.source,tree_sha256=sha256(self.ref),outgroup=self.outgroup)

    def waster_release(self, ref):
        root = self.ref.parent.parent
        check(self.ref == root/'branch_lengths/branch_lengths.nw' and not self.out.is_relative_to(root),
              'Use the released WASTER branch-length tree and a separate output directory')
        marker = self.file(root/'complete.json')
        report = json.loads(marker.read_text())
        check(self.inputs[marker]['sha256']==ref['receipt_sha256'] and report['status']=='COMPLETE'
              and report['root_label'] in (None,ref['outgroup']), 'WASTER receipt or outgroup mismatch')
        final = self.file(root/'final/complete.json')
        branch = json.loads(self.file(root/'branch_lengths/complete.json').read_text())
        source = json.loads(final.read_text())
        check(source['result']['backbone_unchanged'] is True and
              branch['signature']['final_checkpoint']['sha256']==self.inputs[final]['sha256'] and
              branch['files'][self.ref.name]['sha256']==self.inputs[self.ref]['sha256'],
              'WASTER topology and branch-length checkpoints disagree')
        for filename in ('all.nw','all.snp.fa'):
            p = self.file(root/'final'/filename)
            check(source['files'][filename]['sha256']==self.inputs[p]['sha256']==
                  branch['signature']['inputs'][filename]['sha256'], 'Changed WASTER final file')
        if self.method!='dstar-bpp':
            check(self.file(self.opt['alignment'])==root/'final/all.snp.fa',
                  'Use the matching WASTER final SNP matrix')

    def rooted(self):
        check(self.outgroup and all(len(x.clades)==2 for x in self.tree.get_nonterminals())
              and any(t.is_terminal() and t.name==self.outgroup for t in self.tree.root.clades),
              'Supply a bifurcating reference rooted on the confirmed single outgroup')

    def file(self, path):
        p = resolve(str(path),self.base)
        check(not p.is_relative_to(self.out),'Keep inputs outside the output stage')
        if p not in self.inputs:
            self.inputs[p] = file_info(p)
        return p

    def release(self, directory, fingerprint):
        root = resolve(str(directory),self.base)
        check(not self.out.is_relative_to(root),'Output must be outside upstream release')
        p = self.file(root/'complete.json')
        obj = json.loads(p.read_text())
        check(self.inputs[p]['sha256']==fingerprint and obj['outputs']==output_hashes(root),
              'Upstream receipt or output mismatch')
        self.releases[root] = obj['outputs']
        return obj['result']

    def genes(self, spec, complete=False):
        if 'release' in spec:
            keys(spec,'release receipt_sha256')
            root = resolve(spec['release'], self.base)
            info = self.release(root,spec['receipt_sha256'])
            check(info['copy_state']=='single' and info['gate'] in ('normal','warning') and
                  info==json.loads((root/'handoff.json').read_text()), 'Need a released single-copy set')
            rows = read_tsv(root/'decisions.tsv',['locus','decision','review'])
            ids = [r['locus'] for r in rows if r['decision']=='keep']
            check(len(ids)==info['kept'] and all(r['review']==info['review'] for r in rows),
                  'Inconsistent L3-05 release')
            p = self.file(root/'all_gene_trees.nwk')
            check(sha256(p)==info['tree_sha256'], 'Tree list changed')
        else:
            keys(spec,'trees loci single_copy_review')
            note(spec['single_copy_review'])
            p = self.file(spec['trees'])
            check(not (p.parent/'complete.json').exists(),'Bind the reviewed L3-05 release')
            ids = [r['locus'] for r in read_tsv(self.file(spec['loci']),['locus'])]
        lines = [s.strip() for s in p.read_text().splitlines() if s.strip()]
        check(len(lines)==len(ids)==len(set(ids)) and ids, 'Locus IDs must match trees one-to-one')
        union = set()
        for loc,line in zip(ids,lines):
            label(loc)
            names = tips(parse(line))
            check(names<=self.names and (not complete or names==self.names), 'Taxon mismatch: '+loc)
            union.update(names)
        check(union==self.names,'Gene trees do not cover all reference tips')
        return ids,lines

    def bind(self, aliases):
        path = self.file(self.cfg['runtime_file'])
        rt = Runtime(path,{}, {},self.timeout)
        rt.value = scope_runtime(rt.value,[self.module+':'+self.method])
        check(os.path.samefile(rt.value['tools']['python'],sys.executable),
              'Launch using the Python in runtime_file')
        self.tools = {k:rt.value['tools'][k] for k in ['python',*aliases]}
        rt.value['tools'] = self.tools
        for alias,exe in self.tools.items():
            check(os.access(exe,os.X_OK),'Not executable: '+alias)
            self.file(exe)
        self.rt = rt

    def run(self, alias, args, folder, stem='run', stdout=None):
        cmd = [self.tools[alias],*map(str,args)]
        self.commands.append(dict(cwd=str(folder.relative_to(self.work)),argv=cmd))
        self.rt.launch(cmd,folder,stem,stdout=stdout,timeout=self.remaining())

    def remaining(self):
        value = self.deadline-time.monotonic()
        check(value>0 and not self.rt.cancel.is_set(), 'Analysis cancelled or timed out')
        return value

    def execute(self, fn, resume):
        plan = dict(config=self.cfg,inputs=list(self.inputs.values()),output=str(self.out),
                    tools=self.tools,versions=self.rt.value['versions'],biopython=Bio.__version__,
                    numpy=np.__version__,module=self.module)
        signature = digest(plan)

        def action(work):
            self.work = work
            self.deadline = time.monotonic()+self.timeout
            atomic_json(work/'plan.json',plan)
            if self.rerooted:
                Phylo.write(self.tree,work/'reference.nwk','newick',format_branch_length='%1.15g')
            else:
                (work/'reference.nwk').write_bytes(self.ref.read_bytes())
            with self.rt:
                result = fn(work)
                self.remaining()
            check(all(file_info(p)==x for p,x in self.inputs.items()) and
                  all(output_hashes(p)==x for p,x in self.releases.items()),'Changed inputs or executable')
            result.update(module=self.module,method=self.method,reference=self.identity,
                          commands=self.commands,interpretation='review_required')
            atomic_json(work/'summary.json',result)
            return result

        if self.out.exists() and resume:
            receipt = json.loads((self.out/'complete.json').read_text())
            check(receipt['result']==json.loads((self.out/'summary.json').read_text()),'Damaged summary')
        return stage(self.out,signature,action,resume)


def main(module, methods, source):
    cli = argparse.ArgumentParser(description=module+' reviewed discordance analysis')
    cli.add_argument('--config',type=Path,required=True)
    cli.add_argument('--output-dir',type=Path,required=True)
    cli.add_argument('--resume',action='store_true')
    cli.add_argument('--allow-local',action='store_true')
    cli.add_argument('--validate-only',action='store_true')
    args = cli.parse_args()
    try:
        cfg = config_file(args.config,FIELDS)
        check(cfg['user_confirmed'] is True,'Obtain explicit confirmation first')
        note(cfg['question'])
        note(cfg['review'])
        check(cfg['method'] in methods and isinstance(cfg['options'],dict),'Unsupported method or options')
        out = args.output_dir.resolve()
        resources(cfg['resources'],out,args.allow_local or args.validate_only)
        a = Analysis(cfg,args.config.resolve().parent,module,out)
        for p in [source,__file__,ROOT/'workflow_io.py',ROOT/'wga_runtime.py',ROOT/'execution_context.py',
                  ROOT.parent/'scripts/runtime_binding.py',ROOT.parent/'scripts/task_requirements.py',
                  ROOT.parent/'environment-setup-wizard/dependencies.json',*sorted(ROOT.glob('l5_*.py'))]:
            a.file(p)
        a.file(args.config.resolve())
        fn = methods[a.method](a)
        check(callable(fn) and hasattr(a,'tools'), 'Missing runtime binding')
        if args.validate_only:
            print(json.dumps(dict(status='validated',method=a.method,tools=a.tools)))
        else:
            print(json.dumps(a.execute(fn,args.resume)))
        return 0
    except (OSError,ValueError,KeyError,TypeError,IndexError,AttributeError,
            subprocess.SubprocessError,OverflowError) as exc:
        print('ERROR: '+str(exc),file=sys.stderr)
        return 1
