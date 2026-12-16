#!/usr/bin/env python3
"""QC review -> explicit DB selection -> backbone -> one combined constrained tree.

Python 3.10+, Biopython, fastp, BBMerge and WASTER. No automatic submission,
contamination diagnosis from Q30, or unreviewed exclusion of biological samples.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import csv
from contextlib import contextmanager
import gzip
import json
import os
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile
import time

import prepare_reads as prep
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from execution_context import allocation_id, allocation_cpus


def bio():
    try:
        from Bio import Phylo, SeqIO
    except ImportError as exc:
        raise prep.PreparationError('Biopython is required for FASTA/Newick validation') from exc
    return Phylo, SeqIO


def table(path, required):
    with Path(path).open(encoding='utf-8-sig', newline='') as f:
        reader = csv.DictReader(f, delimiter='\t')
        if not required <= set(reader.fieldnames or []):
            raise prep.PreparationError(f'Missing columns in {path}: {sorted(required)}')
        rows = list(reader)
    if not rows or any(None in r or any(v is None for v in r.values()) for r in rows):
        raise prep.PreparationError(f'Empty or malformed TSV: {path}')
    return rows


def write_table(path, fields, rows, header=True):
    with path.open('w', encoding='utf-8', newline='') as f:
        writer = csv.writer(f, delimiter='\t', lineterminator='\n')
        if header:
            writer.writerow(fields)
        writer.writerows([[r[k] for k in fields] for r in rows])


def fingerprint(path):
    return {**prep.snapshot(Path(path)), 'sha256': prep.sha256(path)}


@contextmanager
def lock(root):
    root.mkdir(parents=True, exist_ok=True)
    marker = root/'.pipeline.lock'
    try:
        marker.mkdir()
    except FileExistsError as exc:
        raise prep.PreparationError(f'Worker lock exists: {marker}; inspect before removing a stale lock') from exc
    try:
        prep.atomic_json(marker/'owner.json', {'pid':os.getpid()})
        yield
    finally:
        (marker/'owner.json').unlink(missing_ok=True)
        marker.rmdir()


def checkpoint(dest, signature, action, resume, allow_empty=False):
    marker = dest/'complete.json'
    if dest.exists():
        if not resume or not marker.is_file():
            raise prep.PreparationError(f'Existing stage requires matching --resume: {dest}')
        result = json.loads(marker.read_text())
        if result['signature'] != signature:
            raise prep.PreparationError(f'Stale checkpoint: {dest}')
        for name, info in result['files'].items():
            if fingerprint(dest/name) != {**info, 'path':str(dest/name)}:
                raise prep.PreparationError(f'Changed checkpoint output: {dest/name}')
        print(f'SKIP {dest.name}', flush=True)
        return result['result']
    dest.parent.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix=f'.{dest.name}.partial-',dir=dest.parent))
    try:
        result, names = action(work)
        files = {}
        for name in names:
            f = work/name
            if not f.is_file() or (not allow_empty and not f.stat().st_size and f.suffix!='.log'):
                raise prep.PreparationError(f'Missing/nonempty stage output required: {f}')
            files[name] = fingerprint(f)
            files[name]['path'] = str(dest/name)
        prep.atomic_json(work/'complete.json',{'signature':signature, 'result':result, 'files':files})
        work.rename(dest)
        return result
    except BaseException as exc:
        prep.atomic_json(work/'failure.json',{'error':str(exc), 'signature':signature})
        raise


def execute(command, work, stem, timeout):
    prep.atomic_json(work/(stem+'.command.json'), command)
    with (work/(stem+'.log')).open('wb') as f:
        subprocess.run(command,cwd=work,stdin=subprocess.DEVNULL,stdout=f,stderr=subprocess.STDOUT,
                       check=True,timeout=timeout)
    text = (work/(stem+'.log')).read_text(encoding='utf-8',errors='replace')
    if any(s in text.lower() for s in ('error:', 'bad format!', 'unknown argument', 'std::bad_alloc')):
        raise prep.PreparationError(f'Tool reported an error: {work/(stem+".log")}')


def fasta(path, labels=None, informative=False):
    _, SeqIO = bio()
    seen, length, called, usable = set(), None, 0, 0
    purine = pyrimidine = None
    if informative:
        import numpy as np
    with Path(path).open() as f:
        for record in SeqIO.parse(f,'fasta'):
            name, seq = record.description, str(record.seq).upper()
            prep.clean_label(name,'FASTA name')
            if name in seen or not seq or any(c not in 'ACGTN?-' for c in seq):
                raise prep.PreparationError(f'Invalid SNP FASTA record: {path}')
            seen.add(name)
            if length is not None and length != len(seq):
                raise prep.PreparationError(f'SNP alignment lengths differ: {path}')
            length = len(seq)
            row_called = sum(seq.count(c) for c in 'ACGT')
            if not row_called:
                raise prep.PreparationError(f'SNP row is all missing: {name} in {path}')
            called += row_called
            if informative:
                if purine is None:
                    purine = np.zeros(length,dtype=np.uint8)
                    pyrimidine = np.zeros(length,dtype=np.uint8)
                nts = np.frombuffer(seq.encode('ascii'),dtype=np.uint8)
                np.minimum(2,purine+((nts==65)|(nts==71)),out=purine)
                np.minimum(2,pyrimidine+((nts==67)|(nts==84)),out=pyrimidine)
    if not seen or not called or (labels is not None and seen != set(labels)):
        raise prep.PreparationError(f'SNP matrix empty, all missing or labels differ: {path}')
    if informative:
        # Mirrors the supplied standard WASTER readAlignment eligibility filter.
        usable = int(np.count_nonzero((purine>=2)&(pyrimidine>=2)))
        if not usable:
            raise prep.PreparationError('No effective WASTER sites remain for the backbone')
    return {'labels':sorted(seen),'length':length,'called_bases':called,'effective_sites':usable}


def tree(path, labels):
    Phylo, _ = bio()
    trees = list(Phylo.parse(str(path),'newick'))
    if len(trees) != 1:
        raise prep.PreparationError('Expected one Newick tree')
    t = trees[0]
    got = [x.name for x in t.get_terminals()]
    if len(got) != len(set(got)) or set(got) != set(labels):
        raise prep.PreparationError(f'Tree leaf set differs: {path}')
    if any(len(x.clades) != 2 for x in t.get_nonterminals() if x is not t.root) or len(t.root.clades) not in (2,3):
        raise prep.PreparationError(f'Fully resolved backbone/tree required: {path}')
    return t


def splits(t, labels):
    keep = set(labels)
    result = set()
    for clade in t.find_clades():
        side = {x.name for x in clade.get_terminals()} & keep
        other = keep-side
        if len(side) > 1 and len(other) > 1:
            result.add(tuple(sorted(min((side,other),key=lambda s:(len(s),tuple(sorted(s)))))))
    return result


def load_samples(path):
    rows = table(path, {'sample','taxon','kind'})
    seen = set()
    for row in rows:
        sample = prep.clean_label(row['sample'],'sample')
        if not all(c.isascii() and (c.isalnum() or c in '_.-') for c in sample) or sample in seen:
            raise prep.PreparationError('Duplicate or unsafe sample ID')
        seen.add(sample)
        prep.clean_label(row['taxon'],'taxon')
        if row['kind'] not in ('paired','fastq','genome'):
            raise prep.PreparationError('kind must be paired, fastq or genome')
        keys = ('r1','r2') if row['kind']=='paired' else ('path',)
        row['sources'] = {}
        for key in keys:
            p = Path(row.get(key,''))
            if not row.get(key):
                raise prep.PreparationError(f'Missing {key}: {sample}')
            p = (p if p.is_absolute() else path.parent/p).resolve(strict=True)
            if not p.is_file() or not p.stat().st_size:
                raise prep.PreparationError(f'Empty/non-file source: {p}')
            row['sources'][key] = prep.snapshot(p)
        if row['kind']=='paired' and row['sources']['r1']['path']==row['sources']['r2']['path']:
            raise prep.PreparationError('R1 and R2 are identical')
    return rows


def qc(args):
    rows = load_samples(args.samples.resolve(strict=True))
    evidence = {}
    if args.contamination:
        for row in table(args.contamination,{'sample','assessment','evidence'}):
            if row['sample'] in evidence or row['sample'] not in {r['sample'] for r in rows}:
                raise prep.PreparationError('Unknown/duplicate contamination sample')
            if row['assessment'] not in ('none','suspected','severe','unknown') or not row['evidence'].strip():
                raise prep.PreparationError('Contamination assessment needs a valid category and evidence')
            evidence[row['sample']] = row
    output = args.output_dir.resolve()
    records = []
    fastp = prep.executable(args.fastp) if any(r['kind']!='genome' for r in rows) else None
    config = {'script':prep.sha256(__file__), 'fastp':fingerprint(fastp) if fastp else None,
              'threads':args.threads,'min_length':args.min_length,'low_q30':args.low_q30,'low_retention':args.low_retention}
    with lock(output):
        for row in rows:
            dest = output/row['sample']
            signature = {'sample':row,'config':config,'contamination':evidence.get(row['sample'])}
            def action(work):
                names, metrics = [], {}
                if row['kind']=='genome':
                    _, SeqIO = bio()
                    source = Path(row['sources']['path']['path'])
                    opener = gzip.open if source.suffix=='.gz' else open
                    n, bases = 0,0
                    with opener(source,'rt') as f, (work/'input.fa').open('w') as out:
                        for rec in SeqIO.parse(f,'fasta'):
                            seq = str(rec.seq).upper()
                            if not seq or any(c not in 'ACGTURYSWKMBDHVN' for c in seq):
                                raise prep.PreparationError('Invalid reference FASTA')
                            n += 1; bases += len(seq)
                            out.write(f'>contig_{n}\n{seq}\n')
                    if not bases:
                        raise prep.PreparationError('Empty reference FASTA')
                    metrics = {'contigs':n,'bases':bases}
                    names = ['input.fa']
                else:
                    first = 'r1' if row['kind']=='paired' else 'path'
                    cmd = [fastp,'-i',row['sources'][first]['path'],'-o',str(work/'clean_R1.fq.gz'),
                           '--json',str(work/'fastp.json'),'--html',str(work/'fastp.html'),
                           '--thread',str(args.threads),'--length_required',str(args.min_length)]
                    names = ['clean_R1.fq.gz','fastp.json','fastp.html']
                    if row['kind']=='paired':
                        cmd += ['-I',row['sources']['r2']['path'],'-O',str(work/'clean_R2.fq.gz'),'--detect_adapter_for_pe']
                        names.append('clean_R2.fq.gz')
                    execute(cmd,work,'fastp',args.timeout)
                    report = json.loads((work/'fastp.json').read_text())
                    before,after = report['summary']['before_filtering'],report['summary']['after_filtering']
                    if before['total_reads'] <= 0 or after['total_reads'] <= 0:
                        raise prep.PreparationError('No reads before/after QC')
                    metrics = {'reads_before':before['total_reads'],'reads_after':after['total_reads'],
                               'retention':after['total_reads']/before['total_reads'],'q30_after':after['q30_rate']}
                for info in row['sources'].values():
                    if prep.snapshot(Path(info['path'])) != info:
                        raise prep.PreparationError('Raw input changed during QC')
                assessment = evidence.get(row['sample'],{'assessment':'unknown','evidence':'No taxonomic contamination assessment supplied'})
                reasons = []
                if assessment['assessment'] in ('severe','suspected'):
                    reasons.append('contamination_'+assessment['assessment'])
                if metrics.get('q30_after',1) < args.low_q30:
                    reasons.append('low_q30')
                if metrics.get('retention',1) < args.low_retention:
                    reasons.append('low_retention')
                return {'sample':row['sample'],'taxon':row['taxon'],'kind':row['kind'],'group':row.get('group',''),
                        'raw_sources':row['sources'],
                        'metrics':metrics,'contamination':assessment,
                        'recommendation':'query' if reasons else 'high_q','reasons':reasons},names
            result = checkpoint(dest,signature,action,args.resume)
            result['prepared_sources'] = json.loads((dest/'complete.json').read_text())['files']
            records.append(result)
        prep.atomic_json(output/'qc.json',{'config':config,'records':records})
        review = output/'review.tsv'
        if not review.exists():
            write_table(review,['sample','recommendation','contamination','evidence','decision','db','reason'],[
                {'sample':r['sample'],'recommendation':r['recommendation'],'contamination':r['contamination']['assessment'],
                 'evidence':r['contamination']['evidence'],'decision':'','db':'auto','reason':''} for r in records])
    print(f'QC_REVIEW_REQUIRED {review}: decisions are blank; no mode 2/3/4 has run',flush=True)


def select_database(high, count, prior, seed):
    rng = random.Random(seed)
    if prior:
        taxon_groups = defaultdict(set)
        for row in high:
            if row['db'] != 'no':
                taxon_groups[row['taxon']].add(row['group'])
        if any(len(names)!=1 or not next(iter(names)) for names in taxon_groups.values()):
            raise prep.PreparationError('Relationship prior requires consistent nonempty group per candidate species')
    chosen = [r for r in high if r['db']=='yes']
    represented = {r['taxon'] for r in chosen}
    # Prefer one available assembly per species, without duplicating dense samples.
    for row in sorted(high,key=lambda r:r['sample']):
        if row['kind']=='genome' and row['db']=='auto' and row['taxon'] not in represented:
            chosen.append(row); represented.add(row['taxon'])
    if len(chosen)>count:
        raise prep.PreparationError('Explicit DB inputs/reference genomes exceed db_species_count; increase it or revise decisions')
    candidates = defaultdict(list)
    for row in high:
        if row['db']!='no' and row['taxon'] not in represented:
            candidates[row['taxon']].append(row)
    if prior:
        groups = defaultdict(list)
        for taxon, rows in candidates.items():
            names = {r['group'] for r in rows}
            if len(names)!=1 or not next(iter(names)):
                raise prep.PreparationError('Relationship prior requires consistent nonempty group per candidate species')
            groups[next(iter(names))].append(taxon)
        while groups and len(chosen)<count:
            group = min(groups,key=lambda g:(sum(r['group']==g for r in chosen),g))
            options = sorted(groups[group])
            taxon = rng.choice(options)
            chosen.append(rng.choice(sorted(candidates[taxon],key=lambda r:r['sample'])))
            groups[group].remove(taxon)
            if not groups[group]:
                del groups[group]
    else:
        species = sorted(candidates)
        rng.shuffle(species)
        for taxon in species[:max(0,count-len(chosen))]:
            chosen.append(rng.choice(sorted(candidates[taxon],key=lambda r:r['sample'])))
    if not chosen:
        raise prep.PreparationError('No DB representatives selected')
    return chosen


def plan(args):
    qc_path = args.qc.resolve(strict=True)
    report = json.loads(qc_path.read_text())
    answers = json.loads(args.answers.read_text())
    if answers.get('confirmed_by_user') is not True or any(type(answers.get(k)) is not bool for k in ('reference_genomes','relationship_prior')):
        raise prep.PreparationError('User must answer both reference-genome/prior questions before database selection')
    decisions = table(args.decisions,{'sample','decision','db','reason'})
    decision_map = {r['sample']:r for r in decisions}
    if len(decision_map)!=len(decisions) or set(decision_map)!={r['sample'] for r in report['records']}:
        raise prep.PreparationError('Reviewed decisions must cover each QC sample exactly once')
    records = []
    for row in report['records']:
        d = decision_map[row['sample']]
        if d['decision'] not in ('high_q','query','omit') or d['db'] not in ('auto','yes','no'):
            raise prep.PreparationError('Fill every decision as high_q/query/omit, and db as auto/yes/no')
        if row['recommendation']=='query' and d['decision']=='high_q' and not d['reason'].strip():
            raise prep.PreparationError('Overriding a defer recommendation needs a recorded reason')
        if d['decision'] in ('query','omit') and d['db']=='yes':
            raise prep.PreparationError('Deferred/omitted samples cannot enter the shared DB')
        for info in row['raw_sources'].values():
            if prep.snapshot(Path(info['path']))!=info:
                raise prep.PreparationError('Raw source changed after QC; review a new QC run')
        for info in row['prepared_sources'].values():
            if fingerprint(Path(info['path']))!=info:
                raise prep.PreparationError('QC output changed; rerun/validate QC')
        records.append({**row,'decision':d['decision'],'db':d['db'],'decision_reason':d['reason']})
    high = [r for r in records if r['decision']=='high_q']
    queries = [r for r in records if r['decision']=='query']
    if len(high)<4:
        raise prep.PreparationError('At least four distinct high_q sample labels required for the backbone')
    if any(r['kind']=='genome' for r in high) and not answers['reference_genomes']:
        raise prep.PreparationError('Genome inputs conflict with user reference-genome answer')
    count = answers.get('db_species_count',16)
    seed = answers.get('seed',233)
    if type(count) is not int or count<1 or type(seed) is not int:
        raise prep.PreparationError('DB count must be a positive integer; seed must be integer')
    chosen = select_database(high,count,answers['relationship_prior'],seed)
    result = {'schema':1,'qc':fingerprint(qc_path),'decisions':fingerprint(args.decisions.resolve()),
              'answers':answers,'records':records,'db_samples':[r['sample'] for r in chosen],
              'high_q':[r['sample'] for r in high],'queries':[r['sample'] for r in queries],
              'sampled':len(chosen),'db_budget':count,'seed':seed}
    if args.output.exists():
        raise prep.PreparationError('Plan output already exists; choose a new path')
    args.output.parent.mkdir(parents=True,exist_ok=True)
    prep.atomic_json(args.output,result)
    print(f'PLAN_CREATED DB={len(chosen)} HIGH_Q={len(high)} QUERIES={len(queries)}; no inference executed')


def finalize_branch_lengths(out, local, settings, resume):
    """Run ML locally, archive all evidence, and checkpoint stable persistent outputs."""
    import estimate_branch_lengths as estimator
    sources={name:out/'final'/name for name in ('all.snp.fa','all.nw')}
    signature={'inputs':{name:fingerprint(path) for name,path in sources.items()},
               'final_checkpoint':fingerprint(out/'final/complete.json'),
               'executable':fingerprint(settings.executable),
               'settings':{k:str(v) if isinstance(v,Path) else v for k,v in vars(settings).items()},
               'estimator':fingerprint(Path(estimator.__file__)),
               'workflow_io':fingerprint(Path(__file__).resolve().parents[1]/'workflow_io.py'),
               'execution_context':fingerprint(Path(__file__).resolve().parents[1]/'execution_context.py')}
    def action(work):
        prep.atomic_json(work/'workflow_inputs.json',signature)
        node=local/'branch-estimation';node.mkdir()
        prep.free_space(node,2*sum(p.stat().st_size for p in sources.values()))
        for name,path in sources.items():
            shutil.copyfile(path,node/name)
            if prep.sha256(node/name)!=signature['inputs'][name]['sha256']:
                raise prep.PreparationError('Branch-length scratch staging copy differs')
        call=argparse.Namespace(**vars(settings),alignment=node/'all.snp.fa',topology=node/'all.nw',
                                output_dir=node/'result',resume=False)
        try:
            result=estimator.run(call)
        except BaseException:
            for failed in node.glob('.result.partial-*'):
                shutil.copytree(failed,work/failed.name)
            raise
        for path in (node/'result').iterdir():
            target=work/('estimator.complete.json' if path.name=='complete.json' else path.name)
            if path.is_dir():shutil.copytree(path,target)
            else:shutil.copy2(path,target)
        # The inner receipt documents the actual scratch run; only this outer
        # checkpoint is resumed after that disposable workspace has gone away.
        names=[str(p.relative_to(work)) for p in work.rglob('*') if p.is_file()]
        return result,names
    return checkpoint(out/'branch_lengths',signature,action,resume,allow_empty=True)


def run(args):
    data = json.loads(args.plan.read_text())
    if data.get('answers',{}).get('confirmed_by_user') is not True:
        raise prep.PreparationError('Plan lacks user-confirmed DB answers')
    if not allocation_id() and not args.allow_local:
        raise prep.PreparationError('Run inside SLURM; --allow-local is for explicit lightweight tests')
    if allocation_cpus() and args.threads>allocation_cpus():
        raise prep.PreparationError('Threads exceed SLURM allocation')
    import estimate_branch_lengths as estimator
    branch_settings=argparse.Namespace(engine=args.branch_engine,executable=args.branch_executable,
        version=args.branch_version,model=args.branch_model,snp_treatment=args.branch_snp_treatment,
        seed=args.branch_seed,threads=args.threads,timeout=args.timeout,allow_local=args.allow_local)
    # Validate the explicit choice/tool before high-memory DB work begins.
    estimator.validate_settings(branch_settings)
    binary = Path(prep.executable(args.waster))
    out = args.output_dir.resolve()
    if any(c.isspace() for c in str(out)):
        raise prep.PreparationError('WASTER output/work paths must not contain whitespace')
    bio()
    signature = {'plan':fingerprint(args.plan.resolve()),'waster':fingerprint(binary),
                 'script':prep.sha256(__file__),'prepare_script':prep.sha256(prep.__file__),
                 'execution_context':prep.sha256(Path(__file__).resolve().parents[1]/'execution_context.py'),
                 'threads':args.threads,'root':args.root,'timeout':args.timeout,
                 'heap':args.heap,'bbmerge':args.bbmerge,'java':args.java,'bbtools_jar':args.bbtools_jar}
    rows = {r['sample']:r for r in data['records'] if r['decision']!='omit'}
    high,queries,db_samples = data['high_q'],data['queries'],data['db_samples']
    if (len(rows)!=sum(r['decision']!='omit' for r in data['records']) or len(high)<4
        or len(high)!=len(set(high)) or len(queries)!=len(set(queries)) or set(high)&set(queries)
        or data.get('db_only') or set(high)|set(queries)!=set(rows) or not set(db_samples)<=set(high)
        or not db_samples or len(db_samples)!=len(set(db_samples)) or data['sampled']!=len(db_samples)
        or any(rows[s]['decision']!='high_q' for s in high)
        or any(rows[s]['decision']!='query' for s in queries)):
        raise prep.PreparationError('Plan cohort/DB partition inconsistent; regenerate reviewed plan')
    if args.root and args.root not in data['high_q']:
        raise prep.PreparationError('Root must be a high_q sample label')
    for row in rows.values():
        for info in row['prepared_sources'].values():
            if fingerprint(Path(info['path']))!=info:
                raise prep.PreparationError('Planned QC input changed')
    scratch_root = args.scratch_root.resolve(strict=True)
    if any(c.isspace() for c in str(scratch_root)) or out==scratch_root or out in scratch_root.parents:
        raise prep.PreparationError('Use a separate whitespace-free scratch root')
    with lock(out), tempfile.TemporaryDirectory(prefix='waster-',dir=scratch_root) as local_dir:
        run_plan = out/'run.json'
        if run_plan.exists():
            if json.loads(run_plan.read_text())!=signature:
                raise prep.PreparationError('Existing run belongs to a different plan, binary or configuration')
            if not args.resume:
                raise prep.PreparationError('Existing run requires --resume')
        else:
            if any(p.name!='.pipeline.lock' for p in out.iterdir()):
                raise prep.PreparationError('Non-empty output directory has no matching run signature')
            prep.atomic_json(run_plan,signature)
        if (out/'complete.json').exists():
            history = out/'history'/str(time.time_ns())
            history.mkdir(parents=True)
            (out/'complete.json').rename(history/'complete.json')
        local = Path(local_dir)
        inputs = {}
        # Stage sources once and preserve unique sample labels. I/O and queries are serial.
        for sample,row in rows.items():
            if row['kind']=='paired':
                prep_list = local/(sample+'.tsv')
                write_table(prep_list,['sample','r1','r2'],[{'sample':sample,
                            'r1':row['prepared_sources']['clean_R1.fq.gz']['path'],
                            'r2':row['prepared_sources']['clean_R2.fq.gz']['path']}])
                cmd = [sys.executable,prep.__file__,'bbmerge','--manifest',str(prep_list),
                       '--output-dir',str(out/'prepared'/sample),'--threads',str(args.threads),'--heap',args.heap,
                       '--bbmerge',args.bbmerge,'--timeout',str(args.timeout)]
                if args.bbtools_jar:
                    cmd += ['--java',args.java,'--bbtools-jar',args.bbtools_jar]
                if args.resume:
                    cmd.append('--resume')
                # Stable per-sample manifest path is required for prep resume signatures.
                prep_list_stable = out/'manifests'/(sample+'.tsv')
                prep_list_stable.parent.mkdir(parents=True,exist_ok=True)
                prep_list_stable.write_bytes(prep_list.read_bytes())
                cmd[cmd.index('--manifest')+1] = str(prep_list_stable)
                subprocess.run(cmd,check=True)
                source = out/'prepared'/sample/sample/'waster.fq'
            elif row['kind']=='genome':
                source = Path(row['prepared_sources']['input.fa']['path'])
            else:
                source = local/(sample+'.decoded.fq')
                with prep.fastq_file(Path(row['prepared_sources']['clean_R1.fq.gz']['path'])) as src, source.open('wb') as dst:
                    shutil.copyfileobj(src,dst,8*1024*1024)
                if not prep.inspect_fastq(source)[0]:
                    raise prep.PreparationError('Empty prepared FASTQ')
            target = local/(sample+('.fa' if row['kind']=='genome' else '.fq'))
            prep.free_space(local,source.stat().st_size)
            shutil.copyfile(source,target)
            if prep.sha256(target)!=prep.sha256(source):
                raise prep.PreparationError('Scratch staging copy differs')
            inputs[sample] = target
        def native(work,name, samples):
            p = work/name
            write_table(p,['label','path'],[{'label':s,'path':str(inputs[s])} for s in samples],header=False)
            return p
        common = ['-t',str(args.threads),'--seed',str(data['seed'])]
        if args.root:
            root_flags = ['--root',args.root]
        else:
            root_flags = []
        def build(work):
            listing = native(work,'ref.fa.tsv',data['db_samples'])
            execute([str(binary),'--mode','2','-i',str(listing),'-o',str(work/'patterns.db'),
                     '--sampled',str(data['sampled'])]+common,work,'mode2',args.timeout)
            database = work/'patterns.db'
            with database.open('rb') as stream:
                stream.seek(max(0,database.stat().st_size-4096))
                last = stream.read().split()[-1]
            if int(last)<=0:
                raise prep.PreparationError('DB has no SNP positions')
            return {'sampled':data['sampled']},['patterns.db','ref.fa.tsv','mode2.log','mode2.command.json']
        checkpoint(out/'db',signature,build,args.resume)
        shutil.copyfile(out/'db/patterns.db',local/'patterns.db')
        db = local/'patterns.db'
        def high_snps(work):
            listing = native(work,'high_q.tsv',data['high_q'])
            execute([str(binary),'--mode','3','-i',str(listing),'-o',str(work/'high_q.snp.fa'),
                     '--continue',str(db)]+common,work,'mode3',args.timeout)
            info = fasta(work/'high_q.snp.fa',data['high_q'],informative=True)
            return info,['high_q.tsv','high_q.snp.fa','mode3.log','mode3.command.json']
        matrix = checkpoint(out/'high_q/snps',signature,high_snps,args.resume)
        shutil.copyfile(out/'high_q/snps/high_q.snp.fa',local/'high_q.snp.fa')
        def high_tree(work):
            execute([str(binary),'--mode','4','-i',str(local/'high_q.snp.fa'),'-o',str(work/'high_q.nw')]+common+root_flags,
                    work,'mode4',args.timeout)
            tree(work/'high_q.nw',data['high_q'])
            return {'labels':data['high_q']},['high_q.nw','mode4.log','mode4.command.json']
        checkpoint(out/'high_q/tree',signature,high_tree,args.resume)
        shutil.copyfile(out/'high_q/tree/high_q.nw',local/'high_q.nw')
        backbone = tree(local/'high_q.nw',data['high_q'])
        completed = []
        for sample in data['queries']:
            def query_snps(work):
                listing = native(work,'single_query.fq.tsv',[sample])
                execute([str(binary),'--mode','3','-i',str(listing),'-o',str(work/'query.snp.fa'),
                         '--continue',str(db)]+common,work,'query.mode3',args.timeout)
                info = fasta(work/'query.snp.fa',[sample])
                if info['length'] != matrix['length']:
                    raise prep.PreparationError('Query SNP columns differ from the shared DB/backbone matrix')
                return info,['single_query.fq.tsv','query.snp.fa','query.mode3.log','query.mode3.command.json']
            checkpoint(out/'queries'/sample,signature,query_snps,args.resume)
            completed.append(sample)
        all_labels = data['high_q']+completed
        def place_all(work):
            sources = [out/'high_q/snps/high_q.snp.fa']+[
                out/'queries'/sample/'query.snp.fa' for sample in completed]
            with (work/'all.snp.fa').open('wb') as dst:
                for source in sources:
                    with source.open('rb') as src:
                        shutil.copyfileobj(src,dst,8*1024*1024)
                    dst.write(b'\n')
            fasta(work/'all.snp.fa',all_labels)
            prep.atomic_json(work/'assembly.json',{'inputs':[fingerprint(p) for p in sources],
                             'labels':all_labels,'query_order':completed})
            names = ['all.snp.fa','all.nw','assembly.json']
            if completed:
                execute([str(binary),'--mode','4','-i',str(work/'all.snp.fa'),'-o',str(work/'all.nw'),
                         '-C','-c',str(local/'high_q.nw')]+common+root_flags,work,'placement',args.timeout)
                names += ['placement.log','placement.command.json']
            else:
                shutil.copyfile(local/'high_q.nw',work/'all.nw')
            placed = tree(work/'all.nw',all_labels)
            if splits(placed,data['high_q']) != splits(backbone,data['high_q']):
                raise prep.PreparationError('Placement changed the induced high_q backbone topology')
            return {'queries':completed,'backbone_unchanged':True,'placement_skipped':not completed},names
        checkpoint(out/'final',signature,place_all,args.resume)
        lengths=finalize_branch_lengths(out,local,branch_settings,args.resume)
        prep.atomic_json(out/'complete.json',{'status':'COMPLETE','signature':signature,
                         'high_q':data['high_q'],'queries':completed,'placement_mode':'combined_queries',
                         'final_matrix':str(out/'final/all.snp.fa'),
                         'topology_tree':str(out/'final/all.nw'),
                         'branch_alignment':str(out/'branch_lengths/alignment.fa'),
                         'final_tree':str(out/'branch_lengths/branch_lengths.nw'),
                         'branch_lengths':lengths,'root_label':args.root or None,
                         'branch_tree_rooting':'unrooted; retain explicit root_label for downstream rooting'})
        print('PIPELINE_COMPLETE: WASTER final topology and fixed-topology ML branch lengths complete',flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='phase',required=True)
    q = commands.add_parser('qc')
    q.add_argument('--samples',type=Path,required=True)
    q.add_argument('--contamination',type=Path,required=True,help='Existing contamination evidence TSV; never inferred from fastp Q30')
    q.add_argument('--output-dir',type=Path,required=True)
    q.add_argument('--fastp',default='fastp')
    q.add_argument('--threads',type=int,default=1)
    q.add_argument('--min-length',type=int,default=36)
    q.add_argument('--low-q30',type=float,default=0.8)
    q.add_argument('--low-retention',type=float,default=0.5)
    q.add_argument('--timeout',type=float,default=3600)
    q.add_argument('--resume',action='store_true')
    p = commands.add_parser('plan')
    p.add_argument('--qc',type=Path,required=True)
    p.add_argument('--decisions',type=Path,required=True)
    p.add_argument('--answers',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    r = commands.add_parser('run')
    r.add_argument('--plan',type=Path,required=True)
    r.add_argument('--output-dir',type=Path,required=True)
    r.add_argument('--scratch-root',type=Path,required=True)
    r.add_argument('--waster',default='waster')
    r.add_argument('--branch-engine',choices=('iqtree','raxml-ng'),required=True)
    r.add_argument('--branch-executable',type=Path,required=True)
    r.add_argument('--branch-version',required=True)
    r.add_argument('--branch-model',required=True)
    r.add_argument('--branch-snp-treatment',choices=('uncorrected_panel','lewis_variable'),required=True)
    r.add_argument('--branch-seed',type=int,required=True)
    r.add_argument('--threads',type=int,default=1)
    r.add_argument('--root',default='')
    r.add_argument('--timeout',type=float,default=86400)
    r.add_argument('--bbmerge',default='bbmerge.sh')
    r.add_argument('--java',default='java')
    r.add_argument('--bbtools-jar')
    r.add_argument('--heap',default='1g')
    r.add_argument('--resume',action='store_true')
    r.add_argument('--allow-local',action='store_true')
    args = parser.parse_args()
    if getattr(args,'threads',1)<1 or getattr(args,'timeout',1)<=0:
        parser.error('threads and timeout must be positive')
    if allocation_cpus() and getattr(args,'threads',1)>allocation_cpus():
        parser.error('threads exceed SLURM allocation')
    if args.phase=='qc' and (not 0<=args.low_q30<=1 or not 0<=args.low_retention<=1 or args.min_length<1):
        parser.error('QC fractions must be in [0,1]; min-length must be positive')
    return {'qc':qc,'plan':plan,'run':run}[args.phase](args)


if __name__=='__main__':
    try:
        main()
    except (ValueError,OSError,subprocess.SubprocessError) as exc:
        print(f'ERROR: {exc}',file=sys.stderr)
        sys.exit(1)
