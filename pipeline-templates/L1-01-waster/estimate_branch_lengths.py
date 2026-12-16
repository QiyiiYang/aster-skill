#!/usr/bin/env python3
"""Estimate ML branch lengths on a fixed WASTER topology; never search a new topology."""
from __future__ import annotations
import argparse,csv,math,os,re,shutil,subprocess,sys
from pathlib import Path
import numpy as np
from Bio import Phylo,SeqIO,__version__ as BIO_VERSION
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from workflow_io import PipelineError,atomic_json,digest,execute,file_info,stage,write_tsv
from execution_context import allocation_cpus,allocation_id,allocation_nodes


def read_tree(path,labels,lengths=False):
    trees=list(Phylo.parse(path,'newick'))
    if len(trees)!=1:raise PipelineError('Exactly one topology is required')
    tree=trees[0];tips=[c.name for c in tree.get_terminals()]
    if len(set(tips))!=len(tips) or set(tips)!=set(labels):raise PipelineError('Tree/alignment tip sets differ')
    if len(tree.root.clades) not in (2,3) or any(len(c.clades)!=2 for c in tree.get_nonterminals() if c is not tree.root):
        raise PipelineError('Fully resolved fixed topology required')
    if lengths and any(c.branch_length is None or not math.isfinite(c.branch_length) or c.branch_length<0
                       for c in tree.find_clades() if c is not tree.root):
        raise PipelineError('Every output edge needs a finite nonnegative branch length')
    return tree


def splits(tree,labels):
    full=set(labels);result=set()
    for c in tree.find_clades():
        side={x.name for x in c.get_terminals()};other=full-side
        if min(len(side),len(other))>1:result.add(tuple(sorted(min((side,other),key=lambda x:(len(x),sorted(x))))))
    return result


def inspect_alignment(path):
    labels=[];states=None
    for record in SeqIO.parse(path,'fasta'):
        if record.id!=record.description or not re.fullmatch(r'[A-Za-z0-9_.-]+',record.id) or record.id in labels:
            raise PipelineError('Unique whitespace-free WASTER tip labels required')
        sequence=str(record.seq).upper()
        if not sequence or set(sequence)-set('ACGTN?-'):raise PipelineError('Nonempty WASTER nucleotide rows required')
        if states is None:states=np.zeros(len(sequence),dtype=np.uint8)
        if len(states)!=len(sequence):raise PipelineError('Alignment widths differ')
        bases=np.frombuffer(sequence.encode('ascii'),dtype=np.uint8)
        if not any(c in sequence for c in 'ACGT'):raise PipelineError('All-missing row cannot estimate a terminal branch')
        for char,bit in zip('ACGT',(1,2,4,8)):states[bases==ord(char)] |= bit
        labels.append(record.id)
    if len(labels)<4:raise PipelineError('At least four distinct tips required')
    variable=(states>0)&((states&(states-1))!=0)
    return labels,states,variable


def validate_settings(a):
    if a.threads<1 or a.timeout<1 or a.seed<1:raise PipelineError('Positive threads, timeout and seed required')
    if allocation_nodes()!=1 or allocation_cpus() and a.threads>allocation_cpus():raise PipelineError('Single-node CPU allocation exceeded')
    if not allocation_id() and not a.allow_local:raise PipelineError('Use compute allocation; --allow-local for small reviewed runs')
    if not a.executable.is_absolute() or not os.access(a.executable,os.X_OK):raise PipelineError('Absolute executable required')
    if not re.fullmatch(r'\d+(?:\.\d+){1,3}',a.version):raise PipelineError('Pinned numeric tool version required')
    if not re.fullmatch(r'[A-Za-z][A-Za-z0-9+._{},=/-]*',a.model) or any(x in a.model.upper() for x in ('MFP','TEST','AUTO','MOOSE')):
        raise PipelineError('Explicit substitution model required, not automatic model/tree search')
    asc='+ASC' in a.model.upper()
    if asc!=(a.snp_treatment=='lewis_variable'):raise PipelineError('ASC model and explicit lewis_variable treatment must be selected together')
    if asc and ((a.engine=='iqtree' and '+ASC_LEWIS' in a.model.upper()) or
                (a.engine=='raxml-ng' and '+ASC_LEWIS' not in a.model.upper())):
        raise PipelineError('Use the selected engine\'s Lewis correction syntax')
    version=subprocess.run([str(a.executable),'--version'],capture_output=True,text=True,timeout=30)
    if version.returncode or not re.search(r'(?<![\d.])'+re.escape(a.version)+r'(?![\d.])',version.stdout+version.stderr):
        raise PipelineError('Pinned tool version mismatch')
    if a.engine=='iqtree' and int(a.version.split('.')[0])<3:raise PipelineError('IQ-TREE >=3 required to preserve identical tip membership')


def run(a):
    validate_settings(a)
    source=a.alignment.resolve(strict=True);topology=a.topology.resolve(strict=True);out=a.output_dir.resolve()
    if source==topology or source==out or topology==out:raise PipelineError('Separate source and output paths required')
    inputs=[file_info(p) for p in (source,topology,a.executable)]
    labels,states,variable=inspect_alignment(source)
    tree=read_tree(topology,labels);expected=splits(tree,labels)
    keep=variable if a.snp_treatment=='lewis_variable' else np.ones(len(states),dtype=bool)
    if not variable.any():raise PipelineError('No variable sites for branch-length estimation')
    code=[file_info(Path(__file__)),file_info(Path(__file__).resolve().parents[1]/'workflow_io.py'),
          file_info(Path(__file__).resolve().parents[1]/'execution_context.py')]
    plan=dict(engine=a.engine,version=a.version,model=a.model,snp_treatment=a.snp_treatment,
        threads=a.threads,seed=a.seed,timeout=a.timeout,biopython=BIO_VERSION,numpy=np.__version__,
        tips=labels,input_columns=len(states),variable_columns=int(variable.sum()),
        constant_observed_columns=int(((states>0)&~variable).sum()),all_missing_columns=int((states==0).sum()),
        output_columns=int(keep.sum()),topology_search=False,branch_units='model_substitutions_per_site',
        interpretation='Selected WASTER panel; not an unbiased genome-wide rate or divergence time. Lewis only conditions on variable sites, not k-mer/DB ascertainment.')
    signature=digest(dict(inputs=inputs,code=code,plan=plan,output=str(out)))
    def action(work):
        atomic_json(work/'branch_plan.json',dict(plan=plan,inputs=inputs,code=code))
        (work/'logs').mkdir();(work/'native').mkdir()
        alignment=work/'alignment.fa';fixed=work/'fixed.nw'
        with alignment.open('w') as handle:
            for record in SeqIO.parse(source,'fasta'):
                sequence=np.frombuffer(str(record.seq).upper().encode('ascii'),dtype=np.uint8)[keep].tobytes().decode('ascii')
                if not any(c in sequence for c in 'ACGT'):
                    raise PipelineError('Selected columns leave an all-missing tip; do not estimate an unsupported terminal branch')
                handle.write('>'+record.id+'\n')
                for start in range(0,len(sequence),80):handle.write(sequence[start:start+80]+'\n')
        # Preserve the original tree separately; do not reinterpret support as a length.
        shutil.copyfile(topology,work/'source_topology.nw')
        for c in tree.find_clades():
            c.branch_length=0.1 if c is not tree.root else None
            if not c.is_terminal():c.name=None
            c.confidence=None;c.comment=None
        Phylo.write(tree,fixed,'newick',format_branch_length='%1.10g')
        # Run-length encoded map: output positions -> original SNP-panel columns.
        edges=np.diff(np.r_[False,keep,False].astype(np.int8));starts=np.flatnonzero(edges==1);ends=np.flatnonzero(edges==-1)
        def mappings():
            cursor=0
            for start,end in zip(starts,ends):
                length=int(end-start)
                yield dict(input_start0=int(start),input_end0=int(end),output_start0=cursor,output_end0=cursor+length)
                cursor+=length
        write_tsv(work/'column_runs.tsv',['input_start0','input_end0','output_start0','output_end0'],mappings())
        prefix=work/'native/estimate'
        if a.engine=='iqtree':
            command=[str(a.executable),'-s',str(alignment),'-st','DNA','-te',str(fixed),'-m',a.model,
                '--keep-ident','-T',str(a.threads),'-seed',str(a.seed),'-pre',str(prefix)]
            result=Path(str(prefix)+'.treefile')
        else:
            command=[str(a.executable),'--evaluate','--msa',str(alignment),'--tree',str(fixed),'--model',a.model,
                '--opt-model','on','--opt-branches','on','--threads',str(a.threads),'--seed',str(a.seed),'--prefix',str(prefix)]
            result=Path(str(prefix)+'.raxml.bestTree')
        execute(command,work/'logs','estimate',a.timeout)
        observed=read_tree(result,labels,lengths=True)
        if splits(observed,labels)!=expected:raise PipelineError('Fixed WASTER topology changed; output rejected')
        for info in inputs+code:
            if file_info(info['path'])!=info:raise PipelineError('Source/tool/code changed during estimation')
        shutil.copyfile(result,work/'branch_lengths.nw')
        return dict(status='FIXED_TOPOLOGY_BRANCH_LENGTHS_COMPLETE',topology_unchanged=True,
                    tips=len(labels),columns=int(keep.sum()),engine=a.engine,model=a.model,
                    branch_units=plan['branch_units'],interpretation=plan['interpretation'],new_support=False,dated=False)
    return stage(out,signature,action,a.resume)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--alignment',type=Path,required=True);p.add_argument('--topology',type=Path,required=True)
    p.add_argument('--engine',choices=('iqtree','raxml-ng'),required=True)
    p.add_argument('--executable',type=Path,required=True);p.add_argument('--version',required=True)
    p.add_argument('--model',required=True)
    p.add_argument('--snp-treatment',choices=('uncorrected_panel','lewis_variable'),required=True)
    p.add_argument('--threads',type=int,required=True);p.add_argument('--seed',type=int,required=True)
    p.add_argument('--timeout',type=int,default=86400);p.add_argument('--output-dir',type=Path,required=True)
    p.add_argument('--resume',action='store_true');p.add_argument('--allow-local',action='store_true')
    try:result=run(p.parse_args())
    except (OSError,ValueError,KeyError,subprocess.SubprocessError) as exc:p.exit(1,'ERROR: '+str(exc)+'\n')
    print(__import__('json').dumps(result,sort_keys=True))


if __name__=='__main__':main()
