"""Native trimAl column selection, validated codon projection and original-column mapping."""
from __future__ import annotations
import math,re,subprocess
from pathlib import Path
from Bio import SeqIO
from workflow_io import PipelineError, atomic_json, execute, file_info

METHODS=('automated1','gappyout','strict','strictplus','nogaps','noallgaps','gap_threshold')


def prepare(args,inputs):
    if args.trimal is None or args.trimal_version is None or args.trimal_method is None:
        raise PipelineError('trimAl requires explicit absolute tool, pinned version and user-selected method')
    if not args.trimal.is_absolute(): raise PipelineError('Execution-host absolute trimAl path required')
    inputs.append(file_info(args.trimal))
    if args.trimal_method=='gap_threshold':
        if args.trimal_gap_threshold is None or not math.isfinite(args.trimal_gap_threshold) or not 0<=args.trimal_gap_threshold<=1:
            raise PipelineError('Manual trimAl gap threshold must be explicit and in [0,1]')
    elif args.trimal_gap_threshold is not None:
        raise PipelineError('Gap threshold applies only to gap_threshold method')
    result=subprocess.run([str(args.trimal),'--version'],capture_output=True,text=True,timeout=30)
    text=result.stdout+result.stderr
    legacy=re.search(r'\bv(\d+)\.(\d+)\.rev(\d+)\b',text)
    actual='.'.join(legacy.groups()) if legacy else None
    matched=actual==args.trimal_version or re.search(r'(?<![\d.])'+re.escape(args.trimal_version)+r'(?![\d.])',text)
    if result.returncode or not re.fullmatch(r'\d+(?:\.\d+){1,3}',args.trimal_version) or not matched:
        raise PipelineError('trimAl version does not match pinned runtime')
    return dict(trimal_version=args.trimal_version,trimal_method=args.trimal_method,
                trimal_gap_threshold=args.trimal_gap_threshold,version_probe=text)


def project(kept,kind,sample_of,codes,args,work,dataset,locus,protein_guide,fasta):
    source={identifier:protein_guide(seq,codes[sample_of[identifier]]) if kind=='cds' else
            ''.join('N' if c in 'N?X' else c for c in seq) for identifier,seq in kept}
    if kind=='cds' and args.trimal_method in ('automated1','strict','strictplus') and not any(
            set(seq)-set('ACGTURYSWKMBDHVNX-?') for seq in source.values()):
        raise PipelineError('Protein guide datatype is ambiguous for trimAl similarity scoring; choose a confirmed gap-only method')
    directory=work/'trimal_inputs'/dataset;directory.mkdir(exist_ok=True)
    input_path=directory/(locus+'.fasta');fasta(input_path,source.items())
    directory=work/'trimal_outputs'/dataset;directory.mkdir(exist_ok=True)
    target=directory/(locus+'.fasta');columns_file=directory/(locus+'.columns.txt')
    strategy=['-gt',str(args.trimal_gap_threshold)] if args.trimal_method=='gap_threshold' else ['-'+args.trimal_method]
    command=[str(args.trimal),'-in',str(input_path),'-out',str(target),'-fasta','-keepheader','-keepseqs','-colnumbering',*strategy]
    execute(command,work/'logs'/dataset,locus,args.timeout,stdout_path=columns_file)
    text=columns_file.read_text()
    matches=re.findall(r'^#ColumnsMap\s*\t([^\r\n]*)$',text,re.MULTILINE)
    if len(matches)!=1: raise PipelineError('One explicit trimAl #ColumnsMap report is required')
    payload=matches[0].strip()
    if payload and not re.fullmatch(r'\d+(?:\s*,\s*\d+)*',payload): raise PipelineError('Malformed trimAl column map')
    selected=[int(x.strip()) for x in payload.split(',')] if payload else []
    width=len(next(iter(source.values())))
    if selected!=sorted(set(selected)) or any(i>=width for i in selected):
        raise PipelineError('trimAl column map is duplicate, unordered or out of range')
    with target.open() as handle:records=list(SeqIO.parse(handle,'fasta'))
    ids=[r.id for r in records]
    if len(set(ids))!=len(ids) or set(ids)!=set(source): raise PipelineError('trimAl changed or omitted sequence IDs')
    for record in records:
        if str(record.seq).upper()!=''.join(source[record.id][i] for i in selected):
            raise PipelineError('trimAl residues disagree with explicit column selection')
    nt_columns=[3*i+j for i in selected for j in range(3)] if kind=='cds' else selected
    post=[(identifier,''.join(seq[i] for i in nt_columns)) for identifier,seq in kept]
    atomic_json(work/'column_maps'/dataset/(locus+'.columns.json'),dict(
        cleaner='trimal',guide_unit='amino_acid' if kind=='cds' else 'nucleotide',
        input_guide_width=width,selected_guide_columns0=selected,selected_nucleotide_columns0=nt_columns,
        input_nucleotide_width=len(kept[0][1]),output_nucleotide_width=len(nt_columns)))
    return post,nt_columns
