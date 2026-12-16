#!/usr/bin/env python3
"""Verified length prefilter -> MAFFT -> NT/codon MSAs pending L3-02 evaluation."""
from __future__ import annotations
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
from pathlib import Path
import re
import signal
import subprocess
import sys
import threading

from Bio import SeqIO, __version__ as BIO_VERSION
from Bio.Data import CodonTable
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from workflow_io import PipelineError, atomic_json, digest, execute, file_info, output_hashes, read_tsv, stage, write_tsv
from execution_context import allocation_cpus, allocation_id, allocation_nodes
from prefilter_sequences import load_locus, write_fasta

METHODS = {'linsi':['--localpair','--maxiterate','1000'],
           'ginsi':['--globalpair','--maxiterate','1000'],
           'einsi':['--genafpair','--maxiterate','1000'],
           'auto':['--auto'], 'fftns1':['--retree','1','--maxiterate','0'],
           'fftns2':['--retree','2','--maxiterate','0']}
DNA = frozenset('ACGTRYSWKMBDHVN')


def prepare_cds(records, sample_of, codes, terminal_stop):
    if terminal_stop!='retain':raise PipelineError('CDS stop symbols/codons are retained; migrate --terminal-stop strip to retain')
    guides, codons, stops = [], {}, {}
    for record in records:
        sequence = str(record.seq)
        if set(sequence.upper()) - DNA or len(sequence) % 3:
            raise PipelineError(f'CDS must be ungapped, in-frame DNA: {record.id}')
        sample = sample_of[record.id]
        if sample not in codes:
            raise PipelineError(f'Confirmed genetic code missing for sample: {sample}')
        table = CodonTable.unambiguous_dna_by_id[codes[sample]]
        if set(table.stop_codons) & set(table.forward_table):
            raise PipelineError('Context-dependent dual-coding translation tables need a separate explicit adapter')
        protein = str(Seq(sequence.upper()).translate(table=codes[sample]))
        stop = sequence[-3:] if protein.endswith('*') else ''
        if not protein:raise PipelineError(f'Empty translated protein: {record.id}')
        guides.append(SeqRecord(Seq(protein), id=record.id, description=record.id))
        codons[record.id] = [sequence[i:i+3] for i in range(0, len(sequence), 3)]
        stops[record.id] = stop
    return guides, codons, stops


def read_alignment(path, expected):
    with path.open() as handle:
        records = list(SeqIO.parse(handle, 'fasta'))
    identifiers = [record.id for record in records]
    if not records or len(set(identifiers)) != len(identifiers) or set(identifiers) != set(expected):
        raise PipelineError('Aligner changed, duplicated or omitted sequence IDs')
    if len({len(record.seq) for record in records}) != 1 or not records[0].seq:
        raise PipelineError('Aligner produced an empty or unequal-length MSA')
    result = {record.id:str(record.seq) for record in records}
    for identifier, source in expected.items():
        if result[identifier].replace('-', '').upper() != source.upper():
            raise PipelineError(f'Aligner changed residues/base order: {identifier}')
    return result


def project_codons(records, aligned, codons, stops, terminal_stop):
    outputs, mapping = [], {}
    append_stop = False  # Terminal codons now follow the same lossless projection as all codons.
    for record in records:
        identifier = record.id
        pieces, indices, cursor = [], [], 0
        for residue in aligned[identifier]:
            if residue == '-':
                pieces.append('---'); indices.append(None)
            else:
                if cursor >= len(codons[identifier]):
                    raise PipelineError('Protein/CDS projection exhausted source codons')
                pieces.append(codons[identifier][cursor]); cursor += 1; indices.append(cursor)
        if cursor != len(codons[identifier]):
            raise PipelineError('Protein/CDS projection left unused source codons')
        sequence = ''.join(pieces)
        expected = str(record.seq)
        if sequence.replace('-', '') != expected:
            raise PipelineError('Codon projection altered source CDS')
        outputs.append(SeqRecord(Seq(sequence), id=identifier, description=record.description))
        mapping[identifier] = dict(source_codon_indices=indices, terminal_stop=stops[identifier],
                                   terminal_stop_action=terminal_stop)
    return outputs, dict(terminal_stop_column_appended=append_stop, stop_policy='retain_all_source_codons',records=mapping)


def prefilter_inputs(root):
    receipt = json.loads((root/'complete.json').read_text())
    if output_hashes(root) != receipt['outputs']:
        raise PipelineError('Changed prefilter outputs/checkpoint')
    result = receipt['result']
    if (result.get('status') != 'LENGTH_PREFILTER_COMPLETE' or result.get('phase') != 'before_alignment'
            or result.get('min_distinct_samples') != 4 or result.get('min_length') not in (200,300)
            or result.get('length_basis') not in ('acgt','iupac') or result.get('evaluation_state') != 'pending'):
        raise PipelineError('A successful explicit prealignment length screen is required')
    rows = read_tsv(root/'alignment_inputs.tsv', ['locus','path','sequence_type','requires_mafft','evaluation_state'])
    seen, mapping = set(), {}
    for item in read_tsv(root/'sequence_map.tsv', ['locus','record_id','sample']):
        key=(item['locus'],item['record_id'])
        if key in mapping or not item['sample']:
            raise PipelineError('Invalid retained sequence/sample map')
        mapping[key]=item['sample']
    samples = {row['sample'] for row in read_tsv(root/'sample_map.tsv', ['sample'])}
    for row in rows:
        locus=row['locus']; path=Path(row['path'])
        if (not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*',locus) or locus in seen
                or path.resolve() != (root/'per_locus'/(locus+'.fasta')).resolve()
                or row['sequence_type']!='nucleotide' or row['requires_mafft']!='1' or row['evaluation_state']!='pending'):
            raise PipelineError('Invalid prefilter alignment handoff or stale absolute paths')
        seen.add(locus)
        records=load_locus(path)
        names={record.id for record in records}
        if {key[1] for key in mapping if key[0]==locus} != names:
            raise PipelineError('Retained sequence/sample map does not match FASTA')
        represented={mapping[(locus,name)] for name in names}
        if not represented <= samples or len(represented)<4:
            raise PipelineError('Prefilter cohort/four-distinct-sample contract violated')
    return rows,mapping,samples


def run(args):
    if not args.dataset_id.strip(): raise PipelineError('Explicit nonempty dataset ID required')
    if args.parallel_loci<1 or args.threads<args.parallel_loci or args.timeout<1:
        raise PipelineError('Require 1 <= parallel-loci <= threads and positive timeout')
    if allocation_nodes()!=1 or allocation_cpus() is not None and args.threads>allocation_cpus():
        raise PipelineError('Alignment resources exceed single-node allocation')
    if not allocation_id() and not args.allow_local:
        raise PipelineError('Use a compute allocation; --allow-local is for small tests')
    if args.sequence_kind=='cds':
        if args.genetic_codes is None:raise PipelineError('CDS requires confirmed per-sample genetic codes')
        if args.terminal_stop is None:args.terminal_stop='retain'
        if args.terminal_stop!='retain':raise PipelineError('Stop codons are retained; replace legacy --terminal-stop strip with retain')
    if args.sequence_kind=='nt' and (args.genetic_codes is not None or args.terminal_stop is not None):
        raise PipelineError('Genetic-code/terminal-stop options apply only to CDS')
    root=args.prefilter_dir.resolve(strict=True); output=args.output_dir.resolve()
    rows,mapping,samples=prefilter_inputs(root)
    inputs=[file_info(root/'complete.json')]+[file_info(root/name) for name in output_hashes(root)]
    codes={}
    if args.genetic_codes:
        for row in read_tsv(args.genetic_codes,['sample','genetic_code']):
            code=int(row['genetic_code'])
            if code not in CodonTable.unambiguous_dna_by_id or row['sample'] in codes:
                raise PipelineError('Unique samples and valid explicit translation tables required')
            codes[row['sample']]=code
        inputs.append(file_info(args.genetic_codes))
    if not args.mafft.is_absolute(): raise PipelineError('Provide an execution-host absolute MAFFT path')
    executable=str(args.mafft)
    inputs.append(file_info(args.mafft))
    probe=subprocess.run([executable,'--version'],capture_output=True,text=True,timeout=30)
    version_text=probe.stdout+probe.stderr
    if probe.returncode or not re.fullmatch(r'\d+(?:\.\d+){1,3}',args.mafft_version) or not re.search(r'(?<![\d.])'+re.escape(args.mafft_version)+r'(?![\d.])',version_text):
        raise PipelineError('MAFFT version does not match the pinned tool')
    code=[file_info(Path(__file__).with_name(name)) for name in ('alignment_pipeline.py','prefilter_sequences.py')]
    code += [file_info(Path(__file__).resolve().parents[1]/name) for name in ('workflow_io.py','execution_context.py')]
    plan=dict(sequence_kind=args.sequence_kind, method=args.method, threads=args.threads,
              parallel_loci=args.parallel_loci, threads_per_locus=args.threads//args.parallel_loci,
              timeout=args.timeout, terminal_stop=args.terminal_stop, genetic_codes=codes,
              dataset_id=args.dataset_id, mafft=executable, mafft_version=args.mafft_version,
              biopython=BIO_VERSION, output=str(output))
    signature=digest(dict(inputs=inputs,code=code,plan=plan))
    cancel=threading.Event()
    handlers={s:signal.signal(s,lambda *_:cancel.set()) for s in (signal.SIGTERM,signal.SIGINT)}
    def action(work):
        for name in ('alignments','logs','protein_inputs','protein_alignments','codon_maps'):
            (work/name).mkdir()
        atomic_json(work/'alignment_plan.json',dict(plan=plan,inputs=inputs,code=code,version_probe=version_text))
        validation=[]
        # Validate every selected locus before launching any aligner.
        for row in rows:
            records=load_locus(Path(row['path'])); locus=row['locus']
            if any(set(str(record.seq).upper())-DNA for record in records):
                raise PipelineError('Unaligned input must contain nucleotide IUPAC/N only; resolve gaps/?/X upstream')
            if args.sequence_kind=='cds':
                sample_of={r.id:mapping[(locus,r.id)] for r in records}
                guides,codons,stops=prepare_cds(records,sample_of,codes,args.terminal_stop)
                write_fasta(work/'protein_inputs'/(locus+'.faa'),guides)
                guide_by_id={g.id:str(g.seq) for g in guides}
                for record in records:
                    validation.append(dict(locus=locus,record_id=record.id,sample=sample_of[record.id],
                        genetic_code=codes[sample_of[record.id]],cds_length=len(record.seq),
                        protein_length=len(codons[record.id]),terminal_stop=stops[record.id],terminal_stop_action=args.terminal_stop,
                        internal_stop_count=guide_by_id[record.id].removesuffix('*').count('*')))
        write_tsv(work/'cds_validation.tsv',['locus','record_id','sample','genetic_code','cds_length',
                  'protein_length','terminal_stop','terminal_stop_action','internal_stop_count'],validation)
        def align(row):
            if cancel.is_set(): raise PipelineError('Alignment cancelled')
            locus=row['locus']; records=load_locus(Path(row['path']))
            source=Path(row['path']); target=work/'alignments'/(locus+'.fasta')
            if args.sequence_kind=='cds':
                source=work/'protein_inputs'/(locus+'.faa'); target=work/'protein_alignments'/(locus+'.fasta')
            command=[executable,*METHODS[args.method],'--thread',str(plan['threads_per_locus']),
                     '--amino' if args.sequence_kind=='cds' else '--nuc',str(source)]
            if args.sequence_kind=='cds':command.insert(1,'--anysymbol')
            execute(command,work/'logs',locus,args.timeout,cancel,target)
            if args.sequence_kind=='cds':
                sample_of={r.id:mapping[(locus,r.id)] for r in records}
                guides,codons,stops=prepare_cds(records,sample_of,codes,args.terminal_stop)
                aligned=read_alignment(target,{r.id:str(r.seq) for r in guides})
                projected,codon_map=project_codons(records,aligned,codons,stops,args.terminal_stop)
                write_fasta(work/'alignments'/(locus+'.fasta'),projected)
                atomic_json(work/'codon_maps'/(locus+'.json'),codon_map)
                length=len(projected[0].seq)
            else:
                aligned=read_alignment(target,{r.id:str(r.seq) for r in records})
                length=len(next(iter(aligned.values())))
            return dict(locus=locus,alignment_length=length,records=len(records),
                        distinct_samples=len({mapping[(locus,r.id)] for r in records}))
        reports=[]
        with ThreadPoolExecutor(max_workers=args.parallel_loci) as pool:
            futures=[pool.submit(align,row) for row in rows]
            try:
                for future in as_completed(futures): reports.append(future.result())
            except BaseException:
                cancel.set()
                for future in futures: future.cancel()
                raise
        if cancel.is_set(): raise PipelineError('Alignment cancelled before publication')
        write_tsv(work/'alignment_report.tsv',['locus','alignment_length','records','distinct_samples'],sorted(reports,key=lambda x:x['locus']))
        write_tsv(work/'sequence_map.tsv',['locus','record_id','sample'],
                  [dict(locus=locus,record_id=identifier,sample=sample) for (locus,identifier),sample in mapping.items()])
        write_tsv(work/'sample_map.tsv',['sample'],[dict(sample=sample) for sample in sorted(samples)])
        state='protein_guided_codon_aligned' if args.sequence_kind=='cds' else 'aligned'
        write_tsv(work/'evaluate_inputs.tsv',['dataset_id','locus','path','sequence_type','SEQUENCE_TYPE',
                  'alignment_state','requires_mafft','evaluation_state','sequence_map','sample_map','source_prefilter'],[
            dict(dataset_id=args.dataset_id,locus=row['locus'],path=str(output/'alignments'/(row['locus']+'.fasta')),
                 sequence_type='nucleotide',SEQUENCE_TYPE='nt',alignment_state=state,requires_mafft=0,
                 evaluation_state='pending',sequence_map=str(output/'sequence_map.tsv'),
                 sample_map=str(output/'sample_map.tsv'),source_prefilter=str(root)) for row in rows])
        for item in inputs+code:
            if file_info(item['path'])!=item: raise PipelineError('Alignment input/code changed; use new output')
        return dict(status='ALIGNED_PENDING_EVALUATION',loci=len(rows),sequence_kind=args.sequence_kind,
                    method=args.method,evaluation_state='pending',next_module='L3-02-sequence-evaluate')
    try: return stage(output,signature,action,args.resume)
    finally:
        for s,handler in handlers.items(): signal.signal(s,handler)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--prefilter-dir',required=True,type=Path)
    parser.add_argument('--sequence-kind',required=True,choices=('cds','nt'))
    parser.add_argument('--dataset-id',required=True)
    parser.add_argument('--method',choices=tuple(METHODS),default='linsi')
    parser.add_argument('--genetic-codes',type=Path,help='TSV: sample/genetic_code; required for CDS')
    parser.add_argument('--terminal-stop',choices=('strip','retain'),help='Explicit CDS terminal-stop policy')
    parser.add_argument('--mafft',required=True,type=Path)
    parser.add_argument('--mafft-version',required=True)
    parser.add_argument('--threads',required=True,type=int)
    parser.add_argument('--parallel-loci',required=True,type=int)
    parser.add_argument('--timeout',type=int,default=86400)
    parser.add_argument('--output-dir',required=True,type=Path)
    parser.add_argument('--resume',action='store_true')
    parser.add_argument('--allow-local',action='store_true')
    try: result=run(parser.parse_args())
    except (ValueError,OSError,KeyError,subprocess.SubprocessError) as exc: parser.exit(1,f'ERROR: {exc}\n')
    print(json.dumps(result,sort_keys=True))


if __name__=='__main__': main()
