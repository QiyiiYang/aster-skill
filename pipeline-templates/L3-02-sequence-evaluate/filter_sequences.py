#!/usr/bin/env python3
"""Per-record missingness >=50% -> selected TAPER masking or trimAl column trimming."""
from __future__ import annotations
import argparse
import csv,json,os
from pathlib import Path
import shutil,subprocess,sys

from Bio import SeqIO, __version__ as BIO_VERSION
from Bio.Data import CodonTable
from Bio.Seq import Seq

from sequence_metrics import (BASES, UNKNOWN, alignment, column_coordinates, load_inputs,
                              sample_ids, sequence_stats)
import trimal_cleaning
from workflow_io import PipelineError, atomic_json, digest, execute, file_info, output_hashes, read_tsv, stage, write_tsv
from execution_context import allocation_cpus, allocation_id, allocation_nodes

# Preloading ArgParse in the SAME Julia process prevents upstream's missing-package
# catch/Pkg.add branch from being reached. Missing dependencies must fail closed.
JULIA_ENTRY = ('using ArgParse; println(stderr,"ASTER_ARGPARSE_VERSION=",'
               '(isdefined(Base,:pkgversion) ? Base.pkgversion(ArgParse) : "unavailable")); '
               'println(stderr,"ASTER_ARGPARSE_SOURCE=",pathof(ArgParse)); '
               'taper_source = popfirst!(ARGS); include(taper_source)')
MULTIK = '[Dict("k"=>5,"p"=>0.25,"q"=>0.1,"L"=>30),Dict("k"=>9,"p"=>0.25,"q"=>0.25,"L"=>54),Dict("k"=>17,"p"=>0.1,"q"=>0.5,"L"=>Inf)]\n'


def fasta(path, records):
    with path.open('w',encoding='utf-8') as handle:
        for identifier,sequence in records:
            handle.write('>'+identifier+'\n')
            for start in range(0,len(sequence),60): handle.write(sequence[start:start+60]+'\n')


def verified_statistics(root, entries, inputs):
    receipt=json.loads((root/'complete.json').read_text())
    if (receipt['result'].get('status')!='STATISTICS_COMPLETE_PENDING_EVALUATION'
            or receipt['result'].get('filtering') is not False or output_hashes(root)!=receipt['outputs']):
        raise PipelineError('Require intact completed report-only statistics')
    plan=json.loads((root/'statistics_plan.json').read_text())
    original={r['path']:r for r in plan['inputs']}
    if any(original.get(r['path'])!=r for r in inputs):
        raise PipelineError('Statistics and filtering inputs differ; recompute statistics')
    reported={}
    for row in read_tsv(root/'sequence_metrics.tsv',['dataset_id','locus','record_id','sample',
                       'alignment_span','gap_bases','unknown_bases']):
        key=(row['dataset_id'],row['locus'],row['record_id'])
        if key in reported: raise PipelineError('Duplicate sequence metric row')
        reported[key]=row
    allowed={(e['dataset_id'],e['locus']) for e in entries}
    if {(r[0],r[1]) for r in reported}!=allowed:
        raise PipelineError('Selected loci do not match the statistics run')
    for item in plan['inputs']:
        if file_info(item['path'])!=item: raise PipelineError('Statistics source/tool changed; recompute statistics')
    return reported


def protein_guide(sequence, code):
    table=CodonTable.unambiguous_dna_by_id[code]
    if set(table.stop_codons)&set(table.forward_table):
        raise PipelineError('Context-dependent genetic codes need a separate adapter')
    codons=[sequence[i:i+3] for i in range(0,len(sequence),3)]
    guide=[]
    for i,codon in enumerate(codons):
        if codon=='---': amino='-'
        elif any(c in UNKNOWN for c in codon): amino='X'
        else: amino=str(Seq(codon).translate(table=code))
        if amino=='*':
            amino='X'  # Tool-only unknown surrogate; ALL original stop codons stay protected.
        guide.append(amino)
    return ''.join(guide)


def check_masks(source, path, mask):
    with path.open() as handle: records=list(SeqIO.parse(handle,'fasta'))
    ids=[r.id for r in records]
    if len(ids)!=len(set(ids)) or set(ids)!=set(source):
        raise PipelineError('TAPER changed/omitted sequence IDs')
    aligned={r.id:str(r.seq).upper() for r in records}
    for identifier,old in source.items():
        new=aligned[identifier]
        if len(new)!=len(old): raise PipelineError('TAPER changed alignment length')
        for a,b in zip(old,new):
            if b!=a and (b!=mask or a in ('-',mask)):
                raise PipelineError('TAPER changed residues/gaps instead of masking')
    return aligned


def run(args):
    if args.timeout<1 or allocation_nodes()!=1: raise PipelineError('Positive timeout and single-node allocation required')
    if not allocation_id() and not args.allow_local: raise PipelineError('Use compute allocation; --allow-local for small tests')
    if allocation_cpus() is not None and allocation_cpus()<1: raise PipelineError('One CPU is required')
    root=args.statistics_dir.resolve(strict=True); output=args.output_dir.resolve()
    if output==root or root in output.parents: raise PipelineError('Filtering output must be outside immutable statistics')
    entries,inputs=load_inputs(args); reported=verified_statistics(root,entries,inputs)
    inputs += [file_info(root/'complete.json')]+[file_info(root/n) for n in output_hashes(root)]
    codes={}
    if any(e['sequence_kind']=='cds' for e in entries):
        if args.genetic_codes is None: raise PipelineError('Reuse explicit per-sample genetic codes for CDS guides')
        for row in read_tsv(args.genetic_codes,['sample','genetic_code']):
            code=int(row['genetic_code'])
            if row['sample'] in codes or code not in CodonTable.unambiguous_dna_by_id:
                raise PipelineError('Unique samples and valid explicit genetic codes required')
            codes[row['sample']]=code
        inputs.append(file_info(args.genetic_codes))
    julia=[];tool_plan={}
    import re
    if args.cleaner=='taper':
        if any(v is not None for v in (args.trimal,args.trimal_version,args.trimal_method,args.trimal_gap_threshold)):
            raise PipelineError('trimAl settings require --cleaner trimal')
        if any(v is None for v in (args.julia,args.julia_version,args.taper_script,args.taper_sha256)):
            raise PipelineError('TAPER requires explicit Julia/version and script/hash')
        for path in (args.julia,args.taper_script):
            if not path.is_absolute(): raise PipelineError('Execution-host absolute Julia/TAPER paths required')
            inputs.append(file_info(path))
        if not os.access(args.julia,os.X_OK): raise PipelineError('Julia is not executable')
        if file_info(args.taper_script)['sha256']!=args.taper_sha256: raise PipelineError('Pinned TAPER script hash differs')
        if args.julia_project:
            if not args.julia_project.is_absolute(): raise PipelineError('Julia project must be absolute')
            inputs.append(file_info(args.julia_project/'Project.toml'))
            if (args.julia_project/'Manifest.toml').exists(): inputs.append(file_info(args.julia_project/'Manifest.toml'))
        julia=[str(args.julia),'--startup-file=no','--history-file=no']
        if args.julia_project: julia+=['--project='+str(args.julia_project)]
        version=subprocess.run(julia+['--version'],capture_output=True,text=True,timeout=30)
        if version.returncode or not re.fullmatch(r'\d+(?:\.\d+){1,3}',args.julia_version) or not re.search(
                r'(?<![\d.])'+re.escape(args.julia_version)+r'(?![\d.])',version.stdout+version.stderr):
            raise PipelineError('Julia version does not match pinned runtime')
    else:
        if any(v is not None for v in (args.julia,args.julia_version,args.taper_script,args.taper_sha256,args.julia_project)):
            raise PipelineError('Julia/TAPER settings do not apply to --cleaner trimal')
        tool_plan=trimal_cleaning.prepare(args,inputs)
    code_files=[file_info(Path(__file__)),file_info(Path(trimal_cleaning.__file__)),file_info(Path(__file__).with_name('sequence_metrics.py')),
                file_info(Path(__file__).resolve().parents[1]/'workflow_io.py'),
                file_info(Path(__file__).resolve().parents[1]/'execution_context.py')]
    plan=dict(cleaner=args.cleaner,missing_chars='-N?X',denominator='full_alignment_width',exclude_if='missing_fraction>=0.5',
        cutoff=3 if args.cleaner=='taper' else None,profile='official_multi_k' if args.cleaner=='taper' else args.trimal_method,
        cds_mode='protein_mask_project_original_codons' if args.cleaner=='taper' else 'protein_columns_project_original_codons',
        min_observed_samples=4,repeat_missingness_after_taper=False,treeshrink='post_gene_tree_optional',
        julia_project=str(args.julia_project) if args.julia_project else None,
        julia_environment={k:os.environ.get(k) for k in ('JULIA_PROJECT','JULIA_LOAD_PATH','JULIA_DEPOT_PATH')},
        genetic_codes=codes,biopython=BIO_VERSION,julia_version=args.julia_version,
        taper_sha256=args.taper_sha256,timeout=args.timeout,evaluation_state='pending',threads=1,**tool_plan)
    signature=digest(dict(inputs=inputs,code=code_files,plan=plan,output=str(output)))
    def action(work):
        atomic_json(work/'filter_plan.json',dict(plan=plan,inputs=inputs,code=code_files))
        for folder in ('pre_taper','alignments','excluded_sequences','blocked_loci','logs','taper_inputs','taper_outputs','column_maps','sample_maps','sequence_maps'):
            (work/folder).mkdir()
        if args.cleaner=='trimal':
            for folder in ('pre_trimal','trimal_inputs','trimal_outputs'):(work/folder).mkdir()
        parameter_file=work/'multi_k_parameters.jl'
        if args.cleaner=='taper':parameter_file.write_text(MULTIK)
        records_report=[]; loci_report=[]; mask_report=[]; next_rows=[]; maps=[]; cohorts=[]
        seen_metrics=set(); eligible=0
        for entry in entries:
            dataset,locus=entry['dataset_id'],entry['locus'];common=dict(dataset_id=dataset,locus=locus)
            ids,sequences=alignment(entry['path'],entry['sequence_kind']);samples=sample_ids(entry,ids)
            coordinates=column_coordinates(entry['column_map'],len(sequences[0]))
            # Folders use distinct components, so IDs containing '__' cannot collide.
            for folder in ('pre_taper','alignments','excluded_sequences','blocked_loci','logs','taper_inputs','taper_outputs','column_maps'):
                (work/folder/dataset).mkdir(exist_ok=True)
            kept=[];excluded=[];sample_of=dict(zip(ids,samples))
            for identifier,sequence,sample in zip(ids,sequences,samples):
                measures=sequence_stats(sequence);key=(dataset,locus,identifier);seen_metrics.add(key)
                row=reported.get(key)
                if row is None or row['sample']!=sample or any(int(row[k])!=measures[k] for k in ('alignment_span','gap_bases','unknown_bases')):
                    raise PipelineError('Recorded statistics do not match source sequence')
                missing=measures['gap_bases']+measures['unknown_bases'];drop=2*missing>=len(sequence)
                (excluded if drop else kept).append((identifier,sequence))
                records_report.append(dict(**common,record_id=identifier,sample=sample,
                    alignment_span=len(sequence),missing_bases=missing,missing_fraction=missing/len(sequence),
                    status='excluded_sequence' if drop else 'retained_sequence',
                    reason='missing_fraction_ge_0.5' if drop else 'missing_fraction_lt_0.5'))
            if args.cleaner=='trimal':(work/'pre_trimal'/dataset).mkdir(exist_ok=True)
            pre=work/('pre_taper' if args.cleaner=='taper' else 'pre_trimal')/dataset/(locus+'.fasta');fasta(pre,kept)
            fasta(work/'excluded_sequences'/dataset/(locus+'.fasta'),excluded)
            observed={sample_of[i] for i,s in kept if any(c in BASES for c in s)}
            before_count=len(observed);post=kept;state='blocked_fewer_than_four_observed_samples';taper_state='not_run_sample_floor'
            cleaning_state='not_run_sample_floor';selected_columns=list(range(len(sequences[0])))
            if before_count>=4 and args.cleaner=='taper':
                tool_input={};kind=entry['sequence_kind']
                for identifier,sequence in kept:
                    if kind=='cds':
                        if sample_of[identifier] not in codes: raise PipelineError('Missing confirmed CDS genetic code')
                        tool_input[identifier]=protein_guide(sequence,codes[sample_of[identifier]])
                    else:tool_input[identifier]=''.join('N' if c in UNKNOWN else c for c in sequence)
                source=work/'taper_inputs'/dataset/(locus+'.fasta');fasta(source,tool_input.items())
                target=work/'taper_outputs'/dataset/(locus+'.fasta')
                mask='X' if kind=='cds' else 'N'
                execute(julia+['--eval',JULIA_ENTRY,str(args.taper_script),'-m',mask,'-a',mask,'-c','3',
                    '-p',str(parameter_file),str(source)],work/'logs'/dataset,locus,args.timeout,stdout_path=target)
                masked=check_masks(tool_input,target,mask);post=[]
                for identifier,sequence in kept:
                    new=list(sequence);calls=0;changed=0
                    for p,(a,b) in enumerate(zip(tool_input[identifier],masked[identifier])):
                        if a!=b:
                            calls+=1
                            indices=range(3*p,3*p+3) if kind=='cds' else (p,)
                            for index in indices:
                                changed+=new[index]!='N';new[index]='N'
                    new=''.join(new);post.append((identifier,new))
                    mask_report.append(dict(**common,record_id=identifier,sample=sample_of[identifier],
                        guide_new_masks=calls,new_nucleotide_masks=changed,
                        missing_fraction_after=sequence_stats(new)['gap_unknown_fraction']))
                taper_state='complete_once'
                cleaning_state='complete_once'
                observed={sample_of[i] for i,s in post if any(c in BASES for c in s)}
                state='selected_filters_complete' if len(observed)>=4 else 'blocked_fewer_than_four_observed_samples_after_taper'
            elif before_count>=4:
                post,selected_columns=trimal_cleaning.project(kept,entry['sequence_kind'],sample_of,codes,
                    args,work,dataset,locus,protein_guide,fasta)
                cleaning_state='complete_once';taper_state='not_selected'
                for identifier,sequence in post:
                    mask_report.append(dict(**common,record_id=identifier,sample=sample_of[identifier],
                        guide_new_masks=0,new_nucleotide_masks=0,missing_fraction_after=sequence_stats(sequence)['gap_unknown_fraction']))
                observed={sample_of[i] for i,s in post if any(c in BASES for c in s)}
                state='selected_filters_complete' if len(observed)>=4 else 'blocked_fewer_than_four_observed_samples_after_trimal'
            destination='alignments' if state=='selected_filters_complete' else 'blocked_loci'
            fasta(work/destination/dataset/(locus+'.fasta'),post)
            if entry['column_map']:
                bed=work/'column_maps'/dataset/(locus+'.bed')
                if args.cleaner=='taper':shutil.copyfile(entry['column_map'],bed)
                else:bed.write_text(''.join(f'{coordinates[i][0]}\t{coordinates[i][1]}\t{coordinates[i][2]}\n' for i in selected_columns))
            if state=='selected_filters_complete':
                eligible+=1
                for identifier,sequence in post:maps.append(dict(**common,record_id=identifier,sample=sample_of[identifier]))
                cohorts.extend(dict(dataset_id=dataset,sample=s) for s in entry['samples'])
                next_rows.append(dict(**common,path=str(output/'alignments'/dataset/(locus+'.fasta')),
                    sequence_kind=entry['sequence_kind'],sequence_type='nucleotide',SEQUENCE_TYPE='nt',requires_mafft=0,
                    alignment_state='protein_guided_codon_aligned' if entry['sequence_kind']=='cds' else
                        ('reference_coordinate_trimmed' if args.cleaner=='trimal' else 'reference_coordinate_masked') if entry['column_map'] else 'aligned',
                    column_map=str(output/'column_maps'/dataset/(locus+'.bed')) if entry['column_map'] else '',
                    sequence_map=str(output/'sequence_maps'/(dataset+'.tsv')),sample_map=str(output/'sample_maps'/(dataset+'.tsv')),
                    filter_state=state,evaluation_state='pending'))
            loci_report.append(dict(**common,input_records=len(ids),excluded_records=len(excluded),retained_records=len(kept),
                observed_samples_before_taper=before_count,observed_samples_after_taper=len(observed),
                cleaner=args.cleaner,cleaning_state=cleaning_state,input_columns=len(sequences[0]),
                output_columns=len(selected_columns),taper_state=taper_state,state=state,source_locus_preserved=True))
        if seen_metrics!=set(reported):raise PipelineError('Statistics includes unmatched sequence records')
        write_tsv(work/'sequence_decisions.tsv',['dataset_id','locus','record_id','sample','alignment_span',
            'missing_bases','missing_fraction','status','reason'],records_report)
        write_tsv(work/'locus_report.tsv',['dataset_id','locus','input_records','excluded_records','retained_records',
            'observed_samples_before_taper','observed_samples_after_taper','cleaner','cleaning_state','input_columns',
            'output_columns','taper_state','state','source_locus_preserved'],loci_report)
        write_tsv(work/'mask_report.tsv',['dataset_id','locus','record_id','sample','guide_new_masks',
            'new_nucleotide_masks','missing_fraction_after'],mask_report)
        write_tsv(work/'statistics_inputs.tsv',['dataset_id','locus','path','sequence_kind','sequence_type','SEQUENCE_TYPE',
            'requires_mafft','alignment_state','column_map','sequence_map','sample_map','filter_state','evaluation_state'],next_rows)
        write_tsv(work/'sequence_map.tsv',['dataset_id','locus','record_id','sample'],maps)
        write_tsv(work/'sample_map.tsv',['dataset_id','sample'],[dict(dataset_id=d,sample=s) for d,s in sorted({(r['dataset_id'],r['sample']) for r in cohorts})])
        for dataset in sorted({r['dataset_id'] for r in next_rows}):
            write_tsv(work/'sample_maps'/(dataset+'.tsv'),['sample'],
                [dict(sample=s) for s in sorted({r['sample'] for r in cohorts if r['dataset_id']==dataset})])
            write_tsv(work/'sequence_maps'/(dataset+'.tsv'),['locus','record_id','sample'],
                [{k:r[k] for k in ('locus','record_id','sample')} for r in maps if r['dataset_id']==dataset])
        for item in inputs+code_files:
            if file_info(item['path'])!=item:raise PipelineError('Filtering input/tool/code changed during run')
        return dict(status=('MISSINGNESS_TAPER_COMPLETE' if args.cleaner=='taper' else 'MISSINGNESS_TRIMAL_COMPLETE') if eligible else 'STOP_NO_ELIGIBLE_LOCI',
            cleaner=args.cleaner,loci=len(entries),retained_loci=eligible,
            blocked_loci=len(entries)-eligible,evaluation_state='pending',tree_ready=False,
            next_step='recompute_statistics_review_then_confirm_tree_handoff')
    return stage(output,signature,action,args.resume)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    group=parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--loci',type=Path);group.add_argument('--evaluate-inputs',type=Path)
    parser.add_argument('--samples',type=Path);parser.add_argument('--sequence-map',type=Path)
    parser.add_argument('--statistics-dir',required=True,type=Path)
    parser.add_argument('--genetic-codes',type=Path)
    parser.add_argument('--cleaner',choices=('taper','trimal'),default='taper')
    parser.add_argument('--trimal',type=Path);parser.add_argument('--trimal-version')
    parser.add_argument('--trimal-method',choices=trimal_cleaning.METHODS)
    parser.add_argument('--trimal-gap-threshold',type=float)
    parser.add_argument('--julia',type=Path);parser.add_argument('--julia-version')
    parser.add_argument('--julia-project',type=Path)
    parser.add_argument('--taper-script',type=Path);parser.add_argument('--taper-sha256')
    parser.add_argument('--timeout',type=int,default=86400)
    parser.add_argument('--output-dir',required=True,type=Path)
    parser.add_argument('--resume',action='store_true');parser.add_argument('--allow-local',action='store_true')
    try:result=run(parser.parse_args())
    except (OSError,ValueError,KeyError,csv.Error,subprocess.SubprocessError) as exc:parser.exit(1,f'ERROR: {exc}\n')
    print(json.dumps(result,sort_keys=True))
    if result['retained_loci']==0:raise SystemExit(2)


if __name__=='__main__':main()
