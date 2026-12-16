#!/usr/bin/env python3
"""Independent repeat-library, softmask, Cactus, HAL-export and WGA-conversion stages."""
from __future__ import annotations

import argparse
from itertools import zip_longest
import json
import math
from pathlib import Path
import re
import sqlite3
import subprocess
import sys

from Bio import Phylo, SeqIO, __version__ as BIO_VERSION

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from workflow_io import PipelineError, atomic_json, digest, file_info, read_tsv, sha256, stage, write_tsv
from wga_io import DNA, NAME, convert_maf, coordinate_audit, sample_names, text_input
from wga_runtime import Runtime, code_inputs, config_file, integer, resolve, resources
import wga_guide
import wga_roadies
from wga_export_adapter import prepare as prepare_export_adapter

COMMON={'schema_version','dataset_id','resources'}
EXTERNAL={'runtime_file','tool_versions','version_probes'}
FIELDS={
    'guide-tree':wga_guide.FIELDS,
    'roadies':EXTERNAL|wga_roadies.FIELDS,
    'repeat-library':EXTERNAL|{'genome_fasta','library_name','repeatmodeler_options'},
    'softmask':EXTERNAL|{'genomes','engine','parallel_searches','threads_per_search','low_complexity','repeatmasker_options'},
    'align':EXTERNAL|{'genomes','mask_status','guide_tree','guide_rooted','branch_length_units','branch_scale','cactus_config'},
    'export':EXTERNAL|{'hal','reference','samples','reference_sequences','no_dupes','only_orthologs','no_ancestors',
                       'chunk_size','parallel_hal2maf','parallel_taf','index','coverage','interface','hal2maf_source','hal2maf_source_sha256'},
    'audit':{'maf','samples','reference'},
    'maffilter':EXTERNAL|{'maf','samples','reference','aln_filter2'},
    'convert':{'wga_inputs','reference_sequences'},
}


def options(value, forbidden):
    if not isinstance(value,list) or any(not isinstance(x,str) or any(c in x for c in '\x00\n\r') for x in value):
        raise PipelineError('Explicit option list of single-line strings required')
    if any(x.split('=',1)[0] in forbidden for x in value): raise PipelineError('Extra options override a managed input/resource/output field')
    return value


def fasta_summary(path):
    seen=set();total=lower=0
    with text_input(path) as handle:
        for record in SeqIO.parse(handle,'fasta'):
            seq=str(record.seq)
            if record.id in seen or not record.id or not seq or set(seq)- (DNA-{'-'}):
                raise PipelineError('Genome FASTA needs unique IDs and nonempty ungapped DNA: '+str(path))
            seen.add(record.id);total+=len(seq);lower+=sum(c.islower() for c in seq)
    if not seen: raise PipelineError('Empty genome FASTA: '+str(path))
    return dict(records=len(seen),bases=total,lowercase_bases=lower)


def verify_mask(original,masked):
    counts=dict(records=0,bases=0,original_lowercase=0,final_lowercase=0,new_lowercase=0)
    with text_input(original) as a,text_input(masked) as b:
        for x,y in zip_longest(SeqIO.parse(a,'fasta'),SeqIO.parse(b,'fasta')):
            if x is None or y is None or x.id!=y.id or str(x.seq).upper()!=str(y.seq).upper():
                raise PipelineError('Softmask changed genome IDs, order, length or DNA')
            xs,ys=str(x.seq),str(y.seq)
            if any(u.islower() and not v.islower() for u,v in zip(xs,ys)):
                raise PipelineError('Softmask removed an existing lowercase mask')
            counts['records']+=1;counts['bases']+=len(xs)
            counts['original_lowercase']+=sum(c.islower() for c in xs)
            counts['final_lowercase']+=sum(c.islower() for c in ys)
            counts['new_lowercase']+=sum(not u.islower() and v.islower() for u,v in zip(xs,ys))
    if not counts['records']:raise PipelineError('Empty softmask output')
    return counts


def genome_manifest(path, library=False):
    samples=sample_names(path);rows=read_tsv(path,['sample','genome_fasta']+(['library'] if library else []))
    inputs=[file_info(path)]
    for row in rows:
        for field in ('genome_fasta','library') if library else ('genome_fasta',):
            row[field]=str(resolve(row[field],Path(path).parent));inputs.append(file_info(row[field]))
        row['summary']=fasta_summary(row['genome_fasta'])
    return samples,rows,inputs


def validate_guide(path,samples):
    with Path(path).open() as handle:trees=list(Phylo.parse(handle,'newick'))
    if len(trees)!=1:raise PipelineError('Exactly one guide tree required')
    tree=trees[0];names=[c.name for c in tree.get_terminals()]
    if len(set(names))!=len(names) or set(names)!=set(samples):raise PipelineError('Guide tips must exactly match the genome cohort')
    labels=[c.name for c in tree.find_clades() if c.name]
    if len(labels)!=len(set(labels)) or any(not NAME.fullmatch(n) for n in labels):raise PipelineError('Guide node labels must be unique safe labels')
    for clade in tree.find_clades():
        if clade is tree.root and clade.branch_length is None:continue
        if clade.branch_length is None or not math.isfinite(clade.branch_length) or clade.branch_length<0:
            raise PipelineError('Explicit finite nonnegative guide edge lengths required')
    text=Path(path).read_text().strip()
    if len(text.splitlines())!=1 or not text.endswith(';'):raise PipelineError('Guide must be one Newick line ending with semicolon')
    return text


def sequences(value):
    if not isinstance(value,list) or not value or any(not isinstance(x,str) or not x or re.search(r'\s',x) for x in value) or len(set(value))!=len(value):
        raise PipelineError('Explicit unique nonempty reference_sequences list required; no automatic chromosome selection')
    return value


def run(args):
    config_path=args.config.resolve(strict=True);base=config_path.parent
    config=config_file(config_path,COMMON|FIELDS[args.step]);output=args.output_dir.resolve()
    if not isinstance(config['dataset_id'],str) or not NAME.fullmatch(config['dataset_id']):raise PipelineError('Safe explicit dataset_id required')
    resources(config['resources'],output,args.allow_local)
    inputs=[file_info(config_path)];data={};needed=[];runtime=None
    if args.step not in ('convert','audit','guide-tree'):
        runtime=Runtime(resolve(config['runtime_file'],base),config['tool_versions'],config['version_probes'],config['resources']['timeout_seconds'])
        inputs+=runtime.track()
    if args.step=='guide-tree':
        data['review']=wga_guide.prepare(config,base,inputs)
    elif args.step=='roadies':
        samples,rows,tracked=genome_manifest(resolve(config['genomes'],base))
        inputs+=tracked
        needed=['python']
        data=wga_roadies.prepare(config,base,rows,inputs,runtime,output)
    elif args.step=='repeat-library':
        genome=resolve(config['genome_fasta'],base);inputs.append(file_info(genome));fasta_summary(genome)
        if genome.name.endswith('.gz'):raise PipelineError('RepeatModeler stage requires an uncompressed genome FASTA')
        if not isinstance(config['library_name'],str) or not NAME.fullmatch(config['library_name']):raise PipelineError('Safe explicit library_name required')
        data['genome']=genome;needed=['BuildDatabase','RepeatModeler']
        options(config['repeatmodeler_options'],{'-database','-threads','-pa'})
    elif args.step in ('softmask','align'):
        samples,rows,tracked=genome_manifest(resolve(config['genomes'],base),args.step=='softmask')
        inputs+=tracked;data.update(samples=samples,genomes=rows)
        if args.step=='softmask':
            needed=['RepeatMasker']
            if any(Path(r['genome_fasta']).name.endswith('.gz') for r in rows):raise PipelineError('RepeatMasker stage requires uncompressed genome FASTA')
            if not isinstance(config['engine'],str) or not re.fullmatch(r'[A-Za-z0-9_-]+',config['engine']):raise PipelineError('Explicit RepeatMasker engine required')
            if type(config['low_complexity']) is not bool:raise PipelineError('Explicit low_complexity boolean required')
            searches=integer(config['parallel_searches'],'parallel_searches');threads=integer(config['threads_per_search'],'threads_per_search')
            if searches*threads>config['resources']['cpus']:raise PipelineError('RepeatMasker searches × engine threads exceed CPU budget')
            options(config['repeatmasker_options'],{'-e','-pa','-xsmall','-gff','-lib','-dir','-nolow','-qq','-q','-s','-noint'})
        else:
            needed=['cactus','halValidate','halStats']
            if config['mask_status']!='provided_softmasked' or config['guide_rooted'] is not True or config['branch_length_units']!='substitutions_per_site':
                raise PipelineError('Explicit supplied-softmask, rooted-guide and substitutions_per_site declarations required')
            scale=config['branch_scale']
            if type(scale) not in (int,float) or not math.isfinite(scale) or scale<=0:raise PipelineError('Positive explicit branch_scale required')
            guide=wga_guide.checked_guide(resolve(config['guide_tree'],base),config,inputs)
            inputs.append(file_info(guide));data['guide']=validate_guide(guide,samples)
            data['cactus_config']=None
            if config['cactus_config'] is not None:
                data['cactus_config']=resolve(config['cactus_config'],base);inputs.append(file_info(data['cactus_config']))
            for r in rows:
                if re.search(r'\s',r['genome_fasta']):raise PipelineError('Cactus seqFile genome paths cannot contain whitespace')
    elif args.step=='export':
        data['hal']=resolve(config['hal'],base);inputs.append(file_info(data['hal']))
        data['cohort']=resolve(config['samples'],base);inputs.append(file_info(data['cohort']));data['samples']=sample_names(data['cohort'])
        if config['reference'] not in data['samples']:raise PipelineError('Export reference absent from cohort')
        sequences(config['reference_sequences'])
        for key in ('no_dupes','only_orthologs','no_ancestors','index','coverage'):
            if type(config[key]) is not bool:raise PipelineError(f'Explicit boolean required: {key}')
        if not config['no_ancestors']:raise PipelineError('Current single-cohort downstream adapter requires no_ancestors=true')
        for key in ('chunk_size','parallel_hal2maf','parallel_taf'):integer(config[key],key)
        if max(config['parallel_hal2maf'],config['parallel_taf'])>config['resources']['cpus']:raise PipelineError('Export parallelism exceeds CPU budget')
        if config['interface'] not in ('native','isolated_no_dupes'):raise PipelineError('Explicit export interface required')
        needed=['cactus-hal2maf','hal2maf','halValidate','halStats']
        if config['interface']=='isolated_no_dupes':
            if not config['no_dupes']:raise PipelineError('Isolated noDupes adapter requires no_dupes=true')
            data['source']=resolve(config['hal2maf_source'],base);inputs.append(file_info(data['source']));needed+=['python']
            if not isinstance(config['hal2maf_source_sha256'],str) or not re.fullmatch(r'[a-f0-9]{64}',config['hal2maf_source_sha256']):raise PipelineError('Explicit source SHA256 required')
        elif config['hal2maf_source'] is not None or config['hal2maf_source_sha256'] is not None:
            raise PipelineError('Native export does not accept isolated-source settings')
    elif args.step in ('audit','maffilter'):
        data['source']=resolve(config['maf'],base)
        data['cohort']=resolve(config['samples'],base)
        data['samples']=sample_names(data['cohort'])
        if config['reference'] not in data['samples']:
            raise PipelineError('Explicit reference must occur in samples')
        inputs += [file_info(data['source']),file_info(data['cohort'])]
        if args.step=='maffilter':
            needed=['maffilter']
            adapter=Path(__file__).resolve().parents[1]/'L3-02-sequence-evaluate'/'wga_maffilter.sh'
            inputs.append(file_info(adapter))
            if config['tool_versions']!={'maffilter':'1.3.1'}:
                raise PipelineError('Require tested Bio++ MafFilter 1.3.1 dialect')
            opts=config['aln_filter2']
            params=('window_size','window_step','max_gap','max_pos')
            if not isinstance(opts,dict) or set(opts)!=set(params)|{'missing_as_gap'} or opts['missing_as_gap'] is not False:
                raise PipelineError('Explicit AlnFilter2 thresholds and missing_as_gap=false required')
            values=[integer(opts[k],k) for k in params]
            if values[1]>values[0] or values[3]>values[0]:
                raise PipelineError('Window step and max_pos must not exceed window size')
    else:
        handoff=resolve(config['wga_inputs'],base);inputs.append(file_info(handoff))
        rows=read_tsv(handoff,['dataset_id','maf','maf_sha256','reference','samples','samples_sha256','coordinate_state','evaluation_state'])
        if len(rows)!=1 or rows[0]['dataset_id']!=config['dataset_id'] or rows[0]['coordinate_state']!='unique' or rows[0]['evaluation_state']!='pending':
            raise PipelineError('One matching coordinate-unique, pending WGA handoff required')
        data.update(rows[0]);data['source']=resolve(data['maf'],handoff.parent);data['cohort']=resolve(data['samples'],handoff.parent)
        if sha256(data['source'])!=data['maf_sha256'] or sha256(data['cohort'])!=data['samples_sha256']:
            raise PipelineError('WGA handoff input hashes no longer match')
        data['samples']=sample_names(data['cohort']);inputs += [file_info(data['source']),file_info(data['cohort'])]
        sequences(config['reference_sequences'])
    extra=[Path(__file__),Path(__file__).with_name('wga_export_adapter.py')]
    if args.step in ('guide-tree','align'):extra.append(Path(wga_guide.__file__))
    if args.step=='roadies':extra.extend([Path(wga_roadies.__file__),Path(wga_roadies.roadies_preflight.__file__)])
    code=code_inputs(extra)
    signature=digest(dict(step=args.step,config=config,inputs=inputs,code=code,output=str(output),biopython=BIO_VERSION))
    if args.step=='roadies':
        data['checkpoint_signature']=wga_roadies.checkpoint_identity(config,base,inputs,code,data)
    def action(work):
        atomic_json(work/'plan.json',dict(signature=signature,step=args.step,config=config,inputs=inputs,biopython=BIO_VERSION))
        if args.step=='guide-tree':
            return wga_guide.publish(work,data['review'],config['approval_sha256'])
        if runtime:runtime.preflight(work,needed)
        if args.step=='roadies':
            return wga_roadies.run(work,data,runtime,config)
        budget=config['resources'];memory=str(budget['memory_mb']*1024**2);disk=str(budget['disk_mb']*1024**2)
        if args.step=='repeat-library':
            name=config['library_name']
            runtime.launch([runtime.tool('BuildDatabase'),'-name',name,str(data['genome'])],work,'build_database')
            runtime.launch([runtime.tool('RepeatModeler'),'-database',name,'-threads',str(budget['cpus']),*config['repeatmodeler_options']],work,'repeatmodeler')
            library=work/(name+'-families.fa');info=fasta_summary(library)
            write_tsv(work/'repeat_library.tsv',['library','library_name'],[dict(library=str(output/library.name),library_name=name)])
            return dict(library=library.name,families=info['records'])
        if args.step=='softmask':
            results=[]
            for row in data['genomes']:
                sample=row['sample'];dest=work/sample;dest.mkdir()
                command=[runtime.tool('RepeatMasker'),'-e',config['engine'],'-pa',str(config['parallel_searches']),'-xsmall','-gff',
                         '-lib',row['library'],'-dir',str(dest),*config['repeatmasker_options']]
                if not config['low_complexity']:command+=['-nolow']
                runtime.launch(command+[row['genome_fasta']],work,'mask-'+sample)
                masked=dest/(Path(row['genome_fasta']).name+'.masked')
                table=dest/(Path(row['genome_fasta']).name+'.tbl')
                file_info(table);fasta_summary(masked)
                proof=verify_mask(row['genome_fasta'],masked);atomic_json(dest/'mask_validation.json',proof)
                results.append(dict(sample=sample,genome_fasta=str(output/sample/masked.name),source_genome=row['genome_fasta'],library=row['library']))
            write_tsv(work/'genomes.tsv',list(results[0]),results)
            return dict(samples=len(results),mask_validation='IDs, order, DNA, coordinates and original lowercase preserved')
        if args.step=='align':
            atomic_json(work/'supplied_genomes.json',[dict(sample=r['sample'],path=r['genome_fasta'],**r['summary']) for r in data['genomes']])
            (work/'seqfile.txt').write_text(data['guide']+'\n'+''.join(r['sample']+' '+r['genome_fasta']+'\n' for r in data['genomes']))
            command=[runtime.tool('cactus'),str(work/'jobstore'),str(work/'seqfile.txt'),str(work/'alignment.hal'),
                     '--batchSystem','single_machine','--binariesMode','local','--maxCores',str(budget['cpus']),
                     '--consCores',str(budget['cpus']),'--maxMemory',memory,'--maxDisk',disk,'--branchScale',str(config['branch_scale']),
                     '--workDir',str(work/'toil_work'),'--clean','never','--cleanWorkDir','onSuccess','--logFile',str(work/'cactus.toil.log')]
            if data['cactus_config'] is not None:command+=['--configFile',str(data['cactus_config'])]
            runtime.launch(command,work,'cactus');file_info(work/'alignment.hal')
            runtime.launch([runtime.tool('halValidate'),str(work/'alignment.hal')],work,'hal_validate')
            runtime.launch([runtime.tool('halStats'),'--tree',str(work/'alignment.hal')],work,'hal_tree')
            tree=work/'hal_tree.log';validate_guide(tree,data['samples'])
            write_tsv(work/'hal_inputs.tsv',['dataset_id','hal'],[dict(dataset_id=config['dataset_id'],hal=str(output/'alignment.hal'))])
            return dict(samples=len(data['samples']),hal_validated=True,evaluation_state='pending')
        if args.step=='export':
            runtime.launch([runtime.tool('halValidate'),str(data['hal'])],work,'hal_validate')
            runtime.launch([runtime.tool('hal2maf'),'--help'],work,'hal2maf_help',accepted=(0,1),timeout=30)
            if config['no_dupes'] and '--noDupes' not in (work/'hal2maf_help.log').read_text():raise PipelineError('Underlying hal2maf lacks noDupes')
            if config['interface']=='native':
                runtime.launch([runtime.tool('cactus-hal2maf'),'--help'],work,'export_help',timeout=30)
                if config['no_dupes'] and '--noDupes' not in (work/'export_help.log').read_text():
                    raise PipelineError('Selected native exporter lacks noDupes; explicitly configure the isolated adapter')
                command=[runtime.tool('cactus-hal2maf')]
            else:
                adapted=work/'aster_wga_hal2maf.py'
                proof=prepare_export_adapter(data['source'],config['hal2maf_source_sha256'],adapted);atomic_json(work/'adapter.json',proof)
                command=[runtime.tool('python'),str(adapted)]
            command += [str(work/'jobstore'),str(data['hal']),str(work/'alignment.maf.gz'),
                        '--refGenome',config['reference'],'--targetGenomes',','.join(data['samples']),
                        '--refSequence',*config['reference_sequences'],'--outType','norm','single',
                        '--chunkSize',str(config['chunk_size']),'--batchCount','1','--batchCores',str(budget['cpus']),
                        '--batchParallelHal2maf',str(config['parallel_hal2maf']),'--batchParallelTaf',str(config['parallel_taf']),
                        '--batchMemory',memory,'--maxCores',str(budget['cpus']),'--maxMemory',memory,'--maxDisk',disk,
                        '--batchSystem','single_machine','--binariesMode','local','--workDir',str(work/'toil_work'),
                        '--clean','never','--cleanWorkDir','onSuccess','--logFile',str(work/'export.log')]
            for key,flag in [('no_dupes','--noDupes'),('only_orthologs','--onlyOrthologs'),('no_ancestors','--noAncestors'),('index','--index'),('coverage','--coverage')]:
                if config[key]:command+=[flag]
            runtime.launch(command,work,'hal_export')
            exported=work/'alignment.single.maf.gz';file_info(exported)
            report=coordinate_audit(exported,config['reference'],data['samples'],work/'export_audit.sqlite',work/'export_reused.bed.gz')
            atomic_json(work/'export_audit.json',report)
            write_tsv(work/'export_inputs.tsv',['dataset_id','maf','reference','samples','evaluation_state'],
                      [dict(dataset_id=config['dataset_id'],maf=str(output/exported.name),reference=config['reference'],samples=str(data['cohort']),evaluation_state='pending')])
            return dict(alignment_columns=report['alignment_columns'],query_reused_unique_bp=report['query_reused_unique_bp'],evaluation_state='pending')
        if args.step in ('audit','maffilter'):
            ref=config['reference']
            source=data['source']
            before=coordinate_audit(source,ref,data['samples'],work/'before.sqlite',work/'reused_before.bed.gz')
            atomic_json(work/'before.json',before)
            if before['reference_reused_unique_bp'] or before['query_reused_unique_bp']:
                raise PipelineError('Coordinate reuse detected. Review export or supply a coordinate-unique MAF')
            selected=source
            report=dict(stage=args.step,coordinate_unique=True,evaluation_state='pending',tree_ready=False,
                        input_columns=before['alignment_columns'])
            after=before
            if args.step=='maffilter':
                runtime.launch([runtime.value['shell'],str(adapter),runtime.tool('maffilter'),str(source),
                                *map(str,values)],work,'aln_filter2')
                source=work/'retained.maf.gz'
                selected=output/source.name
                after=coordinate_audit(source,ref,data['samples'],work/'after.sqlite',work/'reused_after.bed.gz')
                if after['query_reused_unique_bp'] or after['reference_reused_unique_bp']:
                    raise PipelineError('Coordinate reuse in MafFilter output')
                counts={r['decision']:int(r['columns']) for r in read_tsv(work/'decisions.tsv',['decision','fragments','columns'])}
                if sum(counts.values())!=before['alignment_columns'] or counts['keep']+counts['short']!=after['alignment_columns']:
                    raise PipelineError('MafFilter column conservation failed')
                report.update(discarded_columns=counts['drop'],short_passthrough_columns=counts['short'],
                              tested_columns=counts['drop']+counts['keep'])
                if not report['tested_columns']:
                    raise PipelineError('No input block reached the MafFilter window size')
            report['retained_columns']=after['alignment_columns']
            atomic_json(work/'after.json',after)
            atomic_json(work/'report.json',report)
            row=dict(dataset_id=config['dataset_id'],maf=str(selected),maf_sha256=sha256(source),reference=ref,
                     samples=str(data['cohort']),samples_sha256=sha256(data['cohort']),
                     coordinate_state='unique',evaluation_state='pending')
            write_tsv(work/'wga_inputs.tsv',list(row),[row])
            return report
        report=coordinate_audit(data['source'],data['reference'],data['samples'],work/'conversion_audit.sqlite',work/'conversion_reused.bed.gz')
        if report['query_reused_unique_bp'] or report['reference_reused_unique_bp']:raise PipelineError('Coordinate-unique handoff failed independent MAF recheck')
        atomic_json(work/'conversion_audit.json',report)
        atomic_json(work/'source_maf.json',dict(sha256=data['maf_sha256']))
        return convert_maf(data['source'],data['reference'],data['samples'],config['reference_sequences'],work,output,config['dataset_id'])

    if runtime:
        with runtime:return stage(output,signature,action,args.resume)
    return stage(output,signature,action,args.resume)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--step',choices=sorted(FIELDS),required=True)
    parser.add_argument('--config',type=Path,required=True);parser.add_argument('--output-dir',type=Path,required=True)
    parser.add_argument('--resume',action='store_true');parser.add_argument('--allow-local',action='store_true')
    args=parser.parse_args()
    try:print(json.dumps(run(args),sort_keys=True));return 0
    except (OSError,ValueError,KeyError,sqlite3.Error,subprocess.SubprocessError) as exc:
        print('ERROR: '+str(exc),file=sys.stderr);return 1


if __name__=='__main__':raise SystemExit(main())
