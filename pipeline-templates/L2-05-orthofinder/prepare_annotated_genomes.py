#!/usr/bin/env python3
"""Existing genome FASTA + GFF3 -> longest coding representatives and matched WGDI inputs.

Uses Biopython and disk-backed FASTA/GFF indexes, not ID-suffix heuristics or
annotation prediction. Run inside a scheduler allocation for production data.
"""
from __future__ import annotations
import argparse
from collections import Counter
from contextlib import ExitStack
import gzip
import json
from pathlib import Path
import shutil
import sys
import tempfile
from urllib.parse import quote
import Bio
from Bio import SeqIO
from Bio.Data import CodonTable
from Bio.Seq import Seq

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from workflow_io import PipelineError, atomic_json, digest, file_info, read_tsv, stage, write_tsv
from execution_context import allocation_id, allocation_nodes
from orthofinder_inputs import location, safe
from genome_annotation import parse_gff, selected_sequences, splice, transcripts


class UnresolvedTie(PipelineError):
    pass


def load_manifest(path):
    result=[]; seen=set()
    for row in read_tsv(path, ('sample','taxon','genome_fasta','gff','genetic_code','contigs')):
        name=safe(row['sample'],'sample')
        if name in seen or '|' in name or not row['taxon'].strip():
            raise PipelineError('Unique safe sample labels without | and explicit taxa required')
        seen.add(name)
        code=int(row['genetic_code'])
        if code not in CodonTable.unambiguous_dna_by_id:raise PipelineError('Unknown genetic code')
        table=CodonTable.unambiguous_dna_by_id[code]
        if set(table.stop_codons)&set(table.forward_table):raise PipelineError('Context-dependent genetic code is unsupported')
        sources={k:file_info(location(row[k],path.parent)) for k in ('genome_fasta','gff')}
        scope=row['contigs']
        if scope!='all':sources['contigs']=file_info(location(scope,path.parent))
        result.append(dict(sample=name,taxon=row['taxon'],genetic_code=code,contigs=scope,sources=sources))
    return result


def table_writer(stack,path,fields):
    import csv
    handle=stack.enter_context(path.open('w',encoding='utf-8',newline=''))
    writer=csv.DictWriter(handle,fields,delimiter='\t',lineterminator='\n')
    writer.writeheader();return writer


def fasta_write(handle,identifier,sequence):
    handle.write(f'>{identifier}\n')
    for i in range(0,len(sequence),80):handle.write(sequence[i:i+80]+'\n')


def choose_model(models,sequence,code,tie_policy):
    """CDS coding length minus a terminal stop == 3 * protein length for complete CDS.

    Rank before QC, so an invalid longest candidate is not replaced by a shorter
    valid product. UTR/exon/mRNA lengths never enter the ranking.
    """
    candidates=[]
    for model in models:
        if not model['cds']:continue
        cds=splice(sequence,model['cds'],model['feature']['strand'])
        terminal=len(cds)%3==0 and str(Seq(cds[-3:]).translate(table=code))=='*'
        model['coding_length']=len(cds)-(3 if terminal else 0)
        candidates.append(model)
    if not candidates:return None,[]
    longest=max(m['coding_length'] for m in candidates)
    ties=[m for m in candidates if m['coding_length']==longest]
    if len(ties)>1 and tie_policy=='error':raise UnresolvedTie('Equal longest proteins/CDS; confirm a tie policy')
    return min(ties,key=lambda m:m['feature']['id']),candidates


def write_selected_gff(handle,gene,model,gid,tid):
    def feature(kind,start,end,strand,attrs,phase='.'):
        encoded=';'.join(quote(k,safe='')+'='+quote(v,safe='') for k,v in attrs.items())
        handle.write('\t'.join([quote(gene['seqid'],safe=''),'aster-skill',kind,str(start),str(end),'.',strand,str(phase),encoded])+'\n')
    feature('gene',gene['start'],gene['end'],gene['strand'],{'ID':gid})
    tx=model['feature']
    feature('mRNA',tx['start'],tx['end'],tx['strand'],{'ID':tid,'Parent':gid})
    for i,p in enumerate(model['exons'],1):
        feature('exon',p['start'],p['end'],p['strand'],{'ID':tid+f'.exon{i}','Parent':tid})
    for p in model['cds']:
        feature('CDS',p['start'],p['end'],p['strand'],{'ID':gid+'.cds','Parent':tid},p['phase'])


def extract_sample(sample,options,root):
    name=sample['sample']; dest=root/'samples'/name;dest.mkdir(parents=True)
    decisions=[];isoforms=[];mapping=[];coordinates=[];validation=[];errors=[];counts=Counter()
    source=sample['sources'];code=sample['genetic_code']
    with tempfile.TemporaryDirectory(prefix='annotation-index-',dir=dest) as cache_name:
        cache=Path(cache_name);genome=Path(source['genome_fasta']['path'])
        if str(genome).endswith('.gz'):
            unpacked=cache/'genome.fa'
            with gzip.open(genome,'rb') as src,unpacked.open('wb') as out:shutil.copyfileobj(src,out)
            genome=unpacked
        index=SeqIO.index_db(str(cache/'genome.sqlite'),[str(genome)],'fasta')
        try:
            # Only one chromosome is materialized at a time, including while indexing lengths.
            lengths={key:len(index[key]) for key in index}
            if not lengths:raise PipelineError('Empty genome FASTA')
            selected=set(lengths) if sample['contigs']=='all' else {
                r['seqid'] for r in read_tsv(source['contigs']['path'],('seqid',))}
            if not selected or not selected<=set(lengths):raise PipelineError('Confirmed contigs are absent from genome FASTA')
            chrom_ids={key:f'{name}|c{i:06}' for i,key in enumerate(sorted(selected),1)}
            write_tsv(dest/'chromosome_map.tsv',['chromosome_id','original_seqid','length','selected'],[
                dict(chromosome_id=chrom_ids.get(key,''),original_seqid=key,length=value,selected=int(key in selected))
                for key,value in sorted(lengths.items())])
            db=parse_gff(source['gff']['path'],cache/'annotation.sqlite',lengths)
            try:
                # Every CDS must be attached to a transcript with one explicit gene parent.
                for parent in db.execute("SELECT DISTINCT p.parent,f.seqid FROM parents p JOIN features f ON f.line=p.line WHERE f.kind='CDS'"):
                    if parent[1] not in selected:continue
                    tx=db.execute('SELECT * FROM features WHERE id=?',(parent[0],)).fetchall()
                    if len(tx)!=1 or tx[0]['kind'] in ('gene','CDS','exon'):
                        raise PipelineError('CDS needs an explicit transcript→gene hierarchy; direct gene→CDS requires a resolved annotation adapter')
                    ancestors=db.execute('SELECT i.kind FROM parents p JOIN ids i ON i.id=p.parent WHERE p.line=?',(tx[0]['line'],)).fetchall()
                    if len(ancestors)!=1 or ancestors[0][0]!='gene':raise PipelineError('CDS transcript needs one explicit gene parent')
                with ExitStack() as stack:
                    proteins=stack.enter_context((dest/'proteins.fa').open('w'))
                    cdsh=stack.enter_context((dest/'cds.fa').open('w'))
                    mrnas=stack.enter_context((dest/'transcripts.fa').open('w'))
                    gff=stack.enter_context((dest/'selected.gff3').open('w'));gff.write('##gff-version 3\n')
                    trace=stack.enter_context((dest/'extraction.jsonl').open('w'))
                    cached_chrom=None;sequence=None
                    genes=db.execute("SELECT * FROM features WHERE kind='gene' ORDER BY seqid,start,end,id")
                    for number,gene_row in enumerate(genes,1):
                        gene=dict(gene_row);original=gene['id'];base=dict(sample=name,original_gene_id=original)
                        if gene['seqid'] not in selected:
                            decisions.append(dict(**base,status='outside_confirmed_contigs',reason='explicit_contig_scope'));continue
                        gid=f'{name}|g{number:06}';tid=f'{name}|t{number:06}'
                        try:
                            coding=db.execute("""SELECT 1 FROM parents gp JOIN features tx ON tx.line=gp.line
                                JOIN parents cp ON cp.parent=tx.id JOIN features cds ON cds.line=cp.line
                                WHERE gp.parent=? AND cds.kind='CDS' LIMIT 1""",(original,)).fetchone()
                            if not coding:
                                if options.noncoding_policy=='error':raise PipelineError('No annotated coding isoform; noncoding policy is error')
                                decisions.append(dict(**base,status='excluded_noncoding',reason='no_annotated_CDS'));continue
                            models=transcripts(db,gene)
                            if cached_chrom!=gene['seqid']:
                                sequence=index[gene['seqid']].seq;cached_chrom=gene['seqid']
                            model,candidates=choose_model(models,sequence,code,options.tie_policy)
                            if model is None:
                                if options.noncoding_policy=='error':raise PipelineError('No annotated coding isoform; noncoding policy is error')
                                decisions.append(dict(**base,status='excluded_noncoding',reason='no_annotated_CDS'));continue
                            for candidate in candidates:
                                isoforms.append(dict(**base,original_transcript_id=candidate['feature']['id'],
                                    cds_length=candidate['cds_length'],coding_length=candidate['coding_length'],
                                    transcript_length=candidate['transcript_length'] or '',selected=int(candidate is model),
                                    reason='longest_protein_CDS' if candidate is model else 'alternative_coding_isoform'))
                            mrna,cds,protein,info=selected_sequences(model,gene,sequence,code)
                            fasta_write(proteins,gid,protein);fasta_write(cdsh,gid,cds)
                            if mrna is not None:fasta_write(mrnas,tid,mrna)
                            mapping.append(dict(**base,original_transcript_id=model['feature']['id'],
                                source_cds_ids=json.dumps(info['source_cds_ids'],ensure_ascii=False),
                                source_protein_ids=json.dumps(info['source_protein_ids'],ensure_ascii=False),
                                gene_id=gid,transcript_id=tid,protein_id=gid,cds_id=gid,
                                chromosome_id=chrom_ids[gene['seqid']],original_seqid=gene['seqid'],
                                start=gene['start'],end=gene['end'],strand=gene['strand'],
                                transcript_length=len(mrna) if mrna is not None else '',
                                cds_length=len(cds),protein_length=len(protein)))
                            coordinates.append((chrom_ids[gene['seqid']],gid,gene['start'],gene['end'],gene['strand']))
                            counts[gene['seqid']]+=1
                            validation.append(dict(sample=name,protein_id=gid,genetic_code=code,terminal_stop=int(info['terminal_stop']),
                                internal_stop_count=len(info['internal_stop_positions']),internal_stop_positions=json.dumps(info['internal_stop_positions']),
                                annotation_translation_exceptions=json.dumps(info['annotation_translation_exceptions']),
                                ambiguous_amino_acids=info['ambiguous_amino_acids'],start_is_table_start=int(info['start_is_table_start']),
                                transcript_sequence_available=int(mrna is not None)))
                            trace.write(json.dumps(dict(sample=name,gene_id=gid,**info))+'\n')
                            write_selected_gff(gff,gene,model,gid,tid)
                            decisions.append(dict(**base,status='retained',reason='longest_protein_CDS'))
                        except (PipelineError,ValueError,KeyError) as exc:
                            decisions.append(dict(**base,status='invalid',reason=str(exc)))
                            # Unresolved ties and error policies never silently exclude genes.
                            if isinstance(exc,UnresolvedTie) or options.invalid_gene_policy=='error' or (
                                    'noncoding policy is error' in str(exc)):
                                errors.append(original+': '+str(exc))
            finally:db.close()
        finally:index.close()
    write_tsv(dest/'gene_decisions.tsv',['sample','original_gene_id','status','reason'],decisions)
    write_tsv(dest/'isoform_decisions.tsv',['sample','original_gene_id','original_transcript_id','cds_length','coding_length',
        'transcript_length','selected','reason'],isoforms)
    map_fields=['sample','original_gene_id','original_transcript_id','source_cds_ids','source_protein_ids','gene_id','transcript_id',
        'protein_id','cds_id','chromosome_id','original_seqid','start','end','strand','transcript_length','cds_length','protein_length']
    write_tsv(dest/'id_map.tsv',map_fields,mapping)
    write_tsv(dest/'transcript_map.tsv',['gene_id','transcript_id','protein_id','cds_id','transcript_length'],[
        {key:r[key] for key in ('gene_id','transcript_id','protein_id','cds_id','transcript_length')} for r in mapping])
    write_tsv(dest/'validation.tsv',['sample','protein_id','genetic_code','terminal_stop','internal_stop_count','internal_stop_positions',
        'annotation_translation_exceptions','ambiguous_amino_acids',
        'start_is_table_start','transcript_sequence_available'],validation)
    with (dest/'wgdi.gff').open('w') as handle:
        order=Counter()
        for chrom,gid,start,end,strand in sorted(coordinates,key=lambda x:(x[0],x[2],x[3],x[1])):
            order[chrom]+=1;handle.write(f'{chrom}\t{gid}\t{start}\t{end}\t{strand}\t{order[chrom]}\n')
    with (dest/'wgdi.lens').open('w') as handle:
        for chrom in sorted(selected):handle.write(f'{chrom_ids[chrom]}\t{lengths[chrom]}\t{counts[chrom]}\n')
    if errors:raise PipelineError(f'{name}: {len(errors)} invalid/unresolved genes; see partial gene_decisions.tsv; '+errors[0])
    if not mapping:raise PipelineError(f'{name}: no retained coding genes; no sample is silently omitted')
    shutil.copyfile(dest/'proteins.fa',root/'proteomes'/(name+'.fa'))
    return dict(sample=name,genes=len(mapping),transcripts_complete=all(r['transcript_length'] for r in mapping),
                statuses=dict(Counter(r['status'] for r in decisions)))


def run(options):
    if not options.allow_local and not allocation_id():raise PipelineError('Run in a scheduler allocation or explicitly use --allow-local for small checks')
    if allocation_nodes()!=1:raise PipelineError('This extraction is a single-node task; stage inputs to its local workspace')
    manifest=options.manifest.resolve();output=options.output_dir.resolve();samples=load_manifest(manifest)
    for sample in samples:
        for source in sample['sources'].values():
            if Path(source['path']).is_relative_to(output):raise PipelineError('Inputs cannot be inside the output directory')
    code_files=[Path(__file__),Path(__file__).with_name('genome_annotation.py'),Path(__file__).with_name('orthofinder_inputs.py'),
                Path(__file__).resolve().parents[1]/'workflow_io.py',Path(__file__).resolve().parents[1]/'execution_context.py']
    plan=dict(schema=2,selection='longest_protein_CDS_excluding_terminal_stop_from_score_only',stop_policy='retain_all_symbols_and_codons',samples=samples,
        manifest=file_info(manifest),tie_policy=options.tie_policy,noncoding_policy=options.noncoding_policy,
        invalid_gene_policy=options.invalid_gene_policy,biopython=Bio.__version__,python=sys.version,
        code={p.name:file_info(p) for p in code_files})
    def action(work):
        atomic_json(work/'plan.json',plan);(work/'proteomes').mkdir()
        results=[extract_sample(s,options,work) for s in samples]
        of=[];wgdi=[]
        for sample,result in zip(samples,results):
            name=sample['sample'];base=Path('samples')/name
            # Relative paths survive stage rename, scratch staging and copying a complete bundle.
            row=dict(sample=name,taxon=sample['taxon'],genetic_code=sample['genetic_code'],protein_fasta=(base/'proteins.fa').as_posix(),
                cds_fasta=(base/'cds.fa').as_posix(),transcript_map=(base/'transcript_map.tsv').as_posix(),
                id_map=(base/'id_map.tsv').as_posix(),transcripts_fasta=(base/'transcripts.fa').as_posix() if result['transcripts_complete'] else '')
            of.append(row);wgdi.append(dict(sample=name,protein_fasta=row['protein_fasta'],
                gff=(base/'wgdi.gff').as_posix(),len_file=(base/'wgdi.lens').as_posix()))
        write_tsv(work/'orthofinder_inputs.tsv',list(of[0]),of)
        write_tsv(work/'wgdi_inputs.tsv',list(wgdi[0]),wgdi)
        atomic_json(work/'summary.json',results)
        return dict(samples=len(samples),genes=sum(r['genes'] for r in results))
    return stage(output,digest(plan),action,options.resume)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest',type=Path,required=True)
    parser.add_argument('--output-dir',type=Path,required=True)
    parser.add_argument('--tie-policy',choices=('error','lexicographic'),required=True)
    parser.add_argument('--noncoding-policy',choices=('error','report_exclude'),required=True)
    parser.add_argument('--invalid-gene-policy',choices=('error','report_exclude'),required=True)
    parser.add_argument('--allow-local',action='store_true');parser.add_argument('--resume',action='store_true')
    options=parser.parse_args()
    try:print(json.dumps(run(options)))
    except (PipelineError,ValueError,KeyError,OSError) as exc:parser.exit(2,f'ERROR: {exc}\n')


if __name__=='__main__':main()
