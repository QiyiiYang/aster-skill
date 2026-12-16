"""Strict single-copy BUSCO collection from an explicit cohort and lineage."""
from collections import Counter, defaultdict
from pathlib import Path
import re
from Bio import SeqIO
from Bio.Seq import Seq
from workflow_io import PipelineError, file_info, read_tsv, write_tsv
from validate_busco import busco_summary

DNA=set('ACGTRYSWKMBDHVN')
AA=set('ACDEFGHIKLMNPQRSTVWYBXZJUO*')


def safe(value):
    if not isinstance(value,str) or not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*',value):
        raise PipelineError(f'Unsafe sample/marker label: {value}')
    return value


def iter_fasta(path,protein=False):
    seen=set()
    with Path(path).open(encoding='utf-8') as handle:
        if not next((s for s in handle if s.strip()),'').startswith('>'):
            raise PipelineError(f'FASTA header required: {path}')
        handle.seek(0)
        for rec in SeqIO.parse(handle,'fasta'):
            sequence=str(rec.seq).upper()
            if rec.id in seen or not sequence or not set(sequence)<=(AA if protein else DNA):
                raise PipelineError(f'Invalid/duplicate/empty FASTA: {path}: {rec.id}')
            if not protein and not set(sequence)&set('ACGT'):
                raise PipelineError(f'No resolved nucleotide bases: {path}')
            seen.add(rec.id); yield rec.id,sequence
    if not seen: raise PipelineError(f'Empty FASTA: {path}')


def fasta(path,protein=False):
    return dict(iter_fasta(path,protein))


def lineage_info(directory):
    directory=Path(directory).resolve(strict=True)
    cfg=directory/'dataset.cfg'
    if not directory.is_dir() or not cfg.is_file(): raise PipelineError('Explicit local lineage with dataset.cfg required')
    values={}
    for line in cfg.read_text().splitlines():
        if '=' in line and not line.lstrip().startswith('#'):
            key,value=line.split('=',1); values[key.strip()]=value.strip()
    hmms={safe(p.stem) for p in (directory/'hmms').glob('*.hmm')}
    scores=[]
    if (directory/'scores_cutoff').is_file():
        for line in (directory/'scores_cutoff').read_text().splitlines():
            if line.strip() and not line.lstrip().startswith('#'): scores.append(safe(line.split()[0]))
        if len(scores)!=len(set(scores)): raise PipelineError('Duplicate lineage score-cutoff marker')
    if hmms and scores and hmms!=set(scores): raise PipelineError('Lineage HMM/score marker inventories disagree')
    loci=hmms or set(scores)
    if not loci: raise PipelineError('Lineage requires hmms/*.hmm or scores_cutoff marker inventory')
    if values.get('number_of_BUSCOs') and int(values['number_of_BUSCOs'])!=len(loci):
        raise PipelineError('Lineage marker count does not match dataset.cfg')
    return dict(path=str(directory),name=safe(values.get('name') or directory.name),loci=sorted(loci),
        files={str(p.relative_to(directory)):file_info(p) for p in sorted(directory.rglob('*')) if p.is_file()})


def manifest(path,operation,mode=None):
    path=Path(path).resolve(strict=True)
    rows=read_tsv(path,('sample',)); seen=set(); sources=set()
    for row in rows:
        safe(row['sample']); row['taxon']=row.get('taxon') or row['sample']; safe(row['taxon'])
        if row['sample'] in seen: raise PipelineError('Duplicate sample label')
        seen.add(row['sample'])
        if operation=='run':
            if mode and row.get('mode') and row['mode']!=mode:
                raise PipelineError('Manifest mode conflicts with explicitly selected mode')
            row['mode']=row.get('mode') or mode
            if row['mode'] not in ('genome','transcriptome','proteins'): raise PipelineError('Explicit genome/transcriptome/proteins mode required')
            row['input_fasta']=row.get('input_fasta') or (row.get('protein_fasta') if row['mode']=='proteins' else None)
            if not row['input_fasta']: raise PipelineError('Manifest requires input_fasta (or protein_fasta for proteins mode)')
            required=['input_fasta']
        else:
            if not row.get('busco_dir'): raise PipelineError('Collection manifest requires sample and busco_dir')
            required=['busco_dir']
        row['source_files']={}
        for key in required+['cds_fasta','protein_fasta']:
            if not row.get(key): continue
            p=Path(row[key]); p=(p if p.is_absolute() else path.parent/p).resolve(strict=True)
            row[key]=str(p)
            if key=='busco_dir':
                if not p.is_dir(): raise PipelineError('busco_dir must be a directory')
                row['source_files'][key]={str(q.relative_to(p)):file_info(q) for q in sorted(p.rglob('*')) if q.is_file()}
            else: row['source_files'][key]=file_info(p)
        source=row[required[0]]
        if operation=='run' and row['mode']=='proteins' and row.get('protein_fasta') and row['protein_fasta']!=source:
            raise PipelineError('protein_fasta must match the proteins-mode input_fasta')
        if source in sources: raise PipelineError('Same input/result is assigned to multiple samples')
        sources.add(source)
    return rows


def coding_pair(dna,protein,table):
    if len(dna)%3: raise PipelineError('Invalid coding frame in CDS')
    translated=str(Seq(dna).translate(table=table))
    if translated.removesuffix('*')!=protein.removesuffix('*'):
        raise PipelineError('CDS translation does not match the BUSCO protein')


def verify_sources(rows):
    for row in rows:
        for key,before in row.get('source_files',{}).items():
            path=Path(row[key])
            after=({str(p.relative_to(path)):file_info(p) for p in sorted(path.rglob('*')) if p.is_file()}
                if key=='busco_dir' else file_info(path))
            if after!=before: raise PipelineError('BUSCO source input/result changed during processing')


def inspect_sample(row,lineage,genetic_code=1):
    root=Path(row['busco_dir']); stats=busco_summary(root)
    tables=list(root.rglob('full_table.tsv'))
    table=tables[0]
    if table.parent.name!='run_'+lineage['name']:
        raise PipelineError('Result lineage name differs from explicitly specified lineage')
    markers=defaultdict(list)
    for line in table.read_text().splitlines():
        if line.strip() and not line.startswith('#'):
            fields=line.split('\t'); markers[safe(fields[0])].append(fields)
    if set(markers)!=set(lineage['loci']) or stats['total']!=len(lineage['loci']):
        raise PipelineError('Result marker inventory does not match explicit lineage')
    singles={l for l,values in markers.items() if values[0][1]=='Complete'}
    for locus,values in markers.items():
        if values[0][1]!='Duplicated' and len(values)!=1:
            raise PipelineError('Repeated BUSCO marker row outside duplicated status')
        if values[0][1]=='Complete' and (len(values[0])<3 or not values[0][2]):
            raise PipelineError('Complete BUSCO marker has no source sequence ID')
    folder=table.parent/'busco_sequences/single_copy_busco_sequences'
    files={kind:{safe(p.stem):p for p in folder.glob('*'+suffix)} for kind,suffix in (('protein','.faa'),('nucleotide','.fna'))}
    for kind,found in files.items():
        if set(found)-singles: raise PipelineError('Single-copy sequence exists for a non-single-copy/unknown BUSCO')
    if set(files['protein'])!=singles: raise PipelineError('Complete single-copy BUSCO protein files are missing')
    if not singles: raise PipelineError('Sample has zero complete single-copy markers; review cohort explicitly')
    source_cds=fasta(row['cds_fasta']) if row.get('cds_fasta') else None
    source_pep=fasta(row['protein_fasta'],True) if row.get('protein_fasta') else None
    records=[]
    for locus in sorted(singles):
        aa_path=files['protein'][locus]; peptides=fasta(aa_path,True)
        if len(peptides)!=1: raise PipelineError('Expected exactly one record per single-copy BUSCO FASTA')
        identifier,protein=next(iter(peptides.items()))
        if source_pep is not None and source_pep.get(identifier)!=protein:
            raise PipelineError('BUSCO protein ID/sequence absent from original protein set')
        if source_pep is not None and markers[locus][0][2]!=identifier:
            raise PipelineError('Single-copy protein ID differs from BUSCO full-table assignment')
        dna=None; dna_id=''; dna_path=None; method='unavailable'
        if locus in files['nucleotide']:
            dna_path=files['nucleotide'][locus]; nucleotides=fasta(dna_path)
            if len(nucleotides)!=1: raise PipelineError('Expected one nucleotide record per single-copy marker')
            dna_id,dna=next(iter(nucleotides.items())); method='native_cds'
        elif source_cds is not None:
            if source_pep is None: raise PipelineError('CDS backmapping requires original protein_fasta identity evidence')
            if identifier not in source_cds: raise PipelineError('BUSCO protein ID missing from provided CDS set')
            dna=source_cds[identifier]; dna_id=identifier; dna_path=Path(row['cds_fasta']); method='matched_source_cds'
        if dna is not None: coding_pair(dna,protein,genetic_code)
        records.append(dict(locus=locus,protein=protein,protein_id=identifier,protein_file=str(aa_path),
            nucleotide=dna,nucleotide_id=dna_id,nucleotide_file=str(dna_path) if dna_path else '',cds_source=method))
    return dict(stats=stats,statuses={l:v[0][1] for l,v in markers.items()},records=records,full_table=str(table))


def collect(work,rows,lineage,sequence_type,final_root,genetic_code=1,cancel=None):
    inspected=[]
    for row in rows:
        if cancel is not None and cancel.is_set(): raise PipelineError('BUSCO collection cancelled')
        inspected.append((row,inspect_sample(row,lineage,genetic_code)))
    all_dna=all(rec['nucleotide'] is not None for _,sample in inspected for rec in sample['records'])
    selected=('nucleotide' if all_dna else 'protein') if sequence_type=='auto' else sequence_type
    if selected=='nucleotide' and not all_dna:
        raise PipelineError('Nucleotide export requires CDS for every recovered single-copy marker; provide matched CDS or explicitly choose protein')
    directory=work/'per_locus'; directory.mkdir()
    mapping=[]; coverage=[]; reports=[]; counts=Counter(); origins=[]
    for row,sample in inspected:
        reports.append(dict(sample=row['sample'],taxon=row['taxon'],screen_policy=row.get('screen_policy','unspecified'),**sample['stats']))
        origins.append(dict(sample=row['sample'],taxon=row['taxon'],busco_dir=row['busco_dir'],
            protein_fasta=row.get('protein_fasta',''),cds_fasta=row.get('cds_fasta','')))
        recovered={rec['locus']:rec for rec in sample['records']}
        for locus in lineage['loci']:
            rec=recovered.get(locus); status=sample['statuses'][locus]
            coverage.append(dict(sample=row['sample'],locus=locus,busco_status=status,
                exported=int(rec is not None),reason='exported' if rec else status.lower()))
            if rec is None: continue
            if cancel is not None and cancel.is_set(): raise PipelineError('BUSCO export cancelled')
            counts[locus]+=1
            with (directory/(locus+'.fasta')).open('a') as handle:
                handle.write(f'>{row["sample"]}\n{rec[selected]}\n')
            mapping.append(dict(locus=locus,record_id=row['sample'],sample=row['sample'],taxon=row['taxon'],
                original_id=rec[selected+'_id'],native_file=rec[selected+'_file'],
                protein_id=rec['protein_id'],protein_file=rec['protein_file'],cds_source=rec['cds_source']))
    loci=[dict(locus=l,observed_samples=counts[l],expected_taxa=len(rows),occupancy_pct=100*counts[l]/len(rows),
        sequence_type=selected,copy_state='single_copy_busco') for l in lineage['loci'] if counts[l]]
    verify_sources(rows)
    write_tsv(work/'sequence_map.tsv',list(mapping[0]),mapping)
    write_tsv(work/'sample_map.tsv',['sample','taxon'],[{k:r[k] for k in ('sample','taxon')} for r in rows])
    write_tsv(work/'occupancy.tsv',list(coverage[0]),coverage)
    write_tsv(work/'loci.tsv',list(loci[0]),loci)
    write_tsv(work/'assessment.tsv',list(reports[0]),reports)
    write_tsv(work/'busco_results.tsv',list(origins[0]),origins)
    write_tsv(work/'l3_inputs.tsv',['fasta_dir','sequence_map','sample_map','loci','sequence_type','copy_state',
        'expected_taxa','min_length','gene_tree_entry','requires_cds'],[
        dict(fasta_dir=str(final_root/'per_locus'),sequence_map=str(final_root/'sequence_map.tsv'),
            sample_map=str(final_root/'sample_map.tsv'),loci=str(final_root/'loci.tsv'),sequence_type=selected,
            copy_state='single_copy_busco',expected_taxa=len(rows),min_length=300 if selected=='nucleotide' else 100,
            gene_tree_entry='L3-04-nucleotide' if selected=='nucleotide' else 'blocked_requires_CDS',
            requires_cds=int(selected=='protein'))])
    return dict(samples=len(rows),loci=len(loci),complete_loci=sum(counts[l]==len(rows) for l in counts),sequence_type=selected)
