# L2-01: Assembly

Before a concrete analysis, follow the [Skill-wide user-confirmation rule](analysis-confirmation.md).
Confirm all task-required information/choices and the proposed parameter/resource
plan with the user first. Defaults, examples and discovered file values are not
confirmation. Reuse explicit confirmations that still apply; wait on unresolved
required items instead of deciding for the user.

Includes executable RNA assembly, coding-sequence/protein preparation and
scope guidance for whole-genome assembly/annotation. Target assembly is separate in [L2-02-target-capture-assembly](pipeline-L2-02-target-capture-assembly.md).

## RNA assembly and downstream preparation

Input is `cleaned_reads.tsv` from [L1-02 RNA QC](pipeline-L1-02-rna-seq-qc.md), or
an externally prepared RNA manifest with the same fields and confirmed QC completion. This entry does not rerun BBDuk.

```text
QC RNA reads → Trinity → TransDecoder 5.7.1 → valid CDS
  → CD-HIT-EST deduplication → representative-CDS translation → BLASTP source-evidence screening
  → protein_inputs.tsv → L2-03 BUSCO assessment
  → the same protein sets and quality reports enter the implemented L2-05 RNA OrthoFinder entry
```

Entry is `rna_pipeline.py`, with `rna_prepare.sh` / `rna_prepare_slurm.sh` wrappers.
The retained `rna_trinity.sh` name delegates to the same L2 driver. Requires Python 3.10+, Biopython
and installed tools. Internal Java/Perl/Salmon dependencies must be available in the explicit environment.
Samples run serially. Each active tool uses the configured threads.

### Manifest and configuration

The `--samples` TSV requires `sample,data_type,layout,r1,r2`, with optional `strandedness`.
Use the L1 manifest directly. Relative paths resolve against its directory. WGS is rejected. Paired-end strandedness is RF/FR,
single-end is F/R. Leave unknown values empty and r2 empty for single-end reads. Integrity and pairing are checked again before assembly.

The separate L2 JSON does not accept BBDuk/adapter/QC parameters.

```json
{
  "tools": {
    "trinity": "/path/env/bin/Trinity",
    "longorfs": "/path/env/bin/TransDecoder.LongOrfs",
    "predict": "/path/env/bin/TransDecoder.Predict",
    "cd_hit_est": "/path/env/bin/cd-hit-est",
    "makeblastdb": "/path/env/bin/makeblastdb",
    "blastp": "/path/env/bin/blastp"
  },
  "target_reference": "/path/references/target_proteins.faa",
  "contaminant_reference": null,
  "threads": 16,
  "memory_gb": 64,
  "cdhit_memory_mb": 4000,
  "min_orf_aa": 50,
  "cdhit_identity": 0.98,
  "blast_evalue": 1e-20,
  "min_identity": 30,
  "min_query_coverage": 50,
  "score_ratio": 1.2,
  "max_target_seqs": 25,
  "screen_policy": "report-only",
  "timeout_seconds": 172800,
  "trinity_normalize_reads": true,
  "transdecoder_version": "5.7.1"
}
```

Tools support argv-array prefixes. File arguments must be absolute. References resolve against the configuration.
resource_files can record additional dependency signatures. Target protein references should cover the actual taxon. A non-target reference
is optional. Reference IDs must be unique. Internal and terminal `*` are retained as confirmed by the user. Originals remain unchanged.
Use TransDecoder 5.x LongOrfs/Predict, checking 5.7.1 by default. Do not mix with 7.x.
A reference FASTA is not a Predict BLAST-hit table. LongOrfs minimum length is 50 aa.
Trinity retains default normalization. Only a false configuration value adds --no_normalize_reads.
CDS translation uses the standard nuclear genetic code. Parameters are development starting points, with dataset suitability requiring review.

### Execution and products

Within a SLURM allocation, activate the appropriate environment or set dependency PATH.

```bash
/path/env/bin/python pipeline-templates/L2-01-assembly/rna_pipeline.py \
  --samples /work/run01/rna_qc/cleaned_reads.tsv --config /work/assembly.json \
  --output-dir /work/run01/rna_assembly --scratch-root /scratch/job01
```

Wrappers set PATH through explicit ENV_BIN_DIR. Render, audit and submit. Threads and each tool's memory must fit
the allocation, allowing overhead. Create LOG_DIR outside output before submission. Scratch must exist,
remain separate from persistent output and have sufficient space for work files and retained products.
Trinity work files reside in scratch. Final products/logs/checkpoints reside in persistent output.
Record the scratch path. Its lifecycle is managed by the allocation/project. It is not automatically deleted.
Production requires SLURM. --allow-local is reserved for explicitly scoped small tests.

Sample directories retain existing stage identifiers.

| Directory | Contents |
|---|---|
| `02_transcripts/` | transcripts.fa, Trinity logs and scratch path |
| `03_coding/` | Original predicted CDS/PEP, valid CDS and coding_review.tsv |
| `04_nonredundant/` | Matched-ID CDS/proteins, clusters and ID maps |
| `05_screening/` | Screened/excluded CDS/proteins, BLAST hits and screening.tsv |

L2 does not copy or rerun L1 01_qc. run.json/versions.json save execution signatures/versions.
summary.tsv/results.tsv contain input quality, products and paths. protein_inputs.tsv supports
independent BUSCO execution in [L2-03-busco](pipeline-L2-03-busco.md). complete.json is published only after all samples
succeed. It does not indicate BUSCO completion.

The subsequent RNA route enters [L2-05-orthofinder](pipeline-L2-05-orthofinder.md) using
the complete protein sets produced under the selected screening policy. BUSCO reports provide quality evidence. Do not restrict input to BUSCO
hits. Preserve matched CDS, ID/cluster maps and sample identity. Both entries are implemented. Follow the
[input contract](orthofinder-inputs.md) to supply explicit gene/transcript/product
maps and transcript lengths. CD-HIT clusters cannot establish gene identity or recover lost gene copies.

CDS/PEP ID sets must agree. CDS with invalid frame length, insufficient length or all-unknown protein are logged in
review and excluded. Internal and terminal stops alone do not cause exclusion. Counts/status are logged in coding_review.
Proteins and CDS retain corresponding characters/codons without truncation or substitution with X/NNN. Every CDS belongs to exactly one CD-HIT cluster. Representatives match sources, and representative CDS are translated
to proteins with sample|ORF_ID identifiers. Retain original predictions and cluster members. Clustering at 98% may merge recent
duplicates. It does not perform cross-species deduplication or longest-isoform selection per gene.

Downstream RNA→OrthoFinder HOG/single-copy branches use matched **CDS** for alignment and tree inference.
Proteins and whole transcripts do not substitute for CDS at that stage. Proteins support BUSCO assessment and orthology inference.
Retrieve CDS using the same selected representative IDs. Resolve missing/translation-inconsistent records before proceeding, without switching isoforms or back-translating.

Target/non-target protein databases are searched separately using BLASTP, assigning target_supported, non_target_supported,
ambiguous or unresolved labels. Absence of a target hit does not establish contamination. Default report-only retains all
valid representatives. Explicit exclude-supported with a non-target database separates only non-target-supported sequences,
retaining ambiguous/unresolved records. Separated sequences and hit evidence are retained. A hit alone cannot prove origin.

Add --resume to the same command and verify input, parameter, tool/reference, shared-module and product SHA-256 values.
Use a new output directory after changing inputs/configuration/code. Failed logs/partial products are retained. Resume first archives public
summaries and completion markers, publishing again only after all checks pass. Inspect process ownership before handling locks.

## Whole-genome assembly and annotation scope

Retain high-level upstream advice. Detailed whole-genome assembly/annotation software selection, technical plans,
parameters, scripts and automatic execution are outside this scope. RNA assembly and separate target assembly remain supported.

- High-coverage WGS assembly-first advice means [L2-02 target-region assembly](pipeline-L2-02-target-capture-assembly.md), followed by locus alignment and tree inference.
- For HiFi/ONT long reads, recommend external genome assembly and necessary annotation before returning products.
- Existing genome FASTA can enter [WASTER](pipeline-L1-01-waster.md) or [BUSCO](pipeline-L2-03-busco.md) as appropriate. Prepared proteins/CDS support [OrthoFinder](pipeline-L2-05-orthofinder.md) for explicit needs. Reliable WGA can enter [site-based inference](pipeline-L4-02-site-based.md) when eligible.

Before downstream analysis, confirm sample identity, quality, ploidy/haplotype representation and method prerequisites. Method sources are collected in root
references/citations.md. Real RNA end-to-end and biological validation still require SLURM execution.
Tool substitutes do not establish actual assembly or assessment performance.

## RNA translation boundary

The current L2-01 RNA preparation translates CDS with standard nuclear code 1,
including representative validation. It does not expose a nonstandard-code
setting. Confirm this code is appropriate before preparing that RNA run.
Unknown or nonstandard codes block this entry. Do not assume code 1 or relabel
its translated products with a different code downstream. Matched externally
prepared CDS/proteins require an independently supported L2-05 input contract.
The current RNA wrapper also requires upstream source/assessment evidence.
A general adapter for external nonstandard-code RNA products remains unavailable.
Terminal and internal stops remain retained under the confirmed policy.
