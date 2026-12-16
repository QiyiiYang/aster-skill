# L1-03: WGS & Target Capture — Quality Control & Data Preparation

Before a concrete analysis, follow the [Skill-wide user-confirmation rule](analysis-confirmation.md).
Confirm all task-required information/choices and the proposed parameter/resource
plan with the user first. Defaults, examples and discovered file values are not
confirmation. Reuse explicit confirmations that still apply; wait on unresolved
required items instead of deciding for the user.

**Layer**: L1 — QC for `fastq:wgs` and `fastq:target-capture`
**Input**: Paired-end FASTQ (Illumina)
**Output**: Clean reads → Layer 2 ([A] locus assembly, [B] BUSCO, [C] reference mapping) or WASTER (direct)

Same QC pipeline for WGS and target-capture — the data source differs, but the preprocessing is identical.

## Pipeline Overview

```
Raw FASTQ
  → [1] FastQC → 01_fastqc_raw/        (initial quality assessment)
    → [2] fastp  → 02_trimmed/          (trimmed FASTQ and reports)
      → [3] FastQC → 03_fastqc_trimmed/ (post-trimming quality validation)
        → Clean reads → Layer 2 or WASTER
```

### Output Directory Structure

| Directory | Step | Content |
|------|:---:|------|
| `01_fastqc_raw/` | Initial QC | Per-sample FastQC HTML and combined multiqc_report.html |
| `02_trimmed/` | Trimming | Trimmed `*_R1.trimmed.fastq.gz` / `_R2` and fastp JSON/HTML reports |
| `03_fastqc_trimmed/` | Validation | Post-trimming FastQC HTML per sample and combined multiqc_report.html |
| `cleaned_reads.tsv` | Handoff | Validated sample/r1/r2/qc_report/qc_status manifest |
| `qc_manifest.complete.json` | Completion receipt | Manifest/input fingerprints and actual counts |

> **Why no organelle filtering?** CAPTUS/GetOrganelle extract plastid/mito from raw reads directly. WASTER k-mer matching is robust to organellar reads. BUSCO extracts nuclear orthologs only. Bowtie2 pre-filtering is unnecessary overhead.

## Step-by-Step

### Step 1: Initial Quality Check

```bash
# Single sample
fastqc sample_R1.fastq.gz sample_R2.fastq.gz -o qc_raw/ -t 8

# Batch
for f in *_R1.fastq.gz; do
    base=$(basename "$f" _R1.fastq.gz)
    fastqc "${base}_R1.fastq.gz" "${base}_R2.fastq.gz" -o qc_raw/ -t 4
done

# Aggregate report
multiqc qc_raw/ -o qc_raw/
```

**Check**: per-base quality >Q30 for ≥85% of bases; adapter content <1%; GC content matches expectation.

### Step 2: Adapter Trimming + Quality Filtering

#### Option A: Trimmomatic (standard, widely cited)

```bash
# Paired-end
trimmomatic PE -threads 8 -phred33 \
    sample_R1.fastq.gz sample_R2.fastq.gz \
    sample_R1.trimmed.fastq.gz sample_R1.unpaired.fastq.gz \
    sample_R2.trimmed.fastq.gz sample_R2.unpaired.fastq.gz \
    ILLUMINACLIP:TruSeq3-PE.fa:2:30:10 \
    LEADING:3 TRAILING:3 \
    SLIDINGWINDOW:4:15 \
    MINLEN:36

# Batch
for f in *_R1.fastq.gz; do
    base=$(basename "$f" _R1.fastq.gz)
    trimmomatic PE -threads 8 -phred33 \
        "${base}_R1.fastq.gz" "${base}_R2.fastq.gz" \
        "${base}_R1.trimmed.fastq.gz" "${base}_R1.unpaired.fastq.gz" \
        "${base}_R2.trimmed.fastq.gz" "${base}_R2.unpaired.fastq.gz" \
        ILLUMINACLIP:TruSeq3-PE.fa:2:30:10 \
        LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36
done
```

| Parameter | Description | Rationale |
|------|------|------|
| `ILLUMINACLIP` | Remove adapters (2 mismatches allowed, seed score ≥30) | Essential for target capture — adapter dimers common |
| `LEADING:3` | Trim 5' bases with quality <3 | Remove low-quality starts |
| `TRAILING:3` | Trim 3' bases with quality <3 | Remove low-quality tails |
| `SLIDINGWINDOW:4:15` | Trim when 4-base window average <15 | Standard Illumina threshold |
| `MINLEN:36` | Discard reads shorter than 36 bp | Short reads cannot be uniquely mapped/assembled |

#### Option B: fastp (faster, auto-detects adapters)

```bash
# Single sample
fastp -i sample_R1.fastq.gz -I sample_R2.fastq.gz \
    -o sample_R1.trimmed.fastq.gz -O sample_R2.trimmed.fastq.gz \
    --detect_adapter_for_pe \
    --qualified_quality_phred 15 \
    --unqualified_percent_limit 40 \
    --length_required 36 \
    --thread 8 \
    -j sample_fastp.json -h sample_fastp.html

# Batch
for f in *_R1.fastq.gz; do
    base=$(basename "$f" _R1.fastq.gz)
    fastp -i "${base}_R1.fastq.gz" -I "${base}_R2.fastq.gz" \
        -o "${base}_R1.trimmed.fastq.gz" -O "${base}_R2.trimmed.fastq.gz" \
        --detect_adapter_for_pe \
        --qualified_quality_phred 15 --unqualified_percent_limit 40 \
        --length_required 36 --thread 8 \
        -j "${base}_fastp.json" -h "${base}_fastp.html"
done
```

### Step 3: Post-QC Verification

```bash
fastqc sample_R1.trimmed.fastq.gz sample_R2.trimmed.fastq.gz -o qc_clean/ -t 8
multiqc qc_clean/ -o qc_clean/
```

## Completed-QC handoff

L2 target-recovery entries consume completed QC from this layer. CAPTUS clean or additional trimming is not embedded downstream.
Both QC shells first archive prior handoff manifests and receipts in manifest_history, retaining existing reads and reports.
Only after all expected samples finish do they call publish_qc_manifest.py. It checks gzip, paired-end consistency and
post-filter fastp counts. Any sample failure prevents cohort publication. The manifest stores absolute paths, qc_status=complete and layout=paired.

Set DATA_TYPE=wgs or target-capture at runtime, if applicable. The default is unspecified and is propagated in the manifest.
Existing QC results can be independently validated and published with publish_qc_manifest.py --output-dir /path/to/qc --samples S1 S2
--data-type target-capture. File layout must match the table, with fastp JSON at 02_trimmed/S1_fastp.json.
Other QC methods need verified compatible count reports. File-integrity validation does not establish contamination status.

## Target Capture Specifics

- **Do NOT remove PCR duplicates**: enrichment libraries have biased fragment representation — duplicate removal can discard real signal.
- **Adapter trimming is critical**: adapter dimers are common due to low input DNA in enrichment protocols.

## WGS Specifics

- After QC, route eligible reads to WASTER, target-locus recovery, or reference
  mapping as appropriate. For high-coverage WGS, retain the recommendation to
  assemble/recover target regions first using the appropriate L2 target-recovery
  route. This is target/locus assembly, not whole-genome assembly or annotation.

## QC Script Templates

Two ready-to-use templates with `{{PLACEHOLDER}}` syntax. Works for both WGS and target capture — only `{{MINLEN}}` differs.

### Placeholders

| Placeholder | Description | Example |
|------|------|------|
| `{{READS_DIR}}` | Input reads directory (absolute path) | `/mnt/d/.../raw_reads/target_capture` |
| `{{OUTPUT_DIR}}` | Output directory (absolute path) | `/mnt/d/.../qc_results/my_project` |
| `{{SAMPLE_LIST}}` | Bash array of sample basenames | `"Asclepias_foliosa" "Asclepias_incarnata"` |
| `{{JOBS}}` | Number of parallel jobs | `4` |
| `{{THREADS_PER_JOB}}` | Threads per job (per sample) | `4` |
| `{{CONDA_ENV}}` | Conda environment name | `aster_skill` |
| `{{MINLEN}}` | Minimum read length (36 TC / 50 WGS) | `36` |
| `{{JOB_NAME}}` | SLURM job name (slurm only) | `qc_fastq` |
| `{{PARTITION}}` | SLURM partition (slurm only) | `sugon` |
| `{{TOTAL_CPUS}}` | SLURM `--cpus-per-task` (JOBS × THREADS_PER_JOB, slurm only) | `16` |
| `{{TIME}}` | SLURM time limit (slurm only) | `04:00:00` |

### Usage

1. Fill the JSON configuration using confirmed inputs, samples and resource budgets.
2. Render into a separate job directory using the installed scripts/render_template.py.
3. Review commands and budgets and use an allocated compute node. Configure work storage through the site profile when staging is needed.
4. Run bash qc_fastq_local.sh or submit sbatch qc_fastq_slurm.sh. Hand off cleaned_reads.tsv after complete success.
- **High coverage**: QC → target-region assembly/recovery → per-locus alignments
  and gene/species trees. If whole-genome assemblies already exist, their
  applicable downstream routes are also available; no detailed genome assembly
  or annotation protocol is provided here.

## Dependencies

| Tool | Version | Purpose |
|------|:---:|------|
| FastQC | ≥0.11.9 | Initial quality check |
| fastp or Trimmomatic | ≥0.23 / ≥0.39 | Adapter trimming + quality filtering |
| MultiQC | ≥1.14 | Aggregate QC reports |
| Python + Biopython | Compatible with the selected environment | FASTQ pairing/integrity checks during cleaned_reads.tsv publication |

## Output → Layer 2

Clean nuclear reads → [A] target capture locus assembly ([L2-02-target-capture-assembly](pipeline-L2-02-target-capture-assembly.md)), [B] BUSCO ([L2-03-busco](pipeline-L2-03-busco.md)), or WASTER ([L1-01-waster](pipeline-L1-01-waster.md)).
