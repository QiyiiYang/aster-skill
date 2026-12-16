# L1-01: WASTER — Direct Inference from Raw Reads & Assembled Genomes

Before a concrete analysis, follow the [Skill-wide user-confirmation rule](analysis-confirmation.md).
Confirm all task-required information/choices and the proposed parameter/resource
plan with the user first. Defaults, examples and discovered file values are not
confirmation. Reuse explicit confirmations that still apply; wait on unresolved
required items instead of deciding for the user.

**Input**: Any FASTQ (WGS, target capture, RNA-seq, RAD-seq) or assembled-genome FASTA — can be **mixed**
**Routing rules**: `tool-selector/references/data-routes.md` in the Skill root.

**Every tree-producing WASTER input route** now includes fixed-topology ML
lengths: WGS, RNA-seq, target capture, RAD/ddRAD/GBS, assembled genomes and mixed
input. `run`, `waster.sh` and its Slurm wrapper require this step; select IQ-TREE
or RAxML-NG, tool/version, model, SNP treatment and seed before inference. See
the [shared interface](waster-branch-lengths.md). No topology
search, dating or new support values are added. RAD has no mandatory reference
or mapping stage; see [RAD intake](rad-seq.md).

## Current development status

`waster_pipeline.py` now implements three explicit stages: `qc`, `plan`, and `run`.
The user chose **existing contamination reports**. FASTQ QC and those reports
produce a proposed sample split; the user must review it before mode 2 runs.
Mode 2 creates the shared DB; modes 3/4 infer the approved high_q backbone.
Mode 3 extracts each deferred query's SNPs against the same DB. All query rows
are then concatenated with the original high_q SNP matrix for one final mode-4
run with `-C -c high_q.nw`, producing one tree with every included sample.
Then the driver stages the finalized tree/panel to scratch and invokes the
shared `estimate_branch_lengths.py` implementation. Overall completion requires
verified ML lengths archived in `branch_lengths/`. No-query runs also execute
ML on the finalized backbone copy.
Reference genomes used in the DB also enter the backbone (`high_q`) as tree tips.
`query` defers a sample to the final combined placement; `omit` is an explicit user
decision to exclude it from all inference in this run, without deleting its data.

Read `references/waster-workflow.md` in the Skill root for complete schemas,
commands, review rules and resumable artifact layout. `waster.sh` runs a reviewed
plan; `waster_slurm.sh` submits that rendered wrapper. Their former three-column
gzip list and implicit environment activation are removed. `prepare_reads.py`
remains the independently usable decompression/BBMerge helper.

The driver has fixture-based workflow tests and a real WASTER mode-4 smoke check.
The original topology remains `final/all.nw`; root completion distinguishes
`topology_tree` from ML `final_tree=branch_lengths/branch_lengths.nw` and records
the selected `branch_alignment`. Re-render old configs with the six `BRANCH_*`
fields. Old completed tree/panel pairs can use the standalone ML helper in a
new output directory without repeating DB work.
Real-data mode-2/3 and biological validation remain pending; the supplied upstream
`SNP::add` negative-index concern is not resolved by this wrapper.

## Paired-read preparation

Paired reads can be decompressed separately or streamed directly into BBMerge.
Both routes validate input integrity and retain resumable per-sample outputs.
Use Python 3.10+ and an explicit BBMerge/Java installation. No environment is
activated implicitly. On a cluster, run data preparation through a reviewed SLURM
job. The historical storage-node execution exception in the source project is
not generalized to this module. Samples run serially to limit shared-storage I/O;
`--threads` controls only the current BBMerge process.

### Input manifest

Tab-separated, with a header:

```text
sample\ttaxon\tr1\tr2
sample_A\tSpecies_A\t/path/A_R1.fastq.gz\t/path/A_R2.fastq.gz
sample_B\tSpecies_B\t/path/B_R1.fastq.gz\t/path/B_R2.fastq.gz
```

The `\t` shown above means a real tab. Required columns: `sample`, `r1`, `r2`.
Optional `taxon` defaults to `sample`. Multiple biological individuals may share
a taxon label; mates must stay within one row. Relative source paths resolve
against the manifest directory. Sample IDs use ASCII letters, digits, `.`, `_`,
or `-`, starting with a letter/digit. Taxon labels and final WASTER paths must
not contain whitespace or Newick delimiters. Plain or gzip FASTQ inputs are
accepted and validated; the original files are never changed.

### Option A: decompress first, then merge

Commands assume the working directory is the Skill root:

```bash
python3 pipeline-templates/L1-01-waster/prepare_reads.py decompress \
  --manifest samples.tsv --output-dir /work/run01/decoded

python3 pipeline-templates/L1-01-waster/prepare_reads.py bbmerge \
  --manifest /work/run01/decoded/decompressed.tsv \
  --output-dir /work/run01/merged --bbmerge /path/to/bbmerge.sh \
  --threads 8 --heap 4g
```

Decompression writes each sample's `R1.fq` and `R2.fq` separately and preserves
the decoded bytes exactly. It reads gzip streams to EOF to check CRC/trailers,
then validates complete FASTQ records and synchronized mate IDs. Optional
`expected_r1_bytes` / `expected_r2_bytes` columns check decoded byte counts in
the decompression stage when reliable delivery metadata is available. Gzip
ISIZE is not used as a full-file size estimate.

### Option B: decode directly into BBMerge

```bash
python3 pipeline-templates/L1-01-waster/prepare_reads.py bbmerge \
  --manifest samples.tsv --output-dir /work/run02/merged \
  --bbmerge /path/to/bbmerge.sh --threads 8 --heap 4g
```

This follows the reference project's later streaming implementation: decompress
and validate each pair, interleave it into BBMerge stdin, and retain no separate
decoded R1/R2 copy. An explicit input pipe also avoids inheriting a half-closed
SSH stdin. When using a JAR directly, replace `--bbmerge` with:

```bash
--java /path/to/java --bbtools-jar /path/to/bbtools.jar
```

BBMerge outputs overlapping pairs as merged reads and retains both reads of each
unmerged pair. The final ordinary, uncompressed `waster.fq` concatenates merged
reads followed by interleaved unmerged reads. It checks:

```text
unmerged_reads = 2 × (input_pairs − merged_pairs)
final_reads = 2 × input_pairs − merged_pairs
```

Both zero-merge and all-merged samples are valid. BBMerge pair statistics must
agree with counted records; no quality-trimming or filtering options are silently
added. This stage does not replace upstream QC or adapter trimming. For already
trimmed inputs, provide those files in the manifest. Single-end and FASTA input
preparation are outside this paired-read helper's current scope.

### Outputs and resuming

```text
merged/
  plan.json                   # sources, cohort, tool and options
  sample_A/
    waster.fq                 # ordinary FASTQ for native WASTER input
    complete.json             # source signature, counts, output SHA-256
    bbmerge.log
    command.json
    ihist.txt
    read_lengths.tsv
  waster_input.tsv            # no header: taxon TAB one ordinary FASTQ path
  complete.json               # published only after every selected sample succeeds
```

Use the same command with `--resume` to verify source path/size/mtime, options,
tool signature and output SHA-256 before skipping completed samples. This
intentionally rereads completed output files. Changed inputs/options/code require
a new output directory. The cohort manifest is fixed for an output directory.
Failed staging directories are retained with `failure.json`; they are never
treated as completed data. The driver lock rejects simultaneous writers. After
a killed driver, confirm no process is running before removing a stale lock.
During resume, old public cohort lists and completion markers move to timestamped
`history/` directories until all output hashes pass. A failed revalidation leaves
no current public completion marker or input list.

For SLURM, render `prepare_reads_slurm.sh` using `scripts/render_template.py`,
audit the rendered file, and create `LOG_DIR` before submission. Keep `LOG_DIR`
outside `OUTPUT_DIR`, whose contents the Python driver owns. The template takes
absolute `PREPARE_SCRIPT` and `SAMPLE_LIST_FILE` paths, `PREPARE_STAGE` of
`decompress` or `bbmerge`, `RESUME` of `yes` or `no`, and explicit Java/JAR paths.
Set `TIMEOUT` to the per-sample BBMerge seconds allowed for the dataset.
Set SLURM memory above the Java heap to allow Python and native overhead. This
preparation job does not require WASTER's approximately 64 GB inference budget.

`--timeout` is a BBMerge wall-time limit per sample, default 3,600 seconds,
including stdin feeding and tool processing; it does not cap standalone
decompression or later output validation. Peak space must accommodate BBMerge
outputs plus their concatenated FASTQ, about twice the final FASTQ during
publication; option A additionally retains decoded R1/R2. Check dataset-specific
disk requirements before large jobs. Only newly created merged/unmerged staging
files are removed after concatenation, preserving the raw inputs and logs.

## WASTER Capabilities

WASTER accepts FASTQ reads and assembled-genome FASTA, including mixed input.
Its native list is two whitespace-delimited fields per record: name and one
uncompressed sequence-file path. It does not decode gzip. The project's coverage
and crown-age recommendations are routing guidance, not software-enforced limits.

## Required mode-2 database-design questions

After recommending WASTER, explicitly ask the user both questions and wait for
answers before selecting database representatives or drafting a mode-2 run:

1. **Are reference genomes available for this taxon, and may they be included in the mode-2 database? / 该类群是否有可用参考基因组，是否可以加入 mode 2 建库？**
2. **Do you have prior information about relationships among samples, such as groupings, relatedness or morphological differences? / 对样本关系是否有先验信息，例如类群划分、亲疏关系或形态差异？**

Confirm answers even if previous context suggests them. Unknown is not “no”.
With eligible reference genomes, recommend including them as uncompressed FASTA
in pattern/consensus discovery. With relationship priors, select representatives
to cover the user's diversity groups as evenly as the data permit. If both
answers are no, select species uniformly at random without replacement, then
choose a suitable prepared input for each selected species. Record the seed,
representative count and selection. Use morphology for representative selection;
it does not automatically constrain the molecular tree.

The full decision table and provenance rules are in the WASTER database-planning
section of `tool-selector/references/data-routes.md`. These are mandatory design
rules. Representative selection is implemented in `waster_pipeline.py plan`;
the standalone paired-read helper only prepares sequences.

For a selected database list of M input records, set `--sampled M` explicitly:
WASTER defaults to sampling at most 16 files in each of two separate stages.
Including a genome or representative in a longer manifest alone does not ensure
its participation. Example command shape after the questions and selection:

```text
waster --mode 2 -i db_inputs.tsv -o patterns.db --sampled M --seed SEED -t THREADS
```

Replace M, SEED and THREADS with recorded values. Each native input row has no
header and is `name TAB one_uncompressed_FASTA_or_FASTQ_path`. After mode 2,
apply the same index with mode 3 to the approved high_q cohort, including high_q
taxa outside the representative set, then use mode 4 for its backbone. Deferred
queries receive separate mode-3 calls and enter one combined mode-4 placement.
Mode 2 writes an index;
it does not infer a reference tree. Its representatives need not be identical
to the backbone taxa.

## Prerequisites

- WASTER installed (see [Environment Setup Wizard](../environment-setup-wizard/README.md))
- Coverage ≥ ~1× per sample
- Crown age < 100 Mya
- Reads list file: no header, format `<name><TAB><one_uncompressed_file>`.
- Do not enter R1 and R2 as two same-name individuals. Merge overlapping mates
  first and retain both reads of unmerged pairs as described above.

## Pipeline

### Optional: subsampling requires a separate justified plan

Do not downsample automatically. When a project has justified a target depth,
select a reproducible paired subset before preparation, using consistent mate
selection and recording the source and retained counts. Example only:

```bash
# Estimate coverage first (GenomeScope2 or read count ÷ genome size)
# Then subsample to target ~5×:
seqtk sample -s100 sample_R1.fq.gz 0.3 > sample_R1_5x.fq.gz
seqtk sample -s100 sample_R2.fq.gz 0.3 > sample_R2_5x.fq.gz
```

> This example is not a default of `prepare_reads.py`; neither a fixed 5× target
> nor a particular run time is guaranteed for arbitrary datasets.

### Run the reviewed WASTER workflow

```bash
python3 pipeline-templates/L1-01-waster/waster_pipeline.py run \
  --plan /work/run01/plan.json --output-dir /work/run01/inference \
  --scratch-root /local/JOB_ID --waster /path/to/waster \
  --bbmerge /path/to/bbmerge.sh --threads 16 \
  --branch-engine USER_SELECTED_ENGINE --branch-executable /absolute/selected/executable \
  --branch-version PINNED_VERSION --branch-model USER_CONFIRMED_MODEL \
  --branch-snp-treatment USER_CONFIRMED_TREATMENT --branch-seed CONFIRMED_SEED
```

Run within a SLURM allocation, after `qc` and `plan` as described in
`references/waster-workflow.md`. Outputs are `high_q/tree/high_q.nw`, separate
`queries/SAMPLE/query.snp.fa`, and one final `final/all.snp.fa` / `final/all.nw`
containing all high_q tips and all query samples. The final tree must preserve
the induced high_q backbone topology. With no query samples, final output reuses
the backbone without an extra mode-4 call.
Both cases then run fixed-topology ML and publish `branch_lengths/branch_lengths.nw`.

### Independent comparisons

A reviewed guide may enter [L3-01 WGA](pipeline-L3-01-alignment.md). Evaluate and
convert exported alignments before [site-based inference](pipeline-L4-02-site-based.md).
For eligible reads and a close reference use [L2-04](pipeline-L2-04-ref-mapping.md)
and [SNP routing](snp-routing.md). A raw VCF cannot substitute
for a reviewed alignment or a set of window trees.

## Scientific routing and validation boundary

The current selector uses approximately 1× coverage and crown age <100 Mya as
project routing gates. These are not command-line validity checks and do not
guarantee adequate signal for a given taxon. Assess data quality, marker sharing
and independent evidence separately. Preparing a valid ordinary FASTQ establishes
an input contract, not a successful or scientifically validated species tree.
