# L1-02: RNA-seq Quality Control

Before a concrete analysis, follow the [Skill-wide user-confirmation rule](analysis-confirmation.md).
Confirm all task-required information/choices and the proposed parameter/resource
plan with the user first. Defaults, examples and discovered file values are not
confirmation. Reuse explicit confirmations that still apply; wait on unresolved
required items instead of deciding for the user.

Performs RNA-seq read QC and BBDuk cleaning, producing FASTQ, before/after statistics and
`cleaned_reads.tsv`. Cleaned reads can enter WASTER or
[L2-01-assembly](pipeline-L2-01-assembly.md) for RNA assembly, coding-sequence prediction,
deduplication, protein preparation and contamination-source screening. BUSCO belongs to [L2-03-busco](pipeline-L2-03-busco.md).

```text
RNA FASTQ → pairing/integrity checks → BBDuk → cleaned FASTQ/quality statistics
                                           → cleaned_reads.tsv
```

## Inputs and configuration

Requires Python 3.10+, Biopython and working BBDuk/Java. QC does not require
Trinity, TransDecoder, CD-HIT, BLAST or BUSCO.

The headered TSV requires `sample,data_type,layout,r1,r2`, with optional `strandedness`.
In the example, `\t` denotes a tab character.

```text
sample\tdata_type\tlayout\tr1\tr2\tstrandedness
sample_A\trna-seq\tpaired\t/path/A_R1.fq.gz\t/path/A_R2.fq.gz\tRF
sample_B\trna-seq\tsingle\t/path/B.fq.gz\t\tF
```

Confirm RNA-seq input. WGS is rejected. Sample IDs must be unique ASCII labels starting with a letter or digit,
with dots, underscores and hyphens allowed. Leave r2 empty for single-end data. Use RF/FR for paired-end strandedness and F/R for single-end,
or leave unknown strandedness empty. Do not infer it. Plain/gzip FASTQ is supported. Relative paths resolve against the manifest directory.

QC uses a separate JSON configuration.

```json
{
  "bbduk": "/path/env/bin/bbduk.sh",
  "adapters": "/path/references/adapters.fa",
  "threads": 16,
  "bbduk_heap_gb": 4,
  "trimq": 10,
  "min_read_length": 36,
  "timeout_seconds": 172800
}
```

`bbduk` may be an argv-array prefix. Direct Java invocation uses the installed main class, classpath
and JVM arguments, omitting `-Xmx`, which is supplied through bbduk_heap_gb. `resource_files` can record
SHA-256 values for JARs and other dependencies. Adapter paths resolve against the configuration. Other file arguments in arrays must be absolute.
Defaults are ktrim=r, k=23, mink=11, hdist=1 and qtrim=rl, with tpe=t and tbo=t for paired-end reads.
Quality thresholds are configurable development starting points, with suitability to be assessed for the dataset.

## Execution and handoff

Within a SLURM allocation, activate the appropriate environment or set the dependency PATH.

```bash
/path/env/bin/python pipeline-templates/L1-02-rna-seq-qc/rna_qc.py \
  --samples /work/samples.tsv --config /work/qc.json \
  --output-dir /work/run01/rna_qc
```

Render `rna_qc.sh` / `rna_qc_slurm.sh`, audit and submit. Before submission,
create LOG_DIR outside the output directory. Threads and heap must fit the allocation, with memory reserved for JVM/system overhead.
`--allow-local` is for explicitly scoped small tests. Cluster login nodes must remain free of computational workloads.

Each sample produces `samples/SAMPLE/01_qc/clean_R1.fq.gz`, with R2 for paired-end data.
Retain qc.json, native commands and logs. Root summary.tsv reports before/after counts and Q20/Q30.
cleaned_reads.tsv preserves the RNA manifest fields and adds QC report paths for direct consumption by L2-01
through `--samples`. Convert to the WASTER manifest contract when needed, preserving sample identity.
complete.json is published only after every sample succeeds.

Streaming checks reach EOF and validate gzip CRC, records, pair counts/names/orientation and quality characters. Repeat
these checks after cleaning and verify that read/base counts do not increase. QC metrics do not establish species contamination or assembly quality.
Original data remain unchanged. Failed stages retain `.partial-*` and do not publish incomplete handoff manifests.

Add `--resume` to the same command. Before reuse, verify inputs, configuration, tools/references, code and product
SHA-256 values. Resume archives prior manifests/completion markers in history, publishing again only after all checks pass.
Use a new output directory after changing inputs/configuration/code. Inspect process ownership before manually handling a lock.
Method sources are listed in root `references/citations.md`.
