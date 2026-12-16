# L2-02: Target Capture Assembly

Before a concrete analysis, follow the [Skill-wide user-confirmation rule](analysis-confirmation.md).
Confirm all task-required information/choices and the proposed parameter/resource
plan with the user first. Defaults, examples and discovered file values are not
confirmation. Reuse explicit confirmations that still apply; wait on unresolved
required items instead of deciding for the user.

**Inputs** include paired-end WGS/target-capture FASTQ with completed L1-03 QC, fastp JSON and an explicitly selected reference FASTA.
**Outputs** include unaligned per-locus FASTA, sample/copy maps, missingness records and `l3_inputs.tsv` for [L3-01-alignment](pipeline-L3-01-alignment.md). This module ends before alignment.

## Execution order

1. [L1-03-wgs-target-capture-qc](pipeline-L1-03-wgs-target-capture-qc.md) completes QC and publishes `cleaned_reads.tsv`.
2. After the user specifies target references, configure reference type, tool version and sequence scope. `prepare_inputs.sh` can inspect/prepare input separately. The main workflow performs the same preparation.
3. Choose `captus.sh`, `hybpiper.sh` or `geneminer2.sh` and run within an allocated compute job.
4. After all samples/requested modes validate, follow `l3_inputs.tsv` into L3 separately per mode. Do not mix modes in an alignment.

L2 excludes fastp, FastQC/Falco, MultiQC and `captus clean`. QC completion establishes file/count consistency. Assess existing contamination evidence separately.

## Input contract

**The user must explicitly specify the reference set.** The assistant may describe candidates and suitability. Automatic selection, replacement, expansion or merging is prohibited. Reuse applicable selections. Ask only when files, versions or locus maps remain unresolved. Reference directories and knowledge bases list candidates. Automatic reference selection is neither implemented nor planned.

Route by target type. **Noncoding UCE → GeneMiner2 with assembly_mode=uce, DNA reference and contig/contig_family output**. Nuclear coding targets support the current CAPTUS -n entry with CDS/protein references and other compatible routes. Plant/animal identity alone does not select a tool. The current CAPTUS wrapper exposes no separate noncoding-DNA entry.

The headered `cleaned_reads.tsv` requires at least the following fields.

```tsv
sample	r1	r2	qc_report	qc_status
S1	/data/qc/S1_R1.trimmed.fastq.gz	/data/qc/S1_R2.trimmed.fastq.gz	/data/qc/S1_fastp.json	complete
```

Optional columns are `taxon` (default sample), `layout` (paired only) and `data_type` (wgs / target-capture / unspecified). Relative paths resolve against the TSV. Samples must be unique. A reads file cannot represent multiple samples. RNA reads use the separate RNA route.

Checks cover pair names/orientation, sequence/quality lengths and gzip integrity. Actual paired-end read totals must equal fastp `summary.after_filtering.total_reads` and not exceed pre-filter counts. Full scans compute input fingerprints, requiring I/O time for large files. Reports from other QC tools must be converted to verified compatible counts. A complete label cannot bypass checks.

References must be readable DNA/protein FASTA. Export built-in probe sets as explicit files for fingerprinting. `locus_rule=id` treats every ID as a locus. `last-hyphen` groups by the final suffix, such as refA-gene1/refB-gene1. Alternatively supply a `probe_map` TSV with `reference_id` and `locus`, covering every reference ID exactly once.

Sample names allow letters, digits, dots, underscores and hyphens. Locus names allow letters, digits, dots and underscores, excluding hyphens. Double underscores are prohibited in both to avoid tool-delimiter conflicts. Explicit maps can normalize complex original IDs. Original-ID mappings are retained with standardized references.

## Tools and modes

| Mode | CAPTUS | HybPiper | GeneMiner2 | Meaning |
|---|---|---|---|---|
| `cds` | Supported | Supported | — | Tool-selected primary CDS, at most one per sample/locus |
| `supercontig` | Supported | Supported | — | Exon/intron extent of the primary sequence |
| `cds_family` | Supported | Supported | — | Retain exported candidate CDS copies |
| `supercontig_family` | Supported | Unsupported | — | Retain candidate copies including introns |
| `contig` | — | — | Supported | Native recovered contig, requiring a decision if multiple records occur |
| `contig_family` | — | — | Supported | Retain all native candidate contigs |

`one_per_sample` constrains export counts without proving biological single-copy orthology. `multiple_candidates` does not establish genuine paralogy. Downstream alignment, gene trees and orthology assessment remain necessary.

- CAPTUS runs assemble → extract, excluding align. CDS comes from `NUC_coding_NT.fna`, supercontig from `NUC_genes.fna`, without selecting additional flanked files. `--disable_stitching` does not select supercontig mode. Primary modes select native rank 00. Family modes retain candidates within scope. Default `max_paralogs=-1` avoids an artificial five-copy cap.
- HybPiper runs assemble → retrieve_sequences. cds_family uses paralog_retriever all output and retains native no-chimeras products. Supercontig-family configuration is rejected before execution. Keep output parent and sample prefix separate to avoid nested duplicate sample paths.
- GeneMiner2 uses the adapter's legacy `-f/-r/-o/-p/--assembly-mode` interface, with separate original/uce configuration. Enable UCE rescue only in uce mode when supported by the installed version. Contigs are not implicitly CDS. TipSeek detection or incompatible version/help options stops execution without substituting tools.

These statements describe source/official-interface checks and synthetic tests. Historical production results do not validate the refactored entry on real data. That validation remains pending.

## Configuration and execution

Main workflow JSON example follows. Example versions must match the verified installation.

```json
{
  "engine": "captus",
  "tool": "captus",
  "expected_version": "1.6.6",
  "reference": "/data/references/targets.fa",
  "reference_kind": "dna",
  "locus_rule": "last-hyphen",
  "modes": ["cds", "supercontig", "cds_family"],
  "threads": 16,
  "max_concurrent": 2,
  "memory_mb": 32768,
  "timeout_seconds": 172800,
  "captus_preset": "CAPSKIM",
  "max_paralogs": -1,
  "subsample_pairs": 0
}
```

For HybPiper change engine/tool/expected_version and set `hybpiper_mapper=bwa|diamond|blastx`. BWA requires DNA references. For GeneMiner2 set `modes=["contig_family"]`, `assembly_mode=original|uce` and `uce_rescue=false|true`, with DNA references. Default `genetic_code=1` is used for CAPTUS extraction. `resource_files` lists additional fingerprinted resources. Unknown configuration fields fail.

threads and memory_mb are whole-job budgets divided among concurrent samples and constrained by the allocation. Reserve at least 1024 MB per concurrent sample. CAPTUS receives per-sample RAM. External job resources bound HybPiper/GeneMiner2 memory. tool accepts an argv-prefix array. Pin expected_version explicitly. Version/help checks are recorded in versions.json.

Invoke directly within a compute job after preparing Python, Biopython and the selected tool's dependencies.

```bash
python "$ASTER_SKILL_ROOT/pipeline-templates/L2-02-target-capture-assembly/target_pipeline.py" \
  --samples /data/qc/cleaned_reads.tsv --config /data/jobs/target.json \
  --output-dir /work/run/outputs --scratch-root /work/run/tmp
```

The three shell entries share `PYTHON_BIN`, `SAMPLE_LIST_FILE`, `CONFIG_FILE`, `OUTPUT_DIR`, `SCRATCH_ROOT`, `CONDA_ENV` and `RESUME` (yes/no). Render with packaged scripts/render_template.py. Use --skill-root across hosts or ASTER_SKILL_ROOT after relocation. Keep output and scratch separate and whitespace-free. Inputs cannot reside inside output. Scratch must already exist. A scheduler allocation is required by default. --allow-local is limited to explicit small tests.

`prepare_inputs.sh` fields are PYTHON_BIN, SAMPLE_LIST_FILE, PROBE_FILE, PROBE_MAP (optional), REFERENCE_KIND, LOCUS_RULE, OUTPUT_DIR, CONDA_ENV and RESUME. It produces normalized references, per-locus references and a standard manifest, without QC or assembly.

`merge_gm2.sh` independently collects existing native results. The main workflow collects automatically. Fields are PYTHON_BIN, SAMPLE_LIST_FILE (headered sample,contigs_dir and optional taxon), PROBE_MAP (prepared/probe_map.tsv), MODE (contig/contig_family), OUTPUT_DIR, CONDA_ENV and RESUME. Each sample needs exactly one contigs_all. Every FASTA record is parsed, retaining copies.

Legacy QUALITY_DONE, QUALITY_DIR, READS_DIR, EXTRACT_MODES, MOVED_ASSEMBLY, COVERAGE and organelle-extraction switches are absent from these entries. Regenerate configuration. This entry recovers nuclear targets from explicit references. Existing native products remain in place and require verification before checkpoint use. Create a new output directory.

## Products and L3 handoff

```text
run/
  run.json, versions.json
  prepared/                 Standard reads manifest, reference.fa, probes_split and probe_map
  samples/<sample>/         Native products, tool logs, normalized sequences, sequence_map and fingerprints
  dataset/
    per_locus/<mode>/<locus>.fasta
    sequence_map.tsv        mode/locus/record_id/sample/taxon/copy/original_id/native_file
    gene_to_sample.tsv      gene → sample、taxon
    sample_map.tsv          Analysis sample and taxon annotations
    occupancy.tsv           All expected sample×mode×locus combinations, including missing products
    loci.tsv                Sample/copy counts, expected cohort size and sequence type
  l3_inputs.tsv             L3 entry published after complete success
  complete.json             Complete-success receipt
```

Primary-mode record IDs are sample names. Family-mode IDs are `sample|locus|copyNNN`. Preserve sources and copies. taxon is annotation. Occupancy uses analysis samples and does not merge conspecific individuals. Partial locus recovery is allowed. A sample missing all products in a requested mode causes failure and cannot silently disappear from the cohort.

L3 consumes the mode-specific fasta_dir, preserving IDs. Family modes must pass `SEQUENCE_MAP=/persistent/path/dataset/sequence_map.tsv` to align_filter.sh or align.sh. Filters count distinct samples through the map. Copies cannot inflate sample occupancy. TOTAL_TAXA uses expected_taxa. Retain maps through multicopy gene trees and select an eligible multicopy species-tree route. L2 performs no tree inference.

## Failure, resume and cluster staging

Nonzero exit, timeout, signal interruption, incorrect sample/locus IDs, duplicate IDs, empty/invalid FASTA or count discrepancies block cohort publication. Sample failure cancels pending tasks and terminates active tool process groups. Retain logs, failed directories and intermediates. Scratch is not automatically deleted. Archive public receipts in history before revalidation so damaged products cannot retain success markers.

--resume (shell RESUME=yes) requires identical inputs, parameters, versions and code. Fingerprint tools/resources, reads, QC reports, references and manifests. Reuse only stages with consistent completion records and product SHA values. Preserve partial failures and retry in new partial directories. Completed but damaged stages stop without automatic overwrite. Changed inputs/configuration or damaged products require review and new output. Concurrent runs cannot share output. Inspect process ownership before handling stale locks.

When shared storage and compute work disks differ, use cluster/stage_run.py from [generic staging](node-local-jobs.md). Declare reads, references and configuration dependencies, relocate manifests/JSON, render in the compute workspace and verify return transfer. Declare l3_inputs.tsv and other path-bearing manifests as TSV exports. Downstream uses persistent returned paths. Native checkpoints retain original workspace paths for provenance. Cross-workspace reruns require a new attempt.
