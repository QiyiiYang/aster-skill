# L2-04: Reference mapping → callable sequences → windows

Before a concrete analysis, follow the [Skill-wide user-confirmation rule](analysis-confirmation.md).
Confirm all task-required information/choices and the proposed parameter/resource
plan with the user first. Defaults, examples and discovered file values are not
confirmation. Reuse explicit confirmations that still apply; wait on unresolved
required items instead of deciding for the user.

Current module name: `L2-04-ref-mapping` (formerly `L2-04-snp-calling`). Use the
new directory for direct Python calls, template rendering and cluster task specs.
Rerender external jobs that contain the old path. Historical review packages,
logs and results retain their original names; no old-path alias is installed.
Because the module path participates in code provenance, use a new output when
migrating an existing run rather than treating old checkpoints as interchangeable.

Path [C] accepts completed L1-03 paired-read QC or supplied BAMs, together with
an explicitly specified close reference genome. Its main output is nucleotide
window alignments retaining callable invariant and variable sites, with physical
coordinates, masks and a pending L3-02 evaluation handoff. Genus/family membership alone does not
establish mapping suitability: inspect mapping, coverage, missingness and reference
bias; compare suitable explicitly chosen references where needed.

## Execution flow

1. Validate the full sample manifest, reference, explicit analysis regions, pinned
   tools and compute allocation. Each row is one unpooled diploid individual/tip;
   optional taxon labels preserve species identity. The initial implementation
   rejects other ploidies/pools. It does not phase or separate subgenomes, and must
   not be used to resolve dikaryotic mixtures.
2. FASTQ: BWA-MEM with individual read groups. BAM: check reference SHA256 declaration,
   dictionary order/lengths and all read-group SM labels. These checks cannot prove
   a supplied alignment's reference declaration; retain upstream provenance.
3. Explicit optional duplicate marking: name sort → fixmate → coordinate sort →
   markdup. Filter unmapped, secondary, supplementary, QC-failed and duplicate-flagged
   alignments plus MAPQ; optionally require proper pairs. `mark_duplicates=false`
   skips new marking but still excludes existing duplicate flags. Use CSI BAM indexes.
4. Require user-provided multi-copy exclusion or single-copy allowlist BED,
   provenance and exact reference SHA256. Mask listed multi-copy positions (or
   everything outside the allowlist) in all samples. MAPQ/depth do not establish
   copy number. Per-individual depth combines quality/depth limits, global/
   per-sample masks and analysis BED. Fail below the configured
   sample callable fraction; no automatic sample exclusion.
5. Recover only confident homozygous genotypes using all-site calls. Heterozygous
   GTs mask that sample/position only; other samples' homozygous bases remain.
   Export reference spans, callable BEDs and exact coordinate slices.
6. Export all reference-grid windows with all manifest individuals and all columns,
   including all-N or monomorphic windows. Record sample/site coverage and window
   statistics without suitability thresholds. Publish `evaluate_inputs.tsv` with
   `evaluation_state=pending`, pointing to L3-02-sequence-evaluate. No tree-ready
   `l3_inputs.tsv` is produced here.

## Fixed homozygous recovery

The confirmed route uses bcftools all-site GT/GQ/DP filtering; there is no mode
choice or random sampling. Callable invariant and three-/four-state between-sample
sites remain: AA / CC / GG across individuals is a valid three-state site, while
AC within one individual is masked for that individual. Phased heterozygotes and
alternate/alternate heterozygotes are masked too. Other samples are unaffected.

Each individual is called separately without SNP-only, MAF or two-allele
restrictions. Indel/complex records and configured flanks are masked. Missing
or low-confidence GT/depth, and absent VCF records, mean N, **not reference**.
Output alphabet is A/C/G/T/N; all physical columns remain. Raw calls and
`heterozygous.mask.bed` retain evidence. See [mapping intake](mapping-intake.md).

Native bcftools omits GQ for nonvariant REF calls. In the single-sample
ALT=`.` / GT=`0/0` (or `0|0`) / missing-GQ case only, use its REF-call QUAL
with the same confirmed `min_gq` threshold; count these as `reference_qual_accepted`.
Missing/low REF QUAL remains N. A present low GQ is never overridden, and
variant-site QUAL never substitutes for a genotype GQ. Queries preserve both.

The three former recovery modes, ANGSD execution and random seeds are removed.
Configs containing `representation` or `seeds` stop with a migration message.
Delete those fields and ANGSD tools, add copy evidence, and use a new output;
old packages/results are preserved without implicit conversion.

## Inputs and configuration

FASTQ TSV uses the L1-03 `cleaned_reads.tsv` contract: `sample,r1,r2,qc_report,qc_status`
(tab separated; `qc_status=complete`). Read counts must match the fastp report.
Optional columns: `taxon,data_type,ploidy,pooled,mask_bed`. Target-capture rows
require `analysis_bed`. `ploidy=2` and `pooled=no` are the supported/default contract;
establish biological eligibility rather than infer it from filenames.

Window coverage statistics and `expected_taxa` count manifest individuals/tips.
If several individuals share a species, the exported `sample_map.tsv` retains that
identity but does not collapse them or convert sample statistics into species
occupancy. Confirm the downstream individual-to-species mapping separately.

BAM TSV requires `sample,bam,reference_sha256` (the SHA256 of the exact supplied
uncompressed reference file). Same optional columns apply. Every BAM must have
read groups with only that row's SM. No mixed FASTQ/BAM cohort in this initial
entry. Paths resolve relative to their own manifest/config source files.

Example JSON (replace paths/versions with inspected local inputs):

```json
{
  "input_kind": "fastq",
  "reference": "/data/references/chosen.fa",
  "include_contigs": ["chr1", "chr2"],
  "mask_bed": "/data/references/exclude.bed",
  "copy_evidence": {
    "kind": "exclude_bed",
    "bed": "/data/references/confirmed_multicopy.bed",
    "reference_sha256": "replace_with_exact_64_character_reference_sha256",
    "description": "User-supplied evidence source, method/version and scope"
  },
  "mark_duplicates": true,
  "threads": 8,
  "sort_memory_mb": 512,
  "min_mapq": 30,
  "min_baseq": 20,
  "min_depth": 3,
  "max_depth": 0,
  "depth_max_quantile": 0.99,
  "pileup_max_depth": 10000,
  "min_gq": 20,
  "indel_padding": 5,
  "min_sample_callable_fraction": 0.1,
  "window_sizes": [10000, 20000],
  "window_step": 100000,
  "tools": {
    "bwa": {"command": "/tools/bwa", "version": "0.7.17"},
    "samtools": {"command": "/tools/samtools", "version": "1.22"},
    "bcftools": {"command": "/tools/bcftools", "version": "1.22"}
  }
}
```

Required keys: `reference,input_kind,mark_duplicates,window_sizes,window_step,
tools,copy_evidence`, plus at least `include_contigs` or `analysis_bed`. No automatic
reference/autosome/sex/organelle selection. BED is zero based, half open.
BED + contig selections intersect. Fixed windows use the reference grid and explicit
step; out-of-analysis bases remain N and are included in the exported window span. For sparse target regions,
choose suitable window scales or the locus route. `only_proper_pairs=false` defaults
to allowing single mapped mates after filtering.

`max_depth=0` estimates the nonzero-depth quantile inside each sample's allowed
analysis regions; inspect `coverage.json`. A fixed maximum must be below the pileup
cap. Depth masks do not establish orthology. samtools depth and bcftools DP differ
in overlap/quality treatment; both must pass genotype recovery. BAQ is explicitly
disabled in this calling branch (`-B`). These configurable thresholds are proposals,
not universal recommendations.

## Copy evidence and migration

`copy_evidence` requires exactly `kind,bed,reference_sha256,description`.
`exclude_bed` masks every supplied multi-copy region; `single_copy_bed` masks
everything outside the supplied single-copy regions within analysis spans.
BED is reference-bound, zero-based/half-open and separately SHA-recorded. Include
provenance and scope; an empty single-copy allowlist is rejected. To declare no
known excluded intervals explicitly, an exclusion BED may contain a descriptive
comment only. Evidence correctness/completeness remains the provider's scientific
responsibility; MAPQ, depth or heterozygosity alone never proves copy number.

`prepared/copy.evidence.bed`, `copy.exclude.bed` and `copy.evidence.json` retain
the source and applied exclusion. Combined masks never shorten the reference
grid: excluded coordinates become N across samples. This is distinct from
sample-specific heterozygote masks. Stage the evidence BED as a declared input,
including its nested JSON path in configuration relocation.

ANGSD recovery, likelihood exports and distance-tree branches are removed.

Remove obsolete config keys `gl_enabled`, `gl_model`, `gl_site_occupancy_pct`,
`min_gl_sites`, `distance_enabled`, `distance_site_occupancy_pct`,
`distance_block_bp`, `distance_bootstraps` and the ngsdist tool specification.
Even obsolete keys set to false stop with a migration message. Use a new output
for changed code/configuration; earlier results and review packages are historical.

## Running, resources and handoff

Python 3.10+, BioPython, Linux/WSL and gzip are required. Tool keys exactly match
the branch: samtools and bcftools always, plus bwa for FASTQ. Commands may be argv prefixes for controlled
wrappers, never shell fragments. Executable/script hashes and version probes are
recorded. Per-command timeout defaults to 86400 seconds.

```bash
python "$ASTER_SKILL_ROOT/pipeline-templates/L2-04-ref-mapping/mapping_pipeline.py" \
  --samples samples.tsv --config mapping.json --output-dir results
# Add --resume for unchanged inputs/configuration and the same workspace.
```

Use an allocated compute job. `--allow-local` is for small tests. `mapping.sh` and
`mapping_slurm.sh` accept `PYTHON_BIN,SAMPLE_LIST_FILE,CONFIG_FILE,OUTPUT_DIR,
CONDA_ENV,RESUME`; Slurm adds partition/resources/time/log directory. JSON threads
must fit the allocation. Samples run serially within one node. Sort memory is per
thread; reserve extra reference/sequence/tool memory. Recovery holds one chromosome
at a time; many windows can still need large memory/disk. All-site
depth/BCF, intermediate BAMs and logs are retained.

For storage/compute split sites, use [node-local jobs](node-local-jobs.md).
Declare reads/BAM, reference, masks and wrappers as inputs; JSON + sample TSV as
configs. Explicit shared tool/environment paths are allowed only when supported by
the site. Export `evaluate_inputs.tsv`, `dataset/window_manifest.tsv`,
`dataset/sequence_map.tsv`, `dataset/sample_map.tsv` and `dataset/window_stats.tsv`
as TSV handoffs. Site-level counts remain
in `dataset/window_sites.tsv.gz` and per-sample statistics in `window_samples.tsv`.
All referenced alignment/column-map paths must resolve to persistent copyback files.
No fixed hostname or scratch path.

The handoff marks `SEQUENCE_TYPE=nt`, `alignment_state=reference_coordinate_unfiltered`,
`requires_mafft=0`, `evaluation_state=pending` and
`gene_tree_entry=blocked_pending_L3-02-sequence-evaluate`. `complete.json` means
L2-04 preparation succeeded, not that windows passed tree-suitability evaluation.
L3-02 owns window/sample/column suitability and filtering. It must preserve identities and update physical
column maps for any removed columns before publishing its eventual L3 handoff.
See [L3-02 contract](pipeline-L3-02-sequence-evaluate.md).

L2-04 retains base-level evidence filtering and N masks, including depth/GQ and
indel padding. Its sample-level minimum callable-coverage guard is an upstream
recovery check, not a window tree-suitability rule.

Removed L2-04 keys: `window_sample_callable_fraction`, `site_occupancy_pct`,
`window_taxon_occupancy_pct`, `min_window_taxa`, `min_alignment_length`,
`min_informative_sites`. Legacy configs containing them stop with a migration
message rather than silently accepting ignored thresholds. Use a new output for
this changed interface; prior filtered results/checkpoints remain historical.

Coordinate windows skip MAFFT. After L3-02 review follow [SNP routing](snp-routing.md).
Use L3-03 for concatenation or matrix preparation for L4-02 (CASTER or SVDquartets).
For two-step inference use L3-04 window trees → L3-05 → L4-01. Preserve invariant
and multiallelic sites. Review ascertainment and linkage separately.

SHA-checked stages resume only with unchanged inputs/config/code/versions and
intact completed files. Failure/timeout/cancellation/changed sources prevents
complete publication; history and failed partial stages are preserved. Synthetic
and tiny native-interface checks do not replace native full-chain or real-data acceptance.
