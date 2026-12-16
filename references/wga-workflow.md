# Whole-genome alignment: independent stages

For matching input stages and unanswered questions use [WGA intake](../tool-selector/references/data-routes.md#wga-intake).
For explanations use the [FAQ](../tool-selector/references/comparison-guide.md#wga-faq).
For thresholds and pilot comparisons use the [parameter advisor](../parameter-advisor/wga.md).

For unaligned assemblies start at the [four genome FASTA routes](../tool-selector/references/data-routes.md#genome-fasta). Cactus and MULTIZ/ROAST belong to the same coordinate alignment route. ROADIES is an independent sampled species-tree workflow and skips the guide, HAL and MAF contracts below.

Use this contract for supplied genome FASTA → soft masking → Progressive Cactus
→ HAL/single MAF → coordinate audit and confirmed native MafFilter AlnFilter2
→ FASTA and original-genome maps. No wLCS or custom Python filter.
New stages share only maintained Skill utilities and the selected installed tools.
They are independent Snakemake-compatible entries, not a new orchestrator.

Follow [analysis confirmation](analysis-confirmation.md) before a real run.
Require the user's genomes/representation, sample cohort, repeat library choices,
existing mask state, rooted guide and length scale, reference/sequence selection,
export, audit-only or MafFilter settings, tools/versions, resources and output locations.
Examples and software defaults do not confirm these choices. Repeat-library
preparation here supports WGA masking; genome assembly and gene annotation
remain external work.

## Entries and order

| Stage | Entry | Output / contract |
|---|---|---|
| [ROADIES](roadies.md) | `L3-01-alignment/wga_pipeline.py --step roadies` | Separate preview and approved native run. Unrooted species tree, native evidence and available current-round alignment inventory |
| User-selected de novo repeat library, if needed | `L3-01-alignment/wga_pipeline.py --step repeat-library` | `repeat_library.tsv`, consensus FASTA and native database/logs; no automatic library sharing |
| Soft masking | Same entry, `--step softmask` | `genomes.tsv`, native RepeatMasker products, per-sample DNA/case verification |
| [Guide preparation](wga-guide-tree.md) | Same entry, `--step guide-tree` | Preview, then approved Cactus tree and/or binary MULTIZ/ROAST guide. No pairwise alignment or ROAST execution |
| Progressive Cactus | Same entry, `--step align` | `alignment.hal`, `hal_inputs.tsv`, guide/seqfile/logs, halValidate and HAL-tip verification |
| HAL export | Same entry, `--step export` | norm/single MAF, `export_inputs.tsv`, export coordinate statistics; L3-02 still pending |
| Coordinate QC | Same runner, `--step audit` | Read-only reports and coordinate-unique pending handoff |
| Native WGA filtering | Same runner, `--step maffilter` invokes L3-02 `wga_maffilter.sh` | Includes input audit, retained/discarded MAFs, decisions, post-audit and `wga_inputs.tsv` |
| Lossless conversion | `L3-01-alignment/wga_pipeline.py --step convert` | selected-reference FASTAs, maps, `alignment_inputs.tsv` and `statistics_inputs.tsv` |
| [Physical windows](wga-windows.md) | Separate `wga_windows.sh` entry, one of extract, compare or select | Window maps, profiles, pre/post reports, one confirmed FASTA set |
| Sequence statistics | Existing `L3-02-sequence-evaluate/sequence_metrics.py` direct-manifest entry | report-only statistics; no automatic filtering or tree-readiness |

The nine runner steps take `--config` and `--output-dir`. The separate metrics
command takes manifests, as shown below. Runner `--resume` accepts only an
identical completed stage with intact hashes. Failed `.partial-*` attempts and
logs remain for inspection; partial Toil jobstores are not automatically restarted.
`wga_stage.sh` optionally renders one L3-01 stage. Production requires a single-node
allocation; `--allow-local` is reserved for explicit small tests.

## Data manifests

Sample labels must match `[A-Za-z][A-Za-z0-9_-]*`, without dots: MAF names use
`sample.contig`, split at the first dot. Use an explicitly reviewed alias mapping
when original labels need conversion; do not infer identities. Contig IDs are
preserved, including dots. FASTA records need unique IDs and ungapped IUPAC DNA.

- Genome TSV: `sample,genome_fasta` (tab separated). Paths resolve relative to
  the TSV. Softmask additionally requires each row's explicit `library` FASTA;
  the same library may be deliberately assigned to several rows.
- Cohort TSV: unique `sample` rows, including samples absent from some blocks.
- `reference_sequences`: explicit nonempty unique contig/scaffold list in JSON.
  The converter reports unselected scaffolds and rejects selected-but-absent ones.
  It never selects the first 31 sequences or guesses chromosome identities.
- Coordinate-QC handoff: `dataset_id,maf,maf_sha256,reference,samples,samples_sha256,
  coordinate_state,evaluation_state`. Conversion verifies hashes and independently
  rechecks the entire MAF. A handoff declaration cannot bypass this check.

## Configuration

Each JSON object has `schema_version: 1`, an explicit safe `dataset_id`, and
`resources` with positive integer `cpus,memory_mb,disk_mb,timeout_seconds`.
CPU/memory are checked against allocation limits when available; declared disk
space is checked before starting. Resource values describe one stage and are
not copied from the historical example. Unknown configuration keys are rejected.

External-tool stages also require:

- `runtime_file`: an existing [generic runtime](runtime-paths.md), with absolute
  tool paths, explicit manager/direct runner, environment and PATH entries.
- `tool_versions`: tool-name → exact version string.
- `version_probes`: same keys → `{"args": [...], "exit_codes": [...]}`, with an
  optional `tool` naming another bound runtime alias such as `python`. Each
  probe must print the pinned version; choose probes for the actual installation.
  Actual executable hashes and the runtime file are recorded too.

Cactus's `--version` can report Toil's version. For Cactus use a bound Cactus-env
Python probe such as `{"tool":"python","args":["-c","import importlib.metadata as m; print(m.version('cactus'))"],"exit_codes":[0]}`.
HAL v2.2 exposes its version in `--help` (commonly exit 1), not `--version`.
Do not label the Toil value as a Cactus version or ignore a mismatching probe.

All tool commands run through the existing runtime binder. A direct installation
does not need Conda/Micromamba activation; managed runners use the selected
manager's absolute executable. Tools and Cactus child programs must be reachable
from the explicit runtime PATH. Separate annotation/Cactus environments are
supported; no new environment is installed by these scripts.

Additional required configuration fields:

| Stage | Fields |
|---|---|
| `roadies` | Use the [ROADIES configuration](roadies.md) including approved input assemblies, mode, sampling and runtime |
| `repeat-library` | `genome_fasta`, `library_name`, `repeatmodeler_options` (explicit argument list, e.g. a selected `-LTRStruct`) |
| `softmask` | `genomes`, `engine`, `parallel_searches`, `threads_per_search`, `low_complexity` boolean, `repeatmasker_options` list |
| `guide-tree` | See [guide template](wga-guide-tree.md) for source, sample mapping, required clades, rooting, length basis, targets and approval |
| `align` | `genomes`, `mask_status="provided_softmasked"`, `guide_tree` (approved guide_inputs.json or reviewed external Newick), `guide_rooted=true`, `branch_length_units="substitutions_per_site"`, positive `branch_scale`, `cactus_config` (explicit null selects installed defaults; otherwise XML path) |
| `export` | `hal`, `reference`, `samples`, `reference_sequences`, booleans `no_dupes,only_orthologs,no_ancestors,index,coverage`, positive `chunk_size,parallel_hal2maf,parallel_taf`, `interface`, `hal2maf_source`, `hal2maf_source_sha256` |
| `audit` | `maf`, `samples`, `reference`. No external runtime required |
| `maffilter` | Same three inputs plus external runtime fields and explicit `aln_filter2` object below |
| `convert` | `wga_inputs`, `reference_sequences`; no external runtime required |

Required runtime tools: repeat library needs `BuildDatabase,RepeatModeler`;
masking needs `RepeatMasker`; align needs `cactus,halValidate,halStats`; export
needs `cactus-hal2maf,hal2maf,halValidate,halStats`, plus the Cactus environment's
`python` for an isolated source adapter. Filtering needs `maffilter`. Bind Python
in each runtime. Provide each stage's required tool probes. For the exporter's
child commands check that the bound PATH resolves the intended hal2maf, taffy,
mafDuplicateFilter and other utilities required by the actual Cactus build.

## Mask, guide and export semantics

Repeat-library/RepeatMasker entries currently require uncompressed FASTA.
Existing libraries and previously softmasked assemblies may enter their later
stage directly. RepeatMasker uses `-xsmall -gff` and the selected library/engine;
`low_complexity=false` explicitly adds `-nolow`. Its process count multiplied by
the confirmed engine threads per process must fit the CPU allocation. The
scripts do not assume a universal four-thread RMBlast configuration. Extra
options cannot override managed inputs, outputs or resource fields.

Softmask validation requires identical record order/IDs/uppercased DNA and
preservation of existing lowercase masks. Original/final/new lowercase counts
are recorded. Align accepts gzipped supplied genome FASTA too. Its declared mask
state and observed lowercase counts are recorded; lowercase alone does not prove
the repeat library was suitable.

The guide must contain exactly the genome cohort, unique node labels and
explicit finite nonnegative edge lengths; no implicit length=1. Rooting and
substitutions/site are explicit task declarations, not inferred from a Newick
parser. For a WASTER guide follow the confirmed
[fixed-topology ML length contract](waster-branch-lengths.md), including the
chosen panel's length interpretation. Cactus uses its selected default or XML
configuration, with explicit branch scaling, single-machine Toil inside the
allocation and local binaries.

Export fixes `--outType norm single`, the cohort, reference and selected reference
sequences. The current downstream adapter requires `no_ancestors=true`.
`no_dupes` and `only_orthologs` are separate explicit choices. No option alone is
treated as proof of global coordinate uniqueness or biological single copy.
Record HAL provenance, guide, reference, selected sequences and cohort before
export. With supplied HAL verify expected tips explicitly with halStats and check
the requested sequences against that reference. The export step runs halValidate
but only the align step automatically compares HAL tree tips to the input tree.
Use the single output named in `export_inputs.tsv`, never guess from a wildcard.
Audit and maffilter each take `maf`, `reference` and `samples` from the reviewed
export or equivalent supplied data. They do not take `export_inputs.tsv` as a
config key. A pending export alone cannot enter convert.

- `interface="native"`: source fields must be null; check actual native CLI
  support for `--noDupes` when requested. Unsupported capability stops the stage.
- `interface="isolated_no_dupes"`: require `no_dupes=true`, the actual installed
  `cactus_hal2maf.py` file and its explicit SHA256. A narrow AST-checked adapter
  adds CLI declaration and per-chunk forwarding to a new task-local module.
  Unsupported source structure or changed hash stops; shared installation stays
  untouched. The original example's modified wrapper is not imported.

Upstream references: [Progressive Cactus interface](https://github.com/ComparativeGenomicsToolkit/cactus/blob/v4.0.0/doc/progressive.md),
[Cactus export implementation](https://github.com/ComparativeGenomicsToolkit/cactus/blob/v4.0.0/src/cactus/maf/cactus_hal2maf.py),
[HAL export flags](https://github.com/ComparativeGenomicsToolkit/hal/blob/master/maf/impl/hal2maf.cpp).
Verify the actual installed source/API; these links do not pin a future installation.

## MAF gate and filtering

Require a nonempty MAF version 1 with s rows only, equal nonzero row widths,
valid IUPAC DNA, matching ungapped size, consistent source lengths and valid
positive/negative coordinates. Every block starts with the forward reference;
each sample occurs at most once per block, even on different query contigs.
Ancillary i/e/q records require a separate adapter and are rejected here.

The disk-backed audit checks the entire MAF across blocks. Negative rows are
converted to original forward intervals; N and ambiguity occupy coordinates,
gap does not. The duplicate catalogue counts the union of positions covered
at least twice, including overlaps between opposite strands. Reference reuse
blocks the downstream handoff and needs upstream review.

Either reference or query reuse stops the stage before a handoff. Review the
export or provide a verified coordinate-unique alignment. No Python column
removal or automatic selection of a preferred copy. Migrate old audit configs
by dropping `policy` and selecting `--step audit`. The retired removal policy
has no direct MafFilter equivalent. Block-local cleanup cannot ensure global
uniqueness. An audit-only handoff permits conversion for inspection.

For filtering, use `wga_pipeline.py --step maffilter --config ... --output-dir ...`.
Confirm all fields first. This trial configuration illustrates the accepted
shape. Values are examples, never inferred from the cohort.

```json
{
  "schema_version": 1,
  "dataset_id": "Example",
  "maf": "alignment.single.maf.gz",
  "samples": "samples.tsv",
  "reference": "Ref",
  "resources": {"cpus": 1, "memory_mb": 4096, "disk_mb": 2048, "timeout_seconds": 600},
  "runtime_file": "runtime.json",
  "tool_versions": {"maffilter": "1.3.1"},
  "version_probes": {"maffilter": {"args": [], "exit_codes": [0]}},
  "aln_filter2": {"window_size": 10, "window_step": 1, "max_gap": 1,
                  "max_pos": 1, "missing_as_gap": false}
}
```

The adapter targets Bio++ MafFilter 1.3.1. It checks the reported effective
`window.size`, `window.step`, `max.gap`, `max.pos` and missing-sequence mode.
Use positive integers, step and event limit at most the window width. Absolute
gap counts and `missing_as_gap=false` are the supported settings. MafFilter
tests local indel patterns in alignment columns within each block and removes
whole intervals across rows. It does not mask individual outliers. No entropy,
repeat, identity, block occupancy or minimum length filter is added.
Bio++ counts gap and unknown (N) states in present rows. Both comparisons use
strict greater-than. A change in the affected row set can start another event.
In Bio++ 2.4.1 the native loop may leave the terminal possible window untested.
For example, with width 10 and step 1 on 11 columns, only the first ten are
scored. Preserve native behavior and report this limitation for short blocks.

Bio++ requires all listed rows for absolute thresholds. The adapter groups
blocks by present row count and uses temporary positional names. A gapless
coordinate row excluded from the species list identifies native keep/drop
intervals even within reference gaps. Restore original labels, case, IUPAC,
attributes and strand-aware starts from these intervals. Input order and full
partition are required. Blocks shorter than one window pass unchanged and are
reported as untested. No tested blocks or no retained columns stops the stage.
Reserve local disk for uncompressed temporary MAFs, native outputs, sort and
SQLite. Runtime requires Bash, awk, gzip, sort and coreutils.

Inspect `before.json`, `after.json`, `report.json`, `decisions.tsv` and
`fragments.tsv.gz` (input block, zero-based half-open column range, keep/drop/
short, output block ordinal), `retained.maf.gz`, `discarded.maf.gz` and per-row-count
BppO files and logs. Only the retained MAF enters the hash-bound conversion.
The 1.3.1 trash file can omit whole rejected blocks. The adapter checks each
native log verdict against the shard order and dimensions (including the
coordinate row). Only explicit whole-block rejections are recovered from
the log. Missing verdicts or an incomplete partition stop publication.
`tested_columns` counts columns in blocks reaching the width, including any
unscored tail. Check input = tested + short and retained = input − discarded.
The fragment map links original input blocks to output blocks. Compose it with
conversion maps before interpreting original coordinates. The export coverage
table is separate from post-filter per-sample statistics.
For CASTER-pair retain original distances across removed columns. Do not use
compacted FASTA column differences as physical distances. The separate window
route needs confirmed physical coordinates, per-sample length and occupancy
criteria, then at least four surviving taxa for a window tree. These window
criteria are not automatic raw-MAF filters.

## FASTA, maps and downstream boundaries

Conversion preserves input characters, reference-scaffold block order and all
cohort samples, padding absent rows with gaps. It rejects overlapping/out-of-order
reference blocks. It does not fill unaligned physical intervals, change N to gap,
uppercase sequence, or apply a locus-length threshold.

Output names `unit000001` etc are filename-safe IDs; `alignment_inputs.tsv` maps
them back to the exact selected reference sequence. Coordinate files:

- `genome_maps.tsv.gz`: per-sample non-gap RLE spans, original forward genome
  intervals, strand and source block. Reverse intervals retain direction metadata.
- `block_maps.tsv.gz`: source MAF block/attributes to output alignment-column span.
- `reference_gap_anchors.tsv.gz`: adjacent actual reference positions on either
  side of a reference-gap run, including across blocks; absent anchors stay blank.

FASTA column numbers are not physical coordinates. `statistics_inputs.tsv`,
`sample_map.tsv` and `sequence_map.tsv` enter the existing metrics script:

```text
/absolute/python sequence_metrics.py --loci statistics_inputs.tsv
  --samples sample_map.tsv --sequence-map sequence_map.tsv --output-dir stats
```

Use the separate RLE maps for physical coordinate operations. They are not
misrepresented as the metrics tool's one-real-reference-coordinate-per-column
BED, because reference gaps have no such coordinate. WGA retains
`evaluation_state=pending,tree_ready=false`; no `l3_inputs.tsv` is issued.
Conversion records reference srcSize in `reference_lengths.tsv` and binds
`source_maf.json` to the audited input. Only a separate, explicitly confirmed
[physical-window selection](wga-windows.md) exports reviewed inputs for [L3-03 concatenation](concatenation.md) on disjoint windows or L3-04 gene trees.
Full WGA quality acceptance and CASTER handoff remain separate.
Do not automatically apply the locus/CDS ≥50% missingness/TAPER/trimAl rules to
whole chromosomes, or impose a common-ACGT-only subset for every downstream task.

## Storage and validation scope

Use [site-capability staging](node-local-jobs.md). Declare large FASTA/HAL/MAF,
libraries and guide/XML as inputs; genome/cohort TSVs and JSON/runtime files as
relocatable configs. Shared tool paths stay in the allowlist. Run inside the
allocated task workspace and export the corresponding TSV handoffs, including
sample/sequence maps and statistics/alignment manifests together after conversion.
The stage runner publishes persistent paths and verifies stage-out; temporary
jobstores and local paths in command logs remain provenance.

Indexes and maps use disk; FASTA conversion limits open spools and holds one MAF
block at a time. Genome validation uses one FASTA record at a time. Index creation,
source/output hashing, native Cactus and metrics memory still need a real-data
resource assessment. Tests cover synthetic coordinate oracles, tool doubles,
failure/resume and independent stage/statistics integration. They do not establish
native Cactus/RepeatModeler performance, biological orthology accuracy or a
completed large-data noDupes export.
