# L3-02: Sequence evaluation and filtering

Before a concrete analysis, follow the [Skill-wide user-confirmation rule](analysis-confirmation.md).
Confirm all task-required information/choices and the proposed parameter/resource
plan with the user first. Defaults, examples and discovered file values are not
confirmation. Reuse explicit confirmations that still apply; wait on unresolved
required items instead of deciding for the user.

Status: **report-only statistics implemented** in `sequence_metrics.py`.
The missingness -> selected TAPER/trimAl route is implemented in `filter_sequences.py`.
Other filters/trimming and final evaluated tree handoff remain pending.
Statistics completion is not an evaluation pass.

For WGA, use the existing L3-01 stage runner with `--step maffilter` for
native MafFilter AlnFilter2 via `wga_maffilter.sh`, or `--step audit` for
read-only coordinate QC. Require verified unique coordinates. No custom MAF
filter, wLCS or automatic locus trimming. Short blocks pass unchanged and
are counted separately. The handoff remains pending tree evaluation. Read the
[independent WGA stages](wga-workflow.md).
For mapped [physical windows](wga-windows.md), run
`wga_window_evaluate.py --step compare` for explicit profiles. Only
`--step select` exports one reviewed scheme/profile as nucleotide FASTAs.
The locus/CDS TAPER/trimAl route below does not automatically apply to WGA.
See [genome routes](genome-phylogeny.md).

## Report-only statistics

The requested statistical layers preserve all sequences, samples, columns and
loci, including short/all-N/<4-sample inputs. No thresholds are applied and no
`l3_inputs.tsv` is published. Malformed FASTA, unequal lengths, unknown sample
IDs or invalid coordinate maps fail the run rather than silently skip a locus.

```bash
/absolute/environment/bin/python /absolute/skill/pipeline-templates/L3-02-sequence-evaluate/sequence_metrics.py \
  --evaluate-inputs /persistent/alignment/evaluate_inputs.tsv \
  --output-dir /persistent/statistics-run
```

Use the user's absolute Python runtime in a compute allocation. The runner uses
one CPU, serial loci, and memory proportional to the current alignment and its
column/pattern data. `--allow-local` is for small development tests. No environment
manager, hostname, partition or scratch root is hardcoded.

- `--evaluate-inputs` accepts L3-01 aligned CDS/NT rows and L2-04 pending reference
  window groups. Window groups without dataset IDs use structural labels
  `w<window_size>`; sizes stay separate. Unaligned/AA/tree-ready rows are rejected.
- Alternatively, `--loci` TSV requires `dataset_id,locus,path,sequence_kind`
  (`nt|cds`) and optional `column_map`, plus `--samples` TSV (`sample`) and
  `--sequence-map` TSV (`record_id,sample`, optional `dataset_id,locus` scopes).
  Paths resolve against their manifest unless absolute. Stale absolute paths fail;
  no guessed relocation, taxon collapse or representative-copy selection occurs.
- CDS must have triplet gaps and length divisible by three; statistics does not
  repeat translation, change genetic codes or alter terminal-stop policy.
- Optional column maps are BED with exactly chrom/start/end (no header), 0-based
  half-open intervals concatenated in alignment order, covering every column once.
  Reference-window handoffs require them. They are validated and never altered.

| Output | Contents |
|---|---|
| `sequence_metrics.tsv` | Actual records: span, ACGT, gaps, N/`?`/X, unknown and IUPAC counts/fractions, longest missing runs, GC/base frequencies |
| `sample_locus_metrics.tsv` | Every expected sample/locus: copy counts, copies with ACGT, union of resolved columns, absent/no-ACGT/observed state |
| `column_metrics.tsv.gz` | Column1 and optional original BED coordinates, A/C/G/T counts, resolved states, distinct-sample coverage, record-level entropy/informativeness |
| `locus_metrics.tsv` | Counts/occupancy, character totals, zero/one/two/three/four-state columns, patterns, information, composition and min/median/max/mean distributions |
| `pairwise_metrics.tsv.gz` | Optional `--pairwise all`: record pairs, shared ACGT positions, identical positions and their ratio |
| `statistics_plan.json`, `complete.json` | Input/tool/code/parameter fingerprints and report-only pending status; guarded `--resume` |

Calculation definitions (no filtering meaning implied):

- Case-insensitive counts; source files remain untouched. Resolved = ACGT;
  ambiguous = RYSWKMBDHV; unknown = N/`?`/X; gap = `-`. Character fractions divide
  by full alignment width. Both gap+unknown and all unresolved (non-ACGT) fractions
  and longest runs are reported, without selecting a future missingness policy.
- GC = (G+C)/ACGT; per-record base frequencies also use ACGT denominators. Zero
  denominator gives an empty/NA value, never fabricated zero GC or similarity.
- Sample occupancy = distinct samples with any ACGT / complete declared cohort.
  All-N records do not count as observed. Absent samples are reported explicitly.
  A sample with any resolved copy counts once per column; copy unions do not
  synthesize a sequence or choose a representative.
- Resolved-state counts use ACGT only. Zero-state columns are separate from
  invariant (one-state) columns; variable means >=2 states. Informative means
  >=2 states each occurring >=2 times in **records**, including eligible tri- and
  tetrastate columns. Family copies are explicitly record-level signal metrics,
  not independent sample replicates. Columns partition the original full width.
- Per-column entropy = `-sum(p*log2(p))` over resolved record counts; the locus
  average excludes no-ACGT columns (NA). Patterns retain record order, normalize
  unresolved characters to `?`, and include all-unknown patterns without claiming
  that such patterns are informative.
- Record RCFV = mean summed absolute deviation from equal-record mean A/C/G/T
  frequencies. Records without ACGT are omitted from this computation only;
  `composition_records` records the denominator, and no data record is removed.
  DNA nRCFV = `RCFV * sqrt(alignment_width) / 400`, following the
  [reference formula](https://github.com/JFFleming/RCFV_Reader/blob/main/RCFVReader_v1.pl).
  Family copies retain equal record weights; missingness accompanies interpretation.
- Pairwise calculations default off (quadratic record count). With explicit
  `--pairwise all`, only positions where both records have ACGT enter identity;
  matching N/gap is excluded and no overlap is NA. Report overlap/identity
  distributions and zero-overlap pairs. No gene trees/tree metrics are computed.

Biopython parses FASTA. Optional established
[AMAS summary](https://github.com/marekborowiec/AMAS) is called using
`--amas-script /absolute/AMAS.py --amas-sha256 <pinned_hash>`, through the same
Python on a normalized copy inside the new report output. Native tables/logs and
reversible IDs are retained. Counts of records, columns, cells, variable and
informative columns are checked; mismatch/tool failure blocks report publication.
AMAS GC/ambiguity definitions differ, so its percentages do not override the
explicit metrics above. No auto-installation or PATH discovery is performed.
Biopython core statistics remain available without optional AMAS.

Changed code/data/tool/parameters or damaged outputs require a new run instead
of invalid resume. Actual dataset scope/output/resources and optional pairwise
cost/tool bindings still require user confirmation before research analysis.

## Missingness -> selected cleaner interface

The user confirmed this exact sequence (2026-12-07):

1. For each actual sequence record, count `-`, N, `?` and X as missing; divide by
   the **full current alignment width**, including terminal gaps. IUPAC ambiguity
   is reported separately. Exclude at **>=50%**, including exactly 50%.
2. Exclude only that record at that locus/window. Retain other samples and copies,
   all original columns, input FASTA and exclusion evidence. Do not delete a
   sample from other loci or use a locus-wide missingness average to drop a gene.
3. Recount distinct samples with ACGT. The existing <4 lower bound blocks that
   locus for tree use; its surviving records remain in `blocked_loci/`, not deleted.
4. For eligible loci run **official TAPER multi-k once, cutoff=3**. NT masks are
   N; CDS is represented by its corresponding protein alignment, with newly
   introduced X masks projected to original codons as NNN. Genetic codes must be
   explicit/reused, never guessed. Triple-gap codons and all retained stop codons
   are protected; no new alignment, codon choice or frameshift repair is performed.
5. Recount observed samples and report post-mask missingness. Do not automatically
   run a second >=50% exclusion pass. Recompute/review full statistics using the
   output handoff before confirming further evaluation/tree inference.

TAPER remains the previously confirmed route (`--cleaner taper`, also the
compatible default). Alternatively choose **trimAl**, after the same per-record
missingness screen. Ask the user which trimAl method to use before actual
analysis: `automated1`, `gappyout`, `strict`, `strictplus`, `nogaps`, `noallgaps`,
or `gap_threshold` with an explicit minimum non-gap fraction in [0,1]. The
wrapper requires `--trimal-method`; no preset or combination of cleaners is
inferred. TAPER masks residues; trimAl deletes entire alignment columns.

```bash
/absolute/environment/bin/python /absolute/skill/pipeline-templates/L3-02-sequence-evaluate/filter_sequences.py \
  --evaluate-inputs /persistent/alignment/evaluate_inputs.tsv \
  --statistics-dir /persistent/statistics-run \
  --cleaner trimal --trimal /absolute/environment/bin/trimal --trimal-version 1.5.1 \
  --trimal-method USER_CONFIRMED_METHOD \
  --genetic-codes /persistent/confirmed_sample_codes.tsv \
  --output-dir /persistent/trimmed-run
```

For manual trimming add `--trimal-gap-threshold USER_CONFIRMED_NON_GAP_FRACTION`.
Omit genetic codes for NT-only input. trimAl does not require Julia/TAPER
arguments, and the two sets of cleaner arguments cannot be mixed.
`-keepseqs -keepheader` preserves record membership; native `-colnumbering`
reports zero-based kept columns. The wrapper validates unique IDs, indices and
each output residue against the original selected columns. CDS trims the
corresponding protein guide and projects kept columns onto **original complete
codons**, including a retained terminal stop if selected. For a protein guide
indistinguishable from nucleotide characters, similarity-based methods stop
instead of silently relying on trimAl's datatype inference; a confirmed gap-only
method remains available. Original source files are preserved.

trimAl outputs `pre_trimal/`, native input/output/logs and
`column_maps/*/*.columns.json`. Reference-window BEDs are regenerated for the
kept original columns, with handoff state `reference_coordinate_trimmed` and
`requires_mafft=0`. No surviving observed samples/columns, or fewer than four
observed distinct samples, blocks tree use and archives the locus. Recompute
statistics using the same `statistics_inputs.tsv` interface below. Final
evaluated tree handoff remains pending for both cleaners.

For CDS, guides are generated from the existing codon MSA under the explicit
per-sample code, preserving column homology. Partial unknown codons become X in
the internal guide; the source codon stays unchanged unless TAPER introduces a
new mask at a resolved amino acid. Ordinary nonstandard codes are supported;
Internal and terminal stops use X **only in the temporary cleaner guide**, so
their original CDS codons are protected from new TAPER masks. This does not
replace stars in source/OrthoFinder proteins or recode/mask source CDS. They do
not block continuation. Context-dependent dual-coding tables still need an adapter.

```bash
/absolute/environment/bin/python /absolute/skill/pipeline-templates/L3-02-sequence-evaluate/filter_sequences.py \
  --evaluate-inputs /persistent/alignment/evaluate_inputs.tsv \
  --statistics-dir /persistent/statistics-run \
  --genetic-codes /persistent/confirmed_sample_codes.tsv \
  --julia /absolute/julia/bin/julia --julia-version 1.10.4 \
  --julia-project /absolute/confirmed_julia_project \
  --taper-script /absolute/TAPER/correction_multi.jl --taper-sha256 PINNED_SHA256 \
  --output-dir /persistent/filtered-run
```

The same explicit `--loci/--samples/--sequence-map` entry as the statistics runner
is also supported. Reuse exactly the statistics inputs and cohort; the receipt,
all report outputs, source/tool fingerprints and per-record counts are verified.
Genetic codes are required for CDS and not needed for NT-only inputs.
Julia and TAPER paths/version/hash are execution-host bindings, not examples to
reuse unchanged. Julia's ArgParse dependency must already be available in the
selected project/load path. The wrapper preloads it in the same process and fails
before TAPER's upstream auto-install branch if unavailable; no runtime Pkg.add.
Use an isolated project/depot when provisioning dependencies, not a shared-prefix
upgrade. Explicit `JULIA_PROJECT/LOAD_PATH/DEPOT_PATH` context is recorded.

Outputs include `pre_taper/`, final `alignments/`, `excluded_sequences/`,
`blocked_loci/`, unchanged `column_maps/`, native inputs/outputs/logs, per-record
decisions, per-locus counts and new-mask counts. Four distinct samples are counted
before and after TAPER; copies do not inflate the count. A failure, invalid mask,
changed ID/gap/width, timeout or stale statistics blocks final publication; there
is no silent copy-through. Matching inputs/tool/runtime/code/output fingerprints
are required for `--resume`. If no locus remains eligible, reports are retained,
the handoff is empty and exit status is 2 (`STOP_NO_ELIGIBLE_LOCI`).

`statistics_inputs.tsv` plus per-dataset sample/sequence maps preserves the complete
expected cohort and coordinates. Use it for post-filter reports:

```bash
/absolute/environment/bin/python /absolute/skill/pipeline-templates/L3-02-sequence-evaluate/sequence_metrics.py \
  --evaluate-inputs /persistent/filtered-run/statistics_inputs.tsv \
  --output-dir /persistent/post-filter-statistics
```

This output is still **pending**, not `l3_inputs.tsv` or a declaration that all
tree-suitability checks have passed. No whole-locus length/PI/GC/occupancy criteria,
trimming or repeated length threshold are silently added. TreeShrink may be used
**after gene-tree inference**, with separately confirmed settings.

After post-filter review and explicit user acceptance, the [gene-tree runner](gene-trees.md)
can consume the selected subset of this manifest with `input_kind=filtered`
and the corresponding sequence map. Raw pre-filter reports are ineligible.

## Position and numbering migration

After L3-01 alignment and L3-02 evaluation, confirm the eligible routes.

- [L4-02 site-based inference](pipeline-L4-02-site-based.md) uses a reviewed site matrix, optionally prepared by L3-03 matrix only. See [SNP routing](snp-routing.md).

- [L3-03 concatenation](pipeline-L3-03-concatenation.md) accepts reviewed single-copy alignments after post-filter statistics or selected WGA windows.
- [L3-04 gene trees](pipeline-L3-04-gene-trees.md) → [L3-05 tree review](pipeline-L3-05-gene-tree-evaluate.md) → L4-01.

Unaligned per-locus CDS is length-screened
before alignment. Reference-mapping
windows are already coordinate-aligned (`requires_mafft=0`) and enter this module
directly with their original column maps. An alignment is not an evaluation pass.

Rerender external jobs after renumbering and
use new outputs when code/path fingerprints differ. Historical packages, receipts,
logs and results retain the old identifiers; they are not silently converted.

## Confirmed first filtering rules and pending choices

The first sample-by-locus length screen now runs **before alignment**, using
L3-01 `prefilter_sequences.py` for unaligned NT inputs. The question and rules
below govern that upstream screen; do not wait until after alignment to apply it.
See the [prefilter interface](pipeline-L3-01-alignment.md). An unchanged confirmed choice
is reused here, not asked again. This module still owns postalignment suitability
evaluation. Recompute lengths/counts after masking or trimming; a second threshold
application needs an explicit plan rather than silent reuse of the first screen.
Already coordinate-aligned mapping windows bypass realignment and perform their
initial length screen here; the new prefilter script does not process their maps.

The user specified **per-sample, per-locus filtering first**: a short sequence
is excluded for that sample in that gene/window, not a reason to discard the
whole gene/window or remove that sample globally. Preserve original data and
record sequence-level exclusion reasons before recalculating locus occupancy.

The same scope applies to **postalignment missingness**. Compute and assess it
for each sequence within its sample-by-locus/window context. If one record exceeds
the user-confirmed limit, exclude that record only from that locus/window; retain
the other qualifying records. Do not remove that sample from other loci, discard
all records of the locus, or use aggregate locus missingness as a substitute for
this sequence-level rule. For families, assess each gene-copy record and preserve
all qualifying copies; a sample with a retained qualifying copy is still counted
once. Recalculate distinct sample counts after exclusion and apply the <4 floor.
Other whole-locus criteria require separate explicit confirmation; a single
record's high missingness is not such a criterion.

In a five-sample locus, if one sequence has 70% missing
data and the other four have 10%, the **confirmed >=50%** limit removes
only the 70% record. Four samples remain, so this missingness screen and the
sample-count floor do not reject the locus. With only three samples remaining,
the whole locus is blocked by the sample-count floor and its data is archived.
The user confirmed the missingness definition and TAPER plan above. The separate
statistics runner remains report-only; the new filter runner executes this rule.

Before the **first length screen**, ask the user explicitly:

> Which per-sample effective-length threshold do you choose for the first filter, **200 bp (lenient, exclude <200 bp)** / 首次过滤选择哪种逐样本有效长度门槛，**200 bp（较宽松，排除 <200 bp）**，
> or **300 bp (strict, exclude <300 bp)**? / 还是 **300 bp（较严格，排除 <300 bp）**？

Wait for an explicit choice before execution. Neither option is preselected or
an automatic default; recommending one does not select it. The user's approval
of this question policy is not a dataset-specific threshold choice. A sequence
exactly at the selected threshold passes this length check only. Record the
chosen threshold, effective-length definition and application stage in the
confirmed analysis plan; reuse an unchanged, already confirmed plan without
asking again. Explain the tradeoff using the length-filter FAQ linked from the
[parameter guidance](parameters.md).

After those exclusions, a gene/window with **fewer than four retained distinct
analysis samples** is excluded. Four is the absolute sample-count floor, not an
automatic pass of every other quality criterion. Multiple gene copies from one
sample must not inflate the sample count; use the supplied sequence/sample map.
The user's additional configurable sample-count criterion is not yet resolved:
clarify whether “upper bound” means a user-chosen stricter minimum/occupancy or
a maximum sample count. Do not infer either interpretation or adopt 80%.

The supplied paper, *The impact and interplay of long and short branches on
phylogenetic information content* ([DOI](https://doi.org/10.1016/j.jtbi.2012.08.040)),
derives model/branch-dependent requirements for **aligned sequence sites**; it
does not prescribe any universal 100/200/300 bp filtering cutoff. The two offered
thresholds are practical options, not a result of that paper or confirmed runtime
values. Effective-length definition, IUPAC treatment, the user's choice and
the exact postalignment/trimmed evaluation plan need confirmation
before actual filtering. Do not count padding gaps/Ns as observed sequence length
or equate length with the number of informative/overlapping sites.

Existing L3 whole-alignment length/occupancy filters do not implement these rules
and their numerical defaults are not automatically L3-02 settings. Only the
explicit missingness and selected TAPER/trimAl rules above are implemented; other criteria remain pending.

## Responsibility

Evaluate sequence/window suitability for tree inference and apply the selected
sample, site and locus/window filters. For reference-mapping windows, this includes
coverage/missingness, sample/site occupancy, effective length and information
content. Statistics and the selected missingness/TAPER/trimAl routes are implemented above;
other thresholds and final evaluated handoff remain to be developed;
the former L2-04 thresholds are not automatically adopted as L3-02 defaults.
Other L2 sequence routes and their adapters can be specified in later development;
this change does not claim those legacy exporters have already been migrated.

## Current L2-04 handoff

[L2-04](pipeline-L2-04-ref-mapping.md) now publishes `evaluate_inputs.tsv`, with one row per
window-size group and `evaluation_state=pending`. All windows, manifest
individuals and original columns survive export, including all-N/monomorphic
windows. Base-level evidence masks and sample recovery checks remain upstream.

| File/field | Meaning |
|---|---|
| `fasta_dir` | Unfiltered reference-coordinate window alignments |
| `window_manifest.tsv` | Window ID/size, chr/start/end, alignment/column-map paths |
| `window_stats.tsv` | Full-cohort data counts, variable/informative/three-state statistics; report only |
| `window_samples.tsv` | Per-window individual callable bases/fractions; no pass/fail labels |
| `window_sites.tsv.gz` | Per-original-column callable-individual count and resolved A/C/G/T states |
| `sample_map.tsv` | Individual/sample to taxon labels; no automatic species collapse |
| `sequence_map.tsv` | FASTA record to individual mapping |
| `*.columns.bed` | Identity map of the original window to 0-based, half-open reference coordinates |

Informative/variable-state statistics conservatively count resolved A/C/G/T;
The current L2-04 recovery emits A/C/G/T/N only: heterozygous genotypes are
sample-specific N masks; reference-bound copy evidence excludes multi-copy sites.
Coverage denominators refer to the original manifest individuals, not the subset
remaining after a later filter. Dataset group IDs keep window sizes separate;
old seed-based groups belong to historical recovery modes, not current inputs.

## Planned SOG branch handoff

The [confirmed SOG split](synteny-orthology.md#confirmed-downstream-split)
is copy-preserving SOG families → ASTRAL-Pro, and their strict single-copy subset
→ ASTRAL-IV / eligible wASTRAL, after independent L3-01 alignment, L3-02 evaluation
and L3-04 gene-tree inference. Evaluation must preserve unique gene IDs/copies and
gene-to-analysis-unit maps for the family branch, and validate the specified
unit set for the strict branch. Do not silently select one family copy or pool
the two datasets. End-to-end validation on research data remains pending. SOG and OrthoFinder/RNA exports now
publish only **matched CDS** as evaluation/alignment input (`sequence_type=nucleotide`).
Protein also serves as the L3-01 CDS alignment guide, not a second tree dataset. Preserve
CDS IDs/frames and source protein-CDS mapping; missing CDS blocks continuation.

## Evaluation output

Preserve the unfiltered source dataset and all exclusion reasons. If columns are
removed, regenerate their physical coordinate maps; retain sample/sequence IDs
and group membership. Publish filtered data, before/after statistics and decisions,
and only then choose L3-03 concatenation, L4-02 site-based inference or L3-04 gene trees. Use the WGA select directory for physical windows or the filtered directory plus reviewed post-filter statistics for ordinary alignments. Already
reference-aligned windows retain `requires_mafft=0`; tree suitability is independent
of whether an alignment already exists.

Until evaluated and reviewed, L2-04 completion does not authorize
passing its raw windows directly into L3-04. No automatic fallback or assumed pass.
