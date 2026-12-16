# Parameter selection

Use the [Parameter Advisor](../parameter-advisor/README.md) for the matching stage, evidence labels, resource estimates and confirmation format. For an explanation without host access, describe project policy and mark the installed version unverified.

Recommend parameters only after checking the installed tool version and the relevant tool documentation. Label defaults, project-tested settings, and proposals separately.

Apply the [global confirmation rule](analysis-confirmation.md). Present the actual
parameter/resource proposal, including software defaults that will be used, and
obtain the user's confirmation before adoption. The assistant may propose values,
but must not select them on the user's behalf. A previously accepted, unchanged
parameter plan can be reused without repeated questions.

## Resource allocation

- Ensure `parallel_jobs * threads_per_job <= allocated_cpus`.
- Estimate memory from the tool, input size, taxon count, and concurrency; do not infer memory from CPU count alone.
- On SLURM, keep threads in the command consistent with `--cpus-per-task` and record wall time and peak memory after completion.
- For large inputs, validate a representative subset before scaling.

## Data-sensitive choices

For [L3-03 concatenation](concatenation.md), confirm the L3-02 cohort and reviewed loci,
single-copy representation, missing-data policy and partitions. Review the completed
matrix and intended downstream engine before confirming the selector, candidate base models, rate variants, criterion and partition merging. Confirm PF2 branch lengths and any clustering parameters. MOOSE output requires RAxML-NG.
Review the fitted scheme before choosing ML with bootstrap or Bayesian inference with
explicit priors, run and chain counts, sampling, heating, burn-in and convergence review.
Confirm seeds, versions and resources for each stage.

For [L3-04 gene trees](gene-trees.md) confirm the selection tool, information
criterion and ML engine separately. Never silently switch a model or route.

For whole genomes, HAL or Multiple Alignment Format (MAF), use the
[WGA parameter advisor](../parameter-advisor/wga.md) for masking, Cactus,
hal2maf, native AlnFilter2 and pilot interpretation. Consult the
[physical-window contract](wga-windows.md) for geometry and filter profiles. Return to
[WGA intake](../tool-selector/references/data-routes.md#wga-intake) for a concrete plan.
The MAFFT and locus-level filtering guidance below applies to separate routes.

- WASTER: establish coverage and crown age; avoid feeding unnecessary deep coverage without a documented subsampling rationale.
  All WASTER tree outputs require fixed-topology ML lengths afterwards. Confirm
  IQ-TREE/RAxML-NG, absolute executable/version, model, SNP treatment and seed
  before inference; reuse the confirmed thread/timeout budget. Read the
  [shared length contract](waster-branch-lengths.md); no engine/model/ASC default.
- ASTRAL/wASTRAL: check gene-tree count, copy state, taxon occupancy, branch lengths, and support representation before choosing the variant.
  For large leaf sets, also review [integer and floating-point precision](astral-large-trees.md).
  Confirm `astral4` versus `astral4_int128` and distinguish fixed-topology
  `wastral_precise` annotation from guide-initialized NNI refinement. The current
  L4-01 driver implements explicit selectors without automatic fallback.
- CASTER: confirm WGA format and whether the chosen site/pair method matches data phasing and study depth.
- Alignment: the initial sample-by-locus length prefilter runs before alignment in L3-01. First ask the user to choose 200 bp (more permissive; exclude <200) or 300 bp (stricter; exclude <300); wait, with no automatic default. Also confirm the length basis (`acgt` or `iupac` in the nucleotide prefilter). Drop only short records, then loci with fewer than four retained distinct samples. Additional sample-count conditions remain user-specified. Legacy L3 whole-alignment 300/80 values are not adopted. L3-02 evaluates aligned outputs; whether to reapply a length threshold after masking/trimming must be confirmed separately. Already coordinate-aligned mapping windows skip realignment and receive their initial length screen in L3-02. See the [length-filter FAQ](../tool-selector/references/comparison-guide.md). Justify MAFFT mode, TAPER use, trimming method, and sensitivity checks.
- BUSCO: use assembled genomes with genome mode, transcript assemblies with transcriptome mode, and proteins with protein mode. Raw FASTQ is not a BUSCO genome input.

When evidence is insufficient, give a bounded parameter range and a pilot comparison rather than a single authoritative value.

## Confirmed alignment method

The user confirmed MAFFT **L-INS-i** as the default, with auto and other MAFFT
strategies available as explicit alternatives. CDS uses **protein-guided codon
alignment** after the length prefilter; noncoding unaligned NT uses direct NT
alignment. Already coordinate-aligned mapping windows skip realignment.
Reuse confirmed per-sample genetic codes, otherwise ask. Retain all terminal and
internal stop symbols/codons as confirmed; `--terminal-stop retain` is the CDS
default and legacy `strip` fails with migration guidance. The L3-01 runner derives guides from
real CDS and projects original codons; it does not invent DNA or repair frames.
Masking/trimming choices remain separate and must preserve coding frames/maps.

## WGDI / SOI sensitivity

Real-data WGDI/SOI selection requires a parameter-gradient comparison under the
[synteny workflow](synteny-orthology.md#parameter-gradients-and-user-selected-continuation).
Confirm the proposed candidates, pilot pairs and budget before testing; keep
inputs/evidence fixed when isolating parameter effects. Summarize block/OI
recovery, per-unit representation, copy composition and membership stability,
then give a reasoned recommendation. The user explicitly selects the candidate
for continuation. Largest locus count or the assistant's recommendation is not
selection. Retain all trial configs/results and do not extend the gradient or
relax a failing candidate automatically.

## Reference-mapping windows (L2-04)

Defaults are configurable starting points, not biological acceptance: MAPQ 30,
baseQ 20, minimum depth 3, maximum nonzero-depth quantile 0.99 (or explicit fixed
maximum below the pileup cap), genotype GQ 20 (single-sample nonvariant REF QUAL
only when GQ is absent, ALT=. and GT=0/0 or 0|0), indel padding 5 bp, sample callable
fraction 0.1. Windows require explicit sizes/step. L2-04 exports all windows,
individuals and columns with statistics only. Window/sample/site suitability,
effective length and informative-site thresholds belong to the implemented
L3-02-sequence-evaluate module; former L2-04 thresholds are removed and are not
silently adopted as new defaults. Grid windows keep Ns
outside selected analysis regions. Review sparse target data before choosing scale.
Duplicate marking is an explicit choice, especially for capture libraries.

samtools depth -q is baseQ and -Q is MAPQ; bcftools mpileup uses the opposite
letters. This implementation disables pileup BAQ and records that choice. Depth
and pileup overlap rules differ; do not equate their depth values. Missing/no-record
sites stay N. Main windows retain invariant and multiallelic sites without MAF
selection or SNP-only ASC; compare reference/window/missingness sensitivities.
Recovery is deterministic homozygous-only: mask that individual's heterozygous
GT, not the other individuals at that coordinate. Copy exclusions/allowlists
must come from explicit reference-bound evidence, not depth/MAPQ heuristics.
Former recovery-mode and seed settings are rejected rather than ignored.

For the L3-02 locus route the user confirmed: missing = gap + N/?/X, denominator = full alignment
width, exclude a record at >=50% (including exactly 50%); IUPAC is separate.
Retain other samples/copies at that locus. Then official multi-k TAPER once,
cutoff 3. CDS masks are detected in corresponding protein guides and projected
to original codons as NNN, reusing explicit genetic codes. Do not repeat the
missingness filter automatically after masking or adopt whole-locus metric
cutoffs. Recount distinct samples with ACGT: <4 blocks tree use and archives the
locus. In [L3-05](gene-tree-evaluation.md), confirm a reporting threshold in the original support units or null. TreeShrink is optional and diagnostic only. Confirm mode, quantile and centroid setting before use. No global sample deletion. See the
[evaluation contract](pipeline-execution.md) and
[missingness FAQ](../tool-selector/references/comparison-guide.md).

Offer trimAl as an alternative to TAPER (`--cleaner trimal`), after the same
per-record missingness screen. Ask for `automated1`, `gappyout`, `strict`,
`strictplus`, `nogaps`, `noallgaps`, or manual `gap_threshold`; no trimAl preset
is selected automatically. Manual threshold is the minimum non-gap fraction
in [0,1] and requires an explicit value. CDS selects columns on the protein
guide and removes original complete codons. Mapping BEDs are regenerated from
the validated native zero-based column map. Do not combine cleaners, reapply
missingness, or infer a new scientific threshold without confirmation.
