# WGDI → SOI → SOG: positional evidence for orthology

The explicit chromosome-level annotated-genome chain is FASTA+GFF3 → longest
protein/CDS isoform → OrthoFinder HOG/native orthology → WGDI/SOI →
single-copy/family CDS alignment/filtering/trees. This is a formal selected route,
not reserved to supplementary WGD analysis. See [genome routes](genome-phylogeny.md).
The [annotation front end](genome-annotation.md) now produces matching protein/CDS,
WGDI coordinates/lens and original-ID maps. The user accepted the current native
orthology-pair handoff; no additional HOG association adapter is required here.
Workflow orchestration is deferred to Snakemake. Existing WGDI coordinates are
not raw GFF3; selected proteins/CDS/coordinates must use matching IDs.

Use this optional route for an explicitly selected synteny/orthology question with
sufficiently contiguous annotated genomes and reliable gene coordinates. RNA
protein sets alone provide no chromosome-order evidence. Read the
[confirmation rule](analysis-confirmation.md): confirm analysis units, coordinates,
protein representatives/ID maps, comparisons (including any self-comparisons),
settings and resources before actual execution. No example threshold authorizes
an analysis. This route does not replace copy-preserving HOG analysis.

## Roles and terminology

| Component | Role |
|---|---|
| OrthoFinder | Native gene-tree/orthology inference supplies ortholog relationships; it is more than similarity clustering |
| WGDI `-icl` | Uses protein homology and gene order to detect collinear blocks; a block need not be orthologous |
| SOI `filter` | Uses an orthology-pair evidence set to evaluate/filter blocks by Orthology Index |
| SOG | Syntenic orthogroup, a cluster of synteny-supported genes; it can contain multiple copies per unit |
| Strict single-copy SOG | An explicitly extracted subset with exactly one gene from every specified analysis unit |

For a block, OI is the number of its gene pairs supported by the selected orthology
evidence divided by the number of block gene pairs. It is a block-level index,
not a posterior probability or a guarantee that each retained pair is orthologous.
Do not label every gene in a retained block as individually verified solely by OI.
OrthoFinder HOGs and SOI SOGs are distinct data products.

## WGDI input contract checked against official 0.75 documentation

The new `wgdi_pairwise.sh` invokes `synteny_pipeline.py --mode wgdi`. Its render
parameters are `PYTHON_BIN`, `SAMPLE_LIST_FILE`, `CONFIG_FILE`, `OUTPUT_DIR`,
`CONDA_ENV`, `RESUME`. Python/environment are bound through an execution-host
[runtime](runtime-paths.md); scientific settings and absolute tool paths are JSON.

Sample TSV columns: `sample`, `protein_fasta`, `gff`, `len_file`; optional
`coordinate_map`. Paths resolve relative to their TSV or as execution-host absolute
paths. Use already selected gene representatives, normally the new OrthoFinder
entry's `prepared/proteomes/*.fa`. The supplied protein set defines the intended
coding-gene representation; this step does not choose transcript isoforms.

WGDI GFF is **not GFF3**. It is a headerless 6/7-column table:

```text
chromosome  gene_or_product_id  start  end  strand  order  optional_original_id
```

Coordinates are 1-based closed, chromosome bounds must match lens, and strand is
`+` or `-`. Input order is not trusted: records are sorted by coordinate and the
sixth column is regenerated as 1..N on each chromosome. The original order/IDs
remain in `coordinate_map.tsv`; source files are never rewritten. The seventh
column preserves the source original ID and is not used by WGDI for indexing.
An optional `coordinate_map` TSV (`coordinate_id`, `protein_id`) provides a
bijection when coordinate gene IDs differ from protein-product IDs. Do not guess
relationships from suffixes. Each representative requires exactly one coordinate.

Lens output has exactly three columns: chromosome, bp length, represented gene
count. Input may provide chromosome/bp length with an optional original count;
the represented count is recomputed from normalized coordinates. A FASTA .fai
is not accepted as a lens file. Chromosomes and genes gain a sample namespace
exactly once, with matching existing namespaces preserved.

`coordinate_subset_policy=exact` rejects coordinates outside the protein set.
The alternative `protein_matched` must be confirmed: it records omitted
coordinates and rebuilds order/counts for the explicitly supplied protein set.
Use the [FASTA+GFF3 extractor](genome-annotation.md) to obtain matched coding
representatives and these coordinate tables. The WGDI consumer itself does not
parse raw annotation hierarchy; alternative conventions require explicit conversion.

WGDI JSON requires these keys (no implicit scientific defaults):

- `threads`, `timeout`: allocation budget and per-tool timeout in seconds.
- `tools`: absolute `wgdi`, `blastp`, `makeblastdb` executables;
  `expected_versions`: their already audited version strings, not a request to
  install latest. Use the WGDI version in the selected environment.
- `pairs`: explicit ordered pairs such as `[["sampleA","sampleB"]]`. Add a
  self pair only if that within-genome question is intended. No automatic all-pair
  expansion, assumed outgroup, WGD history or subgenome assignment.
- `coordinate_subset_policy`: `exact` / confirmed `protein_matched`.
- `blast_evalue`, `blast_max_targets`, `blast_max_hsps`: BLASTP search settings;
  standard 12-column outfmt 6 is fixed for the WGDI interface.
- `wgdi_comparison`: `genomes` or `chromosomes` as appropriate to the question.
- `wgdi_multiple`: integer controlling top-ranked homology scoring, **not ploidy**.
- `wgdi_score`: integer BLAST-score cutoff; `wgdi_grading`: three scoring values;
  `wgdi_mg`: the two directional maximum gaps; `wgdi_repeat_number`: homology cap.
- `wgdi_pvalue`: 0..1. The native algorithm's intrinsic anchor minimum still
  applies. Do not add undocumented `over_gap`/`wgdi_min_block` settings: the
  supplied 0.75 build does not safely parse that override. Additional retained
  block-length criteria belong to the explicitly configured SOI `min_block_pairs`.

The official parameter table and example configuration use different defaults
for some settings. Neither is silently treated as a universally optimal choice.
Order is fixed as the supported positional representation. The generated 0.75
config retains the official example's `positon = order` spelling; this version's
implementation uses order internally. Do not infer that other WGDI modules
support exactly the same position options.

One BLAST database is built per selected subject, then comparisons run sequentially
with the declared CPU budget. Outputs include normalized data and coordinate maps,
native logs/configs, per-pair blocks and `pair_results.tsv`. Relative per-pair paths
remain valid after archive copyback. Empty hits/blocks are reported explicitly;
they do not trigger relaxed thresholds. Only declared pairs are run.

## SOI input and OrthoFinder compatibility

`soi_filter_cluster.sh` invokes `synteny_pipeline.py --mode soi` with the same
render fields except `SAMPLE_LIST_FILE`. SOI JSON requires:

`threads`, `timeout`, `tools` (`soi`, `mcl` absolute paths), `expected_versions`,
`wgdi_run`, `orthofinder_results`, `oi_cutoff`, `oi_upper`, `min_block_pairs`,
`include_inparalogs`, `cluster_inflation`, `cluster_same_species`.

The WGDI run must pass its receipts/hashes. OrthoFinder must have final results,
SequenceIDs and native protein files, with **the same representative IDs and
protein sequences** used by WGDI. No rerun or silent relabeling of OrthoFinder
is used to resolve differences. All selected units must share this representation.

Some SOI readers search only old `Orthologues/*/*__v__*.tsv` directories.
The adapter reads native old/new pairwise files or OrthoFinder 3.2 combined
`Orthologs/<sample>.tsv[.gz]` files, validates species columns and gene identities,
and supplies a normalized two-column pair file through SOI's documented `-o`
pair interface. Final orthogroup membership is never substituted for actual
ortholog pairs. A disk-backed deduplicator prevents the adapter's pair set from
requiring an extra large in-memory collection.

`include_inparalogs` explicitly controls within-side co-ortholog combinations in
the evidence file, relevant especially to within-genome comparisons. It is
separate from `cluster_same_species`, which controls same-unit syntenic edges
in clustering. Confirm both rather than inheriting version-dependent defaults.

SOI's verified filter implementation retains **lower < OI <= upper** and applies
the declared minimum block length. `0.6` in the supplied article is an example,
not a universal cutoff. Standard output is kept as collinearity data and stderr
as a separate log. Empty retained blocks pause the branch without relaxing it.

The wrapper constructs the same unweighted synteny graph and calls absolute MCL
with explicit inflation and `-te threads`. It replaces the fragile upstream
`soi cluster` shell pipeline, which hardcodes ten threads and can mask failures
inside pipes. All graph genes must be accounted for in validated MCL membership;
singleton clusters and multiple copies remain in the complete SOG output.
This is a resource-controlled implementation of the unweighted clustering path,
not the optional OI-weighted or connected-component clustering modes.

Outputs: `orthology/orthology.pairs.tsv`, filtered native collinearity, filter
counts, `clustered/syntenic_orthogroups.mcl`, `sog_results.tsv`, provenance and
stage receipts. SOI package provenance/version must be established independently;
none is installed/upgraded automatically into the supplied environments.

## Current scope

Visualization is deferred at the user's request. The current workflow produces
filtered syntenic blocks, their OI evidence/statistics and SOG membership.

## Parameter gradients and user-selected continuation

For real data, use a sensitivity comparison before selecting WGDI/SOI results
for further analysis. A single example configuration or successful command is
not parameter validation. The assistant may propose a bounded gradient and
recommend a tested candidate; the user decides which complete parameter set
enters downstream work. This is a workflow decision, not a new scientific default.

1. Confirm the study objective, fixed inputs/representatives/orthology evidence,
   comparison pairs and any relevant known duplication history. Propose explicit
   candidate values/combinations, pilot scope, resource budget and stopping limit.
   Obtain approval of that concrete test plan before running it. Do not choose
   pilot taxa or add parameter combinations without confirmation. Existing
   user-designated, matching sensitivity results can supply the comparison.
2. Test WGDI sensitivity with the same homology-search evidence/settings and
   declared pairs. Prioritize a small, interpretable set of `wgdi_mg`,
   `wgdi_score`, `wgdi_pvalue`, `wgdi_repeat_number` and, when relevant,
   `wgdi_multiple`/`wgdi_grading`. Do not vary every field in an uncontrolled
   Cartesian product. `multiple` is not ploidy. If BLAST limits/evalue themselves
   are tested, label that as a separate search-evidence change. Assembly gaps
   and fragmentation must be considered when interpreting block recovery.
3. For plausible WGDI candidates, test SOI `oi_cutoff` and `min_block_pairs`;
   vary `oi_upper` only for an explicitly intended OI interval. Preserve the
   verified **lower < OI <= upper** boundary. If SOG clustering is being tuned,
   test `cluster_inflation` as a separately identified factor. Fix
   `include_inparalogs` and `cluster_same_species` to the confirmed biological
   interpretation, unless the user specifically requests an alternative-policy
   comparison. Do not change orthology evidence silently between candidates.
4. Give each complete WGDI/SOI/MCL configuration a stable candidate ID and
   separate output directory. Retain full configs, tool versions, inputs/hashes,
   logs, dependencies and status, including empty/failed trials. An empty SOI
   result pauses that candidate; it does not authorize relaxation or invalidate
   every other pre-approved candidate. Diagnose technical failures separately
   from a completed run recovering no signal. Do not expand the approved grid.
5. Summarize evidence in a comparison table, stratified by declared genome pair
   and relevant taxon/assembly-quality strata, plus a clearly labelled aggregate:

   | Evidence | What to compare |
   |---|---|
   | WGDI blocks | Counts, anchor-pair count per block distribution, unique covered genes and coverage denominators for each genome |
   | OI filtering | Input/retained block and pair counts, retention fractions, OI distribution for all input blocks as well as retained blocks |
   | Gene representation | Per-unit covered genes, missingness, and whether some comparisons/taxa lose most of their representation |
   | Optional diagnostic SOGs | Group sizes, represented-unit counts, per-unit copy counts, multi-copy/singleton proportions and strict single-copy counts under the same specified unit set |
   | Sensitivity | Shared genes/pairs and canonical group memberships between nearby tested configurations; report denominators and split/merge behavior |
   | Computation | Completion/empty/failure status, time and memory when measured; unmeasured values remain unavailable |

   Compare SOG **gene membership**, not arbitrary SOG numbers. Deduplicate pair
   coverage and state whether counts concern rows, unique pairs or unique genes.
   A high retained-block OI after raising the cutoff is expected selection, not
   independent proof of accuracy. Keep orthology evidence provenance visible.
6. Recommend a tested candidate, or a short list when evidence does not identify
   a clear tradeoff. Explain recovery versus filtering, representation across
   taxa, copy retention and stability under nearby settings. Prefer a supported
   stable region of the tested parameter space over an unexplained extreme.
   Never optimize solely for the largest single-copy set, highest retained OI,
   or agreement with a desired species-tree topology. Do not invent a weighted
   score, stability cutoff, or biological accuracy from these diagnostics.
7. Present the candidate IDs, full settings and comparison evidence to the user
   and **wait for explicit selection**. Record the selected run/dependencies,
   user decision and rationale. A recommended candidate remains unselected until
   accepted. A hybrid of settings from different trials is a new candidate that
   must be tested, not an already validated result.
8. Continue only from the selected result: production SOG clustering if not yet
   tested, copy-preserving SOG export and its strict single-copy subset, then
   L3-01 CDS alignment and L3-02 evaluation.
   Diagnostic clustering or extraction requested within the approved gradient is
   permitted for comparison, but none of its outputs is automatically promoted
   for alignment or tree inference. Reconfirm changed scope/settings, retain all
   unselected trials, and do not automatically fall back if the chosen run is
   insufficient. Parameter sensitivity does not replace L3-02 suitability checks.

The current `wgdi_pairwise.sh` and `soi_filter_cluster.sh` remain **single-config
executors**. The Skill organizes explicitly enumerated trial configs and reviews
their results under this procedure; there is no automatic grid search, numerical
recommendation scorer or user-consent inference in these scripts. SOI's current
executor also clusters each successful candidate; these SOGs are diagnostic
until selected. Existing CLI receipts establish integrity, not user selection.
No new automatic comparison report generator is claimed here. Use native block,
orthology-pair and SOG data to calculate the requested metrics; unavailable
metrics must be identified rather than fabricated. Visualization remains deferred.

## CDS sequence export for the two downstream branches

For the user-confirmed coding-gene workflow, **CDS is the sequence entering
downstream alignment and tree inference**, including RNA-derived HOG/single-copy
datasets. Protein homology, SOI evidence and OrthoFinder's own internal protein
alignments remain upstream operations. They do not authorize a protein L3 branch.

`export_sog_cds.py` exports family and/or strict single-copy CDS from a completed,
user-selected SOI run plus the corresponding completed OrthoFinder run. It checks
SOI provenance/stage hashes, the exact native orthology evidence and the verified
representative protein/CDS source. IDs are matched exactly; source CDS translation
was validated under the source run's explicit genetic code. No approximate ID
matching, reverse translation, whole-transcript substitution or isoform replacement.
Missing/mismatched CDS or source evidence blocks export rather than losing copies.

```bash
python /path/to/skill/pipeline-templates/L2-05-orthofinder/export_sog_cds.py \
  --soi-run /work/selected-soi --orthofinder-run /work/source-inference \
  --config /work/confirmed-cds-export.json --output-dir /work/sog-cds
```

Config contains `family` and/or `single_copy`; each requires explicit `taxa`
(analysis-unit labels) and positive `min_loci`. The full family branch preserves
the complete source cohort and every SOG copy. Strict single-copy accepts exactly
one copy per specified unit, rejects outside units/multiple copies/missing units,
and never prunes or chooses a copy. Values/thresholds must be confirmed for the
actual task; existing parameter-grid and final candidate selection rules apply.

Outputs are `family/cds/*.fasta`, `single_copy/cds/*.fasta`, per-branch
`sequence_map.tsv` (`record_id`, `sample`), `gene_tip_map.tsv`, group decisions,
counts/provenance and CDS-only `evaluate_inputs.tsv` (`sequence_type=nucleotide`,
`requires_mafft=1`). Family tips retain gene IDs; strict tips use validated sample
labels, with original gene IDs retained in the map. Insufficient branches are
`blocked_insufficient`; otherwise they remain `pending` for L3-02. Matching
`--resume` verifies inputs/code/settings/outputs. Archives can be exported with
their original provenance; keep output separate from both source runs.

### Legacy protein-only diagnostic extractor

`sog_single_copy_to_fasta.py` is a **legacy protein-only strict subset diagnostic**, not SOI
clustering and not a tool that makes all SOGs single-copy. It accepts .fa/.faa/.fasta,
requires exactly one gene from every named unit, records rejection reasons and
keeps gene/tip mappings. It does not prune extra taxa or choose a copy from a
multi-copy family. Malformed groups, missing sequences or repeated membership
stop instead of being silently skipped.

Supply a confirmed `--min-loci` for an intended analysis. Insufficient counts
are recorded in `criterion_state`. Its overall handoff is `blocked_requires_CDS`;
`evaluate_inputs.tsv` has a header only and never promotes proteins to alignment.
Use `export_sog_cds.py` for the formal CDS handoff. Historical protein FASTA and
reports remain intact; this diagnostic cannot substitute for CDS export.

## Confirmed downstream split

The user confirmed two independent branches from the **selected** parameter run:

```text
Selected SOI/MCL SOGs
  ├─ Preserve all copies in each family
  │    → matched CDS → L3-01 CDS family alignment → L3-02 evaluation → L3-04 family tree per SOG → L3-05 → ASTRAL-Pro
  └─ Extract the strict single-copy subset for the confirmed analysis-unit set
       → matched CDS → L3-01 CDS locus alignment → L3-02 evaluation → L3-04 tree per locus → L3-05 → ASTRAL-IV / wASTRAL
```

| Branch | Sequence/tip representation | Species-tree destination |
|---|---|---|
| Copy-preserving SOG families | Unique gene IDs; retain every accepted copy and an explicit gene-to-analysis-unit map | ASTRAL-Pro; current L4 multi-copy destination is Pro3 |
| Strict single-copy SOG subset | Exactly one gene per named analysis unit; validate a bijective within-locus gene/unit map before any tip relabeling | ASTRAL-IV; also wASTRAL when branch lengths/support satisfy the selected weighting mode |

SOG does not imply single-copy. Do not choose one arbitrary copy, collapse
distinct gene tips to duplicate species labels within a family, or concatenate
unaligned families to manufacture a single-copy input. A copy-preserving dataset
may contain some single-copy families; retaining them does not invalidate the
ASTRAL-Pro branch. Keep distinct dataset IDs, evaluation decisions, alignments,
gene trees and species-tree outputs; do not pool both datasets' gene trees.

Preserve source SOG IDs and maps through filtering/alignment/tree inference.
Before ASTRAL-Pro execution, validate that the chosen input adapter conveys the
gene-to-analysis-unit map correctly; unique `sample|gene` strings alone do not
prove correct species grouping. For single-copy trees, verify one tip per
represented analysis unit. Do not fabricate missing wASTRAL weights. Existing
L4 gene-tree sufficiency checks still apply; no threshold relaxation or automatic
route substitution is authorized by this branch decision.

Both CDS export branches and their sequence/tip maps are implemented; this is
not end-to-end acceptance. L3-01 now supplies protein-guided CDS alignment after
length prefiltering, with MAFFT L-INS-i by default. L3-02, its evaluated tree
adapter and the ASTRAL-Pro gene/species-map adapter still require work.
The current L3-04 wrapper is nucleotide-only. Missing CDS must be resolved upstream;
do not bypass the confirmed CDS route by offering protein trees as an automatic
alternative, or send raw proteins/SOG memberships directly to tree inference.

Protein preparation is integrated into the OrthoFinder and WGDI entries. Use the
OrthoFinder entry's prepared representatives and mappings directly; the WGDI
normalizer verifies their IDs, sequences and coordinates. No separate protein
cleanup step is required. Invalid selected representatives stop for upstream
resolution rather than being implicitly excluded or replaced by another isoform.

All compute requires an allocation (reviewed tiny tests may use `--allow-local`).
Use generic [staging](node-local-jobs.md), staging each referenced FASTA/coordinate
file and declaring TSV/JSON configurations for path relocation. Matching resumes
verify input/tool/code/config and stage hashes; changed runs need new outputs.
Failed partial directories/logs are preserved; signals terminate tool groups.
No script assumes a server hostname or fixed scratch root.

## Sources

- [WGDI 0.75 official guide](https://wgdi.readthedocs.io/en/latest/index.html),
  [formats](https://wgdi.readthedocs.io/en/latest/usage.html),
  [collinearity](https://wgdi.readthedocs.io/en/latest/collinearity.html),
  [Ks](https://wgdi.readthedocs.io/en/latest/ks.html).
- [SOI toolkit and command contracts](https://github.com/zhangrengang/SOI),
  [SOI paper](https://doi.org/10.1093/nar/gkaf320).
- User-supplied article text, read 2026-12-06, originally linked at
  https://mp.weixin.qq.com/s/B4u9Yexal7TUP1E2xmtBsQ . Its repeated second plotting
  example does not itself add an orthology-input argument; the implementation
  above makes that input explicit. Article installation commands are reference
  content, not authorization to modify a user's environment.
