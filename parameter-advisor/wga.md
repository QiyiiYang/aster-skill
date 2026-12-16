# Whole-genome alignment parameter advice

Read only sections relevant to current input. Explain effects and tradeoffs. For actual tasks, check the installed version, help and configuration, distinguish software defaults, interface limits, trial values and proposals, and obtain confirmation of unresolved choices. Parameter discussion does not authorize execution.
Return to [intake](../tool-selector/references/data-routes.md#wga-intake), [conceptual FAQ](../tool-selector/references/comparison-guide.md#wga-faq) or [execution](../references/wga-workflow.md).

## Mask and guide

**Confirm comparison units first.** Each genome label represents a defined assembly, haplotype or subgenome. Resolve redundant haplotigs, allopolyploid copy assignments and sample mapping. Per-block row selection cannot choose biological representation for the user.

| Choice | Advice and effects |
|---|---|
| Repeat library and soft masking | Suitable soft-masked assemblies can start at align. Otherwise specify libraries per sample and confirm shared scope. For de novo libraries select repeat-library and confirm RepeatModeler options. Hard masking with N loses bases that case conversion cannot restore. |
| RepeatMasker | Confirm `engine`, low-complexity handling and extra parameters. The template uses `-lib -xsmall -gff`, adding `-nolow` for `low_complexity=false`. Check IDs, order, case-insensitive base identity and newly lowercase fraction. Investigate anomalous libraries or species matches. |
| Search concurrency | `parallel_searches` maps to `-pa`. Budget `threads_per_search` for the actual engine, with the product within allocated CPUs. The latter is a resource estimate, not an engine thread argument. |
| Guide tree | One-line rooted Newick with one-to-one genome labels and finite nonnegative substitutions-per-site lengths on every edge. Root length is optional. Topology-only trees, time trees and SNP-only scales need review. WASTER first uses [fixed-topology length estimation](../references/waster-branch-lengths.md), followed by rooting and scale confirmation. |

[Guide preparation](../references/wga-guide-tree.md) checks the existing root or specified outgroup. For rerooting, the user selects the outgroup-side edge fraction while sample-to-sample distances remain unchanged. Apply scaling once at Cactus execution. ROAST consumes binary topology without requiring lengths.

## Progressive Cactus

Cactus progressively aligns and reconstructs ancestors from the guide tree. Guide, preprocessing and export reference affect different stages. The reference is selected at export in this route. Pairwise alignment among polytomy children adds cost, but do not resolve relationships solely for speed. See [Progressive Cactus 4.0.0](https://github.com/ComparativeGenomicsToolkit/cactus/blob/v4.0.0/doc/progressive.md) and [Armstrong et al., 2020](https://www.nature.com/articles/s41586-020-2871-y).

- `branch_scale` maps to positive `--branchScale`. Version 4.0.0 defaults to 1.0, a proposed baseline for a trusted scale. Larger values tune sensitivity for greater divergence and affect ancestor reconstruction. Investigate systematically short lengths before proposing comparisons. Do not derive a multiplier from crown age alone. See [implementation](https://github.com/ComparativeGenomicsToolkit/cactus/blob/v4.0.0/src/cactus/progressive/cactus_progressive.py).
- `cactus_config=null` explicitly selects installed defaults. Version 4.0.0 documents Red preprocessing, which may mask again after RepeatMasker. Verify XML support for requested changes and record version and checksum. Current JSON accepts no arbitrary `maskMode` or `redOpts` fields.
- The template uses `single_machine` with local binaries inside one node allocation. Pass CPU limits to `--maxCores` and `--consCores`, and set memory, disk and timeout. Record pilot peak memory, scratch, runtime, coverage and unusually long gaps. HAL structural and tip validation does not establish alignment quality.

## HAL export

Propose a contiguous, well-covered, representative reference with trusted coordinates and explain reference bias. For deep divergence, rearrangements or abundant reference-specific regions, propose another reference for comparison. Compare homologous aligned regions instead of intersecting coordinate numbers across references.

| Skill field | Tool option | Effects and choices |
|---|---|---|
| `reference`, `reference_sequences` | `--refGenome`, `--refSequence` | Define reference and chromosomes, explicitly resolving autosomes, sex chromosomes and unplaced scaffolds. Regions absent from the reference may be underrepresented. |
| `samples` | `--targetGenomes` | Use the complete confirmed list, including reference. A block's present rows do not define all species. |
| `no_ancestors` | `--noAncestors` | Current entry requires true and an extant reference. Original HAL retains ancestors. |
| `only_orthologs` | `--onlyOrthologs` | Restricts the reference projection but can retain co-orthologs and does not guarantee all-species one-to-one relationships. |
| `no_dupes` | `--noDupes` | Ignores paralog edges during HAL traversal, potentially reducing ambiguity and coverage. It does not audit coordinate reuse across blocks. |
| `interface` | Entry capability | Check both hal2maf and cactus-hal2maf. Use native when both support required options. If only the underlying tool supports noDupes, confirm isolated_no_dupes, source path and SHA256. Create an adapter only inside the task directory. Never silently disable the option. |
| `index`, `coverage` | `--index`, `--coverage` | Generate .tai and .cov.tsv. Propose indexes for interval queries and coverage tables for reference/export comparisons. They describe the exported original only. Never reuse an old index after filtering. |

**Propose settings for the objective.** For a single-copy species tree, propose `only_orthologs=true` and `no_dupes=true` with their coverage and interface consequences. A confirmed no_dupes-only comparison can assess lost homologous signal within the same reference scope. Compare taxon ACGT, missingness, coordinate reuse and overlapping coverage. Retain HAL and use a suitable family route for copy-history questions.

**Output processing.** The template fixes `--outType norm single` and produces both. norm uses taffy normalization and attempts adjacent-block merging. Version 4.0.0 single additionally uses taffy `-d` and `mafDuplicateFilter -k` to protect the first reference row and choose rows per block. Boundaries can differ. Only `alignment.single.maf.gz` enters current audit. Upstream raw, single-ref, consensus, merge lengths, gaps and shared-row options are not exposed in current JSON. See [exporter 4.0.0](https://github.com/ComparativeGenomicsToolkit/cactus/blob/v4.0.0/src/cactus/maf/cactus_hal2maf.py) and [HAL options](https://github.com/ComparativeGenomicsToolkit/hal/blob/master/maf/impl/hal2maf.cpp).

**Resources and chunks.** `chunk_size` targets reference bases per export task, with a 4.0.0 default of 100000. Smaller chunks reduce task burden while adding overhead and boundaries and can change normalized blocks. Fix the exported input when comparing filters. Current execution uses one batch. Positive `parallel_hal2maf` and `parallel_taf` each stay within allocated CPUs. For memory pressure, propose reduced concurrency before changing chunks or memory.

## MafFilter AlnFilter2

Bio++ MafFilter 1.3.1 is supported with `relative=no`. Map JSON using the table and check every `rows-*.stdout`. The newer [manual](https://jydu.github.io/maffilter/maffilter.html) uses different example spelling. Exit status alone does not prove parameter application.

| JSON | 1.3.1 BppO | Effect |
|---|---|---|
| `window_size` | `window.size` | Alignment columns within each block. Larger windows join more distant events but bypass more short blocks. Strictness need not change monotonically. |
| `window_step` | `window.step` | Columns advanced per step. Smaller values increase scan density and cost. Larger values can skip local errors. |
| `max_gap` | `max.gap` | Allowed gap/unknown rows per column, exceeded strictly before flagging. Absolute counts have different meanings across block row counts. |
| `max_pos` | `max.pos` | Allowed excessive gap-pattern events per window. Exceeding removes the whole window, merging overlapping deletions. |
| `missing_as_gap` | `missing_as_gap=no` | Only false is supported. Absent samples do not become rows. Gaps and N in present rows still count. |

The four integers must be positive, with step and event limit no greater than width. If `max_pos >= window_size` or present rows do not exceed `max_gap`, the relevant limit cannot be exceeded. Adjacent excessive columns with identical affected rows count once. A changed row set or normal intervening column can start another event. This is not a count of biological indels. See [Bio++ 2.4.1](https://github.com/BioPP/bpp-seq-omics/blob/v2.4.1/src/Bpp/Seq/Io/Maf/AlignmentFilterMafIterator.cpp).

### Choosing a pilot

The following are comparison proposals. Fix input, reference scope and samples, include long/short blocks and varying coverage/repeats, and preserve an unfiltered baseline. Confirm scope, outputs and budget before trials, then ask whether to expand.

| Plan | Width / step / max_gap / max_pos | Question |
|---|---|---|
| Audit only | No filter settings | Resolve coordinate reuse or reference bias first |
| More permissive candidate | 10 / 1 / 1 / 2 | Allow two events and assess excessive deletion |
| Previously piloted candidate | 10 / 1 / 1 / 1 | Five-species interface test, deletion starts at the second event |
| More sensitive candidate | 15 / 1 / 1 / 1 | Test more distant event combinations and separately report increased short-block bypass |

With fixed width, step and input, reducing allowed gap rows or events increases filtering. For many species, inspect present rows and missingness before changing absolute limits. Do not directly transfer five-species thresholds. Overall retention can conceal concentrated loss in a taxon.

### Decision report

- Report total input, scanned, short-block bypass, removed and retained columns. Retention uses retained/input and scanned deletion uses removed/scanned. Mark zero-denominator values undefined. Scanned columns count blocks reaching width. Bio++ 2.4.1 may skip the last possible terminal window.
- Compare each sample's ACGT, N, gap, IUPAC and reused coordinates, especially concentrated outgroup or taxon losses. Separately count columns with ACGT in at least four species. Four rows, coverage summaries and PI counts cannot substitute for species counts.
- When stronger filtering adds loss without evidence of improved alignment, recommend a more permissive candidate or audit baseline. Never choose parameters for preferred topology. Coordinate reuse, wrong native parameter echoes or interval nonconservation require investigation.
- CASTER-site does not require every species in every block. Window trees separately confirm physical windows, per-sample effective length, occupancy, minimum species and information. Both routes require final acceptance.

## Reference physical windows

Review [window and filtering parameters](../references/wga-windows.md). These are discussion options requiring user confirmation.

- Compare nonoverlapping 1, 2, 5, 10 or 20 kb windows when appropriate. Short windows increase local resolution with low-information risk. Long windows may span different histories. Spacing reduces adjacency without guaranteeing independence.
- A best-subwindow example searches the first 2 kb of each 10 kb interval for the highest-coverage 1 kb. Compare fixed windows for coverage bias. Discuss left anchoring of reference gaps with right fallback at the start. Do not assign dual anchors across physical gaps.
- Discuss minimum per-sequence ACGT, missingness ≥50% and length below half the present-sample median. Conditions can be combined or disabled. Do not automatically inherit the ordinary-locus 200/300 bp rule.
- Column occupancy uses samples remaining after row removal. Whole-window occupancy uses original species count. The hard minimum of four species can be raised. Report zero PI or absent pairwise overlap and propose comparisons excluding those windows. Pairwise statistics have quadratic cost and require confirmation. Enable only as configured.
- Report each combination's pass fraction and passing-window medians for user selection. Explain systematic sample loss or poor coverage without lowering criteria automatically.

## ROADIES

For [sampled species-tree inference](../references/roadies.md), confirm parameters separately. These [official configuration](https://github.com/TurakhiaLab/ROADIES/blob/main/config/config.yaml) examples are for discussion.

| Setting | Review |
|---|---|
| LENGTH 500, GENE_COUNT 250 | Fragment length and initial samples across assemblies. Short fragments can lack information, while long fragments risk recombination and missingness. Pilot hit distributions and actual tree counts. |
| UPPER_CASE 0.90 | Uppercase fraction affects eligible sampling regions. Inconsistent masking can bias sampling. |
| COVERAGE 85, CONTINUITY 85, IDENTITY 65 | LASTZ percentages. Deep mode also requires review of IDENTITY_DEEP 40 and HOXD55.q. Lower limits require checks for false matches and copy burden. |
| MAX_DUP 10, STEPS 1 | Confirm retained-copy cap per genome and search step. Do not automatically retain only the best hit. |
| FILTERFRAGMENTS 0.50, MASKSITES 0.02 | Verify version-specific PASTA filtering/masking. Do not transplant L3-02 missingness rules. |
| SUPPORT_THRESHOLD 0.95 | Iteration measures the supported-internal-branch fraction and reports its stopping reason. It does not collapse gene trees or equal UFBoot. |
| NUM_INSTANCES 4 | Plan concurrency within total CPUs with at least one CPU per instance. Estimate later-round storage for iteration. |

See [native parameters and outputs](https://turakhia.ucsd.edu/ROADIES/usage/). There is no universal optimal setting, and taxon age does not automatically select deep mode.
