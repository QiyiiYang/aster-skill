# Downstream analyses

L5 separates discordance description from discordance attribution. Run each method as an independent, confirmed analysis. TAPER cleaning runs in L3-02.

## L5 analysis modules

| Module | Scope | Status |
|---|---|---|
| [L5-01 Discordance](pipeline-L5-01-discordance.md) | Describe overall discordance across genes, sites, windows and genomic regions | Scripts available |
| [L5-02 Discordance Attribution](pipeline-L5-02-discordance-attribution.md) | Evaluate ILS, introgression and gene-tree estimation error, including overlapping explanations | Scripts available |

Read the [configuration and output contract](l5-analysis.md) and [environment guide](environment.md#l5-environment). Confirm the analysis design first. WASTER enters L5-02 directly. Real-data acceptance remains open.

## L5 discordance tool candidates

| Evidence and location | Candidate | Role and limit |
|---|---|---|
| Gene trees, no physical positions | [PhyParts](https://github.com/mossmatters/phyparts), IQ-TREE gCF/gDF | Summarize gene-tree concordance and conflict against an eligible reference tree. Descriptive only. |
| Sequence alignments/site-patterns, no physical positions | [Dstar](../knowledge-base/ASTER-doc-Dstar.md), Quartet Sampling, IQ-TREE sCF | Dstar reports global quartet asymmetry with an optional block-based contrast Z-score; sCF and Quartet Sampling describe branch-level support, alternatives and informativeness. None alone assigns a cause. |
| ASTRAL-annotated tree | [Phytop](https://github.com/zhangrengang/phytop) | Visualize q1/q2/q3 and report exploratory ILS/IH indices. Use as an L5-01 conflict summary, not proof of causation. Input requires relevant ASTRAL quartet annotations, produced with supported output options such as C++ `-u 2`. |
| Positioned gene/window trees | [Twisst](https://github.com/simonhmartin/twisst) | Summarize topology weights across genomic windows. Describes positional changes, not a causal diagnosis. |
| Positioned gene/window trees plus MSC null | [PHLAG](https://github.com/bo1929/phlag) | Requires a species tree, focal branch labels and gene trees ordered by genomic position. Flags regions deviating from an MSC null. This is a model-deviation screen and cannot distinguish introgression from gene-tree estimation error or other violations. Results can inform both L5-01 localization and L5-02 follow-up. |
| Positioned alignment/WGA | CASTER sliding-window scores | Summarize local site-pattern support. The scores do not identify a biological cause. |
| Any tree set | [DensiTree](https://github.com/rbouckaert/DensiTree) | Optional visualization of topology and branch-length variation in a tree set. Not a discordance statistic or quantitative cause test. |

The setup wizard registers software checks for these candidates. Check the input contract and runtime before execution. Phytop's ILS/IH indices are descriptive and preliminary. L5-02 should assess candidate explanations using the matching evidence and model tests. It should preserve inconclusive or overlapping explanations.

Before a concrete analysis, follow the [Skill-wide user-confirmation rule](analysis-confirmation.md).
Confirm all task-required information/choices and the proposed parameter/resource
plan with the user first. Defaults, examples and discovered file values are not
confirmation. Reuse explicit confirmations that still apply; wait on unresolved
required items instead of deciding for the user.

## Discordance species-tree sources

For L5, classify a species-tree reference by the method that inferred its topology. These three upstream sources are candidates for review.

| Source | Species-tree candidates |
|---|---|
| L1-01 | WASTER, including fixed-topology branch-length estimates. Its direct L5-02 route does not use the general L5-01 summaries. |
| L4-01 | ASTRAL-IV, wASTRAL or ASTRAL-Pro3, including supported precision variants |
| L4-02 | CASTER-site, CASTER-pair or SVDquartets |

ROADIES trees may serve as guide/reference trees within WGA construction. They are not inputs or reference trees for subsequent L5 discordance analysis.

Exclude ML and Bayesian trees inferred by concatenation, including externally supplied copies. Concatenation assumes one shared topology and does not represent gene-tree discordance. Exclude the internal OrthoFinder species tree. Keep L3-03 matrix preparation and standalone inference available. A reviewed matrix may feed L4-02. OrthoFinder-derived loci may feed L4-01 after gene-tree inference and review. Fixed-topology length fitting leaves the originating topology class unchanged.

For supplied trees, establish provenance before classification. If the method is unclear, ask the user. Do not infer eligibility from a filename or format. Confirm companion data, units and discordance questions separately. A candidate tree alone cannot establish ILS.
**Routes to**: [data-routes.md](../tool-selector/references/data-routes.md)

## WASTER direct route to L5-02

WASTER supplies a species-tree topology and a matching site-pattern/SNP FASTA, rather than a collection of independently inferred gene trees with genomic coordinates. For this route, skip the general L5-01 discordance-description stage and proceed to L5-02 branch/quartet tests with **Dstar or Dstar-branch**. The rationale is that the route does not depend on orthology assignment or per-locus gene-tree estimation, so those two error sources are not part of this evidence path. This does not remove uncertainty from sampling, contamination, SNP ascertainment, linkage, model assumptions or missing taxa.

Use Dstar when the user has selected a four-taxon/group comparison and a site-pattern summary at the intended scale. Use Dstar-branch when the question is branch-directed and the input is the matching alignment plus a rooted WASTER tree. Dstar-branch requires a species tree rooted with one outgroup; provide a sample-to-species map when FASTA record labels are individuals rather than species. Neither route provides physical sliding-window localization for WASTER data. Do not describe site-count chunks as chromosome-position windows.

Dstar statistics can test for asymmetry in patterns expected to be symmetric under a simple ILS-only model, and can provide evidence consistent with gene flow/hybridization. They do not prove introgression, and a non-significant result does not establish ILS as the cause. Interpret against the stated quartet/tree, outgroup, sampling and ascertainment assumptions, and report unresolved alternatives. Because WASTER matrices can contain only discovered/variable sites, verify that the installed Dstar executable supports the actual SNP-only representation and document ascertainment handling before analysis. Confirm the selected Dstar mode, focal branch/taxa, outgroup, mapping, SNP treatment, software version and resource settings with the user.

The Dstar adapters accept user-reviewed FASTA inputs. SNP ascertainment and interpretation require dataset-specific review. Follow the same input/plan/recording discipline as the D-branch workflow; do not infer approval to run from tool availability.

## Dstar_BPP candidate workflow

For eligible sequence/site-pattern evidence, use **Dstar** as the heuristic global screen and **BPP/MSci** for model-based attribution. Call this adapted route **Dstar_BPP** to distinguish it from the published D-BPP workflow, whose screen uses the conventional D-statistic. This skill does not invoke Dsuite or HyDe as native analysis routes. The adaptation preserves the D-BPP screening→Bayesian model-testing logic while replacing its screening statistic with Dstar.

1. Confirm the candidate bifurcating species tree, outgroup, taxon/species mapping, alignment or SNP representation, substitution assumptions, missing-data policy and Dstar significance procedure. Construct a user-reviewed quartet set from the biological hypotheses, run Dstar for those quartets and record its statistic and any applicable Z-score, uncertainty procedure and multiplicity correction.
2. Rank supported candidate triples and have the user review them. A significant Dstar result nominates hypotheses. It does not determine donor, direction, ghost-lineage placement or cause by itself.
3. For each reviewed candidate, build BPP MSci alternatives including both sampled-lineage directions and biologically applicable ghost-lineage placements. Compare marginal likelihoods/Bayes factors under user-reviewed priors and control files.
4. Iteratively retain supported reticulations, re-evaluate cumulative models, mark triples explained by the current network, and continue with unexplained candidates. Inspect MCMC convergence and compare plausible candidate species trees independently.

Do not treat a Dstar Z-score as a BPP Bayes factor. Quartet tests can represent the candidate taxon relationships considered by conventional trio or hybrid-triple screens. Dstar-branch is the branch-level functional counterpart to f-branch in this route, with branch-directed D* summaries. Preserve the statistic identity in reports because f-branch aggregates f4-ratio values, while Dstar-branch reports D* with ABBA/BABA/BBAA pattern counts. Use Dstar-branch for branch-focused screening and BPP/MSCi for explicit direction/ghost-event alternatives. The reviewed physical-block bootstrap uses the corrected ABBA minus BABA contrast per valid site divided by its bootstrap standard deviation. Keep the statistic and its denominator explicit. Do not assume D* divided by its own standard error or apply physical blocks to unordered SNPs. The adapter runs one reviewed model comparison at a time. Network revision, convergence review and acceptance remain manual.

## Supplementary methods and historical candidates

| Tool | Use | Conditions |
|------|------|------|
| **Dstar / Dstar-branch** | Quartet/site-pattern or branch-directed evidence relevant to introgression/hybridization; WASTER goes directly to L5-02 | Confirm compatible input representation and explicit quartet/branch question |
| **TAPER** | Alignment error correction | Run BEFORE downstream tools (CASTER, ASTRAL) |

## Commands

### Dstar and Dstar-branch

```bash
# See knowledge-base/ASTER-doc-Dstar.md for the verified interface.
# Confirm rooted tree, quartet/branch, mapping and SNP ascertainment first.
```

## Notes

- Ghost lineages can produce site-pattern asymmetries that need explicit alternative-model evaluation.
- Choose alignment cleaning in L3-02 before tree inference.
