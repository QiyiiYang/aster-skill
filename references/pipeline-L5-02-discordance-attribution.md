# L5-02 Discordance Attribution

This module evaluates whether observed discordance is compatible with incomplete lineage sorting (ILS), introgression, gene-tree estimation error or multiple explanations. It must report unresolved or overlapping causes.

Use an eligible, provenance-checked species-tree reference from the [source contract](downstream.md#discordance-species-tree-sources). Exclude concatenation-inferred species trees and the internal OrthoFinder species tree.

## Candidate evidence

- Under gene-tree MSC summaries, MSCquartets tests quartet-count patterns against MSC expectations. Treat Phytop's q1/q2/q3 frequencies and ILS/IH indices as exploratory summaries from L5-01, not as a causal conclusion. Follow up with tests appropriate to the proposed biological model.
- For sequences, use Dstar for user-reviewed global quartet/site-pattern hypotheses and Dstar-branch for branch-directed summaries. Continue supported candidate events to BPP/MSCi model comparisons. Do not run Dsuite or HyDe as native analysis steps in this skill.
- With physical positions, evaluate whether conflicting signal clusters in windows or regions. Compare positional observations with the expected linkage and recombination context.
- PHLAG flags positional departures from an MSC null. Use those regions to prioritize follow-up analyses. PHLAG alone cannot distinguish introgression from gene-tree error or other model violations.
- To assess gene-tree estimation error, inspect per-locus alignments, support, taxon occupancy, model fit, orthology and sensitivity to estimation choices. A weak or discordant tree alone cannot establish estimation error.

## Dstar_BPP sequence route

For global sequence/site-pattern evidence without physical-window localization, Dstar supplies the heuristic screen. The **Dstar_BPP** route then tests reviewed candidate events with BPP/MSCi. This adapts the published D-BPP screening→Bayesian testing structure and replaces its conventional D-statistic screen with Dstar. Dsuite and HyDe are not used as native workflow steps.

1. Convert the user-confirmed biological hypothesis into a rooted quartet using the reviewed candidate species tree, focal taxa/branch and outgroup. Run Dstar and preserve the statistic, Z-score, model assumptions and exact uncertainty/resampling and multiple-testing procedures. Dsuite-like all-trio or HyDe-like hybrid-triple questions are represented as candidate Dstar quartets. Dstar-branch supplies the branch-level functional counterpart to f-branch. Its reported D* and site-pattern counts are distinct from f-branch's f4-ratio aggregate, and it does not estimate a HyDe hybrid proportion.
2. User-reviewed candidate triples define BPP MSci alternatives, including sampled-lineage inflow/outflow and suitable ghost-lineage hypotheses.
3. Compare marginal likelihoods or Bayes factors with reviewed priors and control files, assess chain convergence, and iteratively update a cumulative network. Reassess prior reticulations and avoid retesting triples already explained by the supported network.
4. Run each plausible candidate species tree as an independent analysis. Report model dependence and unresolved alternatives.

Dstar significance is a screening result, not a BPP posterior or Bayes factor. A significant asymmetry does not identify direction, donor or ghost placement by itself. The inspected bootstrap example uses a corrected pattern contrast per valid site. Confirm its applicability and resampling unit independently for each dataset. Review candidate selection before a separate BPP run.

No single statistic distinguishes all causes. Heterogeneous co-occurring processes can be confounded by gene flow, recombination, missing taxa, paralogy, linkage and model misspecification. Confirm the biological question, evidence class, candidate tests, assumptions, thresholds and reporting choices. The [environment catalog](environment.md#l5-environment) covers tool checks. Real-data acceptance remains open.

## WASTER direct evidence route

WASTER does not provide the physical sliding-window visualization used by some L5-01 methods. For a WASTER topology and its matching SNP/site-pattern FASTA, bypass L5-01 and assess branch/quartet evidence here with **Dstar or Dstar-branch**, following the same input-planning and provenance discipline as D-branch.

- **Dstar** is for a user-defined four-taxon/group site-pattern comparison at a stated scale.
- **Dstar-branch** is for branch-directed summaries using the matching FASTA alignment and a rooted species tree with one outgroup. Supply sample-to-species mapping when labels do not already identify species.
- Neither method localizes a signal to physical genomic windows in this WASTER route. Dstar's site/window aggregation must not be presented as chromosome-coordinate sliding-window visualization.
- A pattern asymmetry can be evidence consistent with introgression/hybridization relative to a simple ILS-only expectation. It does not prove a cause. A null result does not prove ILS.
- Before using WASTER's variant-only matrix, verify that the installed executable supports that representation and record how SNP ascertainment is handled. Confirm the executable/mode, taxa or focal branch, rooted tree/outgroup, mapping, site treatment and resources with the user.

Verify versions and input compatibility on the execution host before running a user-approved analysis.

## Execution

Use the [L5 configuration and output contract](l5-analysis.md). Run one confirmed method per output directory.

```bash
"$PYTHON_BIN" "$ASTER_SKILL_ROOT/pipeline-templates/L5-02-discordance-attribution/attribution.py" --config plan.json --output-dir results --validate-only
```

After checking the plan, omit `--validate-only` within a scheduler allocation. The corresponding `run_attribution.sh` template binds PYTHON_BIN, CONFIG_FILE and OUTPUT_DIR.
