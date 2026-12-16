# Upstream settings

Use the [source and confirmation rules](README.md). Read only the selected row. Confirm dataset identity, output location and execution limits for the current stage.

## L1

| Module | Project policy and unresolved choices | Evidence for review |
|---|---|---|
| L1-01 | For [WASTER](../references/waster-workflow.md), ask about reference genomes and relationship priors. Confirm database representatives, coverage treatment and the backbone/query split. Use existing contamination reports. Confirm the [fixed-topology length](../references/waster-branch-lengths.md) engine, version, model, ascertainment treatment and seed. | Report sample and reference tips, available QC evidence, database representation and final topology checks. Apply the separate [RAD scope](../references/rad-seq.md). |
| L1-02 | Confirm RNA read layout, adapter evidence, quality and retained length settings, heap and threads. | Compare paired record counts, retained bases and sample IDs. Separate quality statistics from evidence of contamination. |
| L1-03 | Confirm WGS or capture input, adapter handling, minimum length, quality rules and concurrency. | Review input and output counts per sample and outliers before changing thresholds. |

## L2

| Module | Project policy and unresolved choices | Evidence for review |
|---|---|---|
| L2-01 | Confirm the RNA assembly entry, library orientation, resources, genetic code eligibility and the intended references. Follow the [RNA handoff](../references/rna-orthofinder-handoff.md). | Check representative IDs, corresponding CDS and protein evidence. Detailed whole-genome assembly remains outside scope. |
| L2-02 | Confirm [target type](../tool-selector/references/data-routes.md#target-recovery), exact user-specified reference set, backend, preset and intended products. | Compare recovery, missing samples and copy counts on the same targets. Never substitute a reference panel. |
| L2-03 | Confirm lineage release, actual input mode, backend, data availability and whether assessment or marker extraction is needed. | Record completeness categories and marker overlap. Preserve the full protein set for the RNA handoff. |
| L2-04 | Confirm input state, reference build, [copy evidence and mapping choices](../references/mapping-intake.md), quality and depth rules, and window geometry. | Check callable invariant and multiallelic retention and sample-specific masking. Report missingness separately. |
| L2-05 | Confirm annotation or RNA entry, species units, tree source and copy representation. If selected, compare [WGDI/SOI candidates](../references/synteny-orthology.md#parameter-gradients-and-user-selected-continuation) under a fixed budget. | Report membership stability, coverage and copy composition. Wait for explicit selection before continuation. |

**EN — Which comparison should continue?** The strongest candidate for [goal] is [candidate] because [evidence]. Its main limitation is [limitation]. Which candidate should continue?

**中文 — 选择哪个方案继续？** 针对[目标]，根据[证据]推荐[候选方案]。主要限制是[限制]。请选择进入后续分析的方案。
