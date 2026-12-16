# L3-03 Concatenation inference

Enter this branch after [sequence evaluation](pipeline-execution.md), without first running L3-04, L3-05 or ASTRAL. For [site-based inference](snp-routing.md), generate and review the matrix, then hand it to L4-02 CASTER or SVDquartets, skipping concatenation model selection and inference. Concatenation combines signal under a shared topology. With gene-tree discordance, high support cannot exclude effects such as incomplete lineage sorting. Two-step tree-count criteria are dataset-specific and require confirmation.

## Before generating the matrix

Follow [analysis confirmation](analysis-confirmation.md) to ask about and verify the following.

1. Confirm species/sample assignments, with each sample representing a comparable taxonomic unit. Allow at most one orthologous sequence per unit per locus. Retain multicopy HOG/SOG in the [family-tree route](gene-trees.md), unless upstream processing has explicitly defined and reevaluated a single-copy set. Separate nuclear and organellar data.
2. Confirm one dataset, sample scope and ordered locus manifest. Gene/reference-mapping input uses L3-02 filtered results and recomputed statistics. WGA uses one selected scheme and filter group. Show coordinate conflicts and ask the user to select nonoverlapping windows before proceeding.
3. Confirm N-padding to locus width for absent samples or complete sample coverage. If a sample has no definite base anywhere in the matrix, review sample/locus selection without dropping it independently.
4. Confirm no partitioning, locus partitioning, codon positions across genes or combined locus/codon partitioning. The last two require protein-guided CDS. Explain per-window partition and merging costs for many windows. Confirm storage, threads, time limits and working directories.

## Select partitions and substitution models separately

Show total matrix length, sample coverage, N-padding counts and initial partition boundaries. Ask for the target engine and model selector. Confirm the matrix and selection parameters before this separate stage. Confirm partition merging, candidates, rate heterogeneity, BIC/AIC/AICc and resources. Unpartitioned input uses one whole-matrix model.

| Tool | Suitable needs | Supported downstream engines |
|---|---|---|
| [ModelFinder](https://iqtree.github.io/doc/Command-Reference) | Original-partition model selection or merging search | IQ-TREE 3, RAxML-NG 2, MrBayes |
| [MOOSE](https://github.com/amkozlov/raxml-ng/releases) | Fixed partitions with native RAxML-NG model modifiers | RAxML-NG 2 |
| [ModelTest-NG](https://github.com/ddarriba/modeltest/wiki/Command-line) | Fixed partitions or whole-matrix selection under a specified information criterion | IQ-TREE 3, RAxML-NG 2, MrBayes |
| [PartitionFinder 2](https://www.robertlanfear.com/partitionfinder/tutorial/) | Merging search using greedy or restricted rcluster | IQ-TREE 3, RAxML-NG 2, MrBayes |

Show original members, coordinates and best models for every final partition. Merging changes which columns share a model without changing sequence order. Changes to the matrix or candidate set require new model selection. Search trees at this stage serve model fitting only.

## Choose inference after confirming models

- ML offers IQ-TREE 3 UFBoot, recommending 1,000 replicates, or RAxML-NG 2 standard Felsenstein bootstrap with separately confirmed replicates. Both read reviewed partitions/models and reestimate continuous parameters and trees. Stage three cannot launch a new model search.
- Bayesian inference uses [MrBayes 3.2](https://nbisweden.github.io/MrBayes/manual.html). Confirm acceptance of information-criterion model preselection, unequal-frequency treatment, partition relative rates and other priors. Confirm independent runs, chains, temperature, generations, sampling/diagnosis intervals, burn-in and both seeds. This route conditions on selected model structure without Bayesian substitution-model averaging.
- Confirm versions, absolute paths and resources separately. Report ML bootstrap percentages and posterior probabilities separately. For MrBayes, inspect traces from each run, split-frequency differences, ESS and PSRF. Explain missing or anomalous diagnostics. Completion alone does not establish convergence. Obtain confirmation before extending or changing runs.

[Templates, configurations and outputs](pipeline-L3-03-concatenation.md).
