# Gene trees, window trees and family trees

Confirm whether the user wants per-locus ML inference or the existing CASTER multiple-start protocol. Follow [analysis confirmation](analysis-confirmation.md) for inputs, copy state, mappings, selector, criterion, engine, seed and resources. Explanatory comparisons do not require analysis intake. See [L3-04](pipeline-L3-04-gene-trees.md) for fields and examples.

| route | selector | engine | Applicable use |
|---|---|---|---|
| traditional | modelfinder | iqtree3 | IQ-TREE 3 ModelFinder selection followed by ML inference |
| traditional | moose | raxml-ng | RAxML-NG 2 native MOOSE selection and ML inference |
| traditional | modeltest-ng | iqtree3 | External per-locus ModelTest-NG selection with IQ-TREE 3 search |
| traditional | modeltest-ng | raxml-ng | External per-locus ModelTest-NG selection with RAxML-NG 2 search |
| caster_multi | modeltest-ng | raxml-ng | Match traditional per-locus search counts, also requiring caster-site and iqtree3 |

## Recommendations

- With IQ-TREE 3 selected, recommend ModelFinder first. With RAxML-NG 2 selected, recommend MOOSE first. ModelTest-NG can standardize selection for engine comparisons, checking frequencies, rate heterogeneity and fitted models. Candidate sets and heuristics differ, so the same criterion may select different models. Compare time, models and trees on a small shared subset before expansion. Do not select for the user solely by speed or window count.
- Traditional routes select models per locus. The user explicitly selects BIC, AIC or AICc as `criterion`. BIC is a starting point when parsimony is prioritized. Discuss AICc and sample-size definitions for short alignments. Stop and report unestimable or incompatible models. Model selection does not estimate support. Every route binds IQ-TREE 3 for support.
- For CASTER multiple starts, use the original alignment plus N−1 column-resampled matrices with replacement per locus. Generate N initial CASTER topologies, combine them as guides and generate N guided starts. ModelTest-NG selects a model on the original alignment using BIC. All N RAxML-NG searches use the original alignment. Select the highest final lnL. Preserve `--brlen scaled --force` for this route and review every search warning. Count start-generating resampling separately from UFBoot.
- Parse ModelTest-NG recommendations for the target engine. Pass validated model strings without executing report commands. Interpret fitted parameters using the winning search's bestModel and matching log. +FU requires log evidence for frequency estimation. ML frequencies map to IQ-TREE +FO, empirical to +F and equal to +FQ. Support estimation refits parameters under the model structure. Arbitrary cross-engine ModelFinder/MOOSE model conversion is unimplemented.

## Starting-tree counts

- Traditional RAxML-NG 2 `starts=auto` uses native adaptive search. Count completed ML searches in each locus log and cross-check declared counts and numbering. IQ-TREE 3 initial parsimony candidates, NNI-optimized candidates and independent runs have different meanings. Report NNI candidate counts separately.
- CASTER defaults to `starts=match`, requiring `match_dir` at complete traditional RAxML-NG results. Reuse same-locus MOOSE or ModelTest-NG runs after checking dataset, copy state, loci, actual alignments and log hashes. Without matching results, ask whether to run the traditional comparison first or explicitly select a common positive integer N. With explicit N, traditional RAxML-NG requests one random and N−1 parsimony starts, stopping on mismatched actual counts. Do not transfer counts measured on a pilot to other data.
- Guided CASTER starts may repeat topologies. Report actual searches and distinct unrooted starting topologies separately. Repeated identical starts do not establish independent topological evidence.

## Support and weak internal branches

The default is 1,000 UFBoot replicates, with parametric aLRT optional. Confirm together before execution. IQ-TREE 3 main search runs UFBoot concurrently. RAxML-NG routes run a separate free IQ-TREE 3 search starting from the winning tree, generate UFBoot replicates and project support onto the original ML tree with `-sup`. aLRT uses fixed ML topology through `-te` and `-alrt 0`. Assign supports by unrooted bipartitions and preserve original ML branch lengths. Missing supports, invalid scales or inconsistent bipartitions block handoff.

Do not contract branches or delete genes/windows based on support. For weak single-copy gene/window trees, preserve trees and recommend wASTRAL to reduce weak-quartet influence. Check nonroot internal labels, lengths, support types and counts. UFBoot 0–100 uses `-S`, parametric aLRT 0–1 uses `-L`, in separate handoffs. Do not infer support type from values alone. Multicopy families retain mappings and enter ASTRAL-Pro. See [wASTRAL weights and support ranges](https://github.com/chaoszhang/ASTER/blob/master/tutorial/wastral.md).

## Data and downstream handoff

Single-copy nucleotides, aligned CDS and confirmed physical windows output sample labels. Multicopy families retain unique gene IDs and mappings. Do not relabel multiple copies as duplicate species names. Check post-filter samples, window overlap and outgroup coverage without assuming every tree contains outgroups. Single-copy results support independent ASTRAL-IV or eligible wASTRAL evaluation, and multicopy families support ASTRAL-Pro. Hand the complete L3-04 release to [L3-05 evaluation](gene-tree-evaluation.md). Optional TreeShrink generates review candidates only. Enter L4-01 after confirmed L3-05 release.

See [IQ-TREE commands and model selection](https://iqtree.github.io/doc/Command-Reference), [IQ-TREE model definitions](https://iqtree.github.io/doc/Substitution-Models), [RAxML-NG model definitions](https://github.com/amkozlov/raxml-ng/wiki/Input-data), [MOOSE selection parameters](https://github.com/amkozlov/raxml-ng/wiki/Automatic-model-selection-%28MOOSE%29) and [ModelTest-NG](https://github.com/ddarriba/modeltest).
