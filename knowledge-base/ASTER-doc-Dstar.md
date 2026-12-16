# D* statistic for hybridization detection

> D* tests hybridization or gene flow using quartets.

---

## 1. D* statistic for hybridization detection

### Overview

D* is an ASTER quartet test related to ABBA-BABA for assessing hybridization or gene flow. Historical notes describe its development context. The user reports Dstar and Dstar-branch are available on the server; confirm the installed build and input contract before an analysis.

### Publication
- Described in the general ASTER paper rather than a separate publication in these notes.
- **ASTER paper DOI** https://doi.org/10.1093/molbev/msaf172

### Principle

```
Given a four-species tree `(((B,C),D),A);`
D* = (c*ABBA - c*BABA) / (c*ABBA + c*BABA + c*AABB)
```

- The native screen requires aligned sequences and a reviewed quartet or rooted tree.
- A significant D* value can indicate a hybridization or gene-flow signal.
- The current aster-skill route uses Dstar/Dstar-branch to construct the quartet or branch tests selected for analysis.

### Outputs
- D* values between -1 and 1, with positive values representing excess ABBA patterns in this convention.
- Counts of c*ABBA, c*BABA and c*AABB.

### FAQ

**Q. How does this skill represent Dsuite-style trios and HyDe-style hybrid triples? / 这个 skill 如何表示 Dsuite 三元组和 HyDe 杂交三元组？**
Represent each reviewed hypothesis as a rooted quartet with a specified outgroup, then screen it with Dstar or use Dstar-branch for a branch-directed summary. Dstar does not reproduce Dsuite f4/f-branch outputs or HyDe's hybrid proportion. The Dstar_BPP route evaluates explicit sampled-lineage and ghost-event alternatives with BPP/MSCi. / 将每个经用户确认的假设表示为带指定外群的有根四元组，再用 Dstar 筛查，或用 Dstar-branch 做分支导向汇总。Dstar 不会生成 Dsuite 的 f4/f-branch 结果，也不估计 HyDe 的杂交比例。Dstar_BPP 路线用 BPP/MSCi 评估明确的样本谱系渐渗和幽灵谱系事件假设。

**Q. Can D* handle polyploids? / D* 能处理多倍体吗？**
The current route requires a Dstar-supported sequence representation. Confirm ploidy, phase and sample/species mapping before analysis. / 当前路线要求使用 Dstar 支持的序列表示。分析前须确认倍性、定相和样本/物种映射。

**Q. How can similar frequencies of conflicting topologies be distinguished from introgression? / 冲突拓扑比例接近时，如何区分 ILS 和渐渗？**
D* can contribute evidence, alongside model assumptions and other tests. The source discussion described a development sequence from mammals to birds and eventually plants. / D* 可提供辅助证据，但需结合模型假设和其他检验。原讨论中的开发顺序是哺乳动物、鸟类，最终扩展至植物。

---

## 2. Position within ASTER

```
Species tree + gene trees -> D* statistic -> hybridization or gene-flow evidence
                                      ↓
                            Consider whether a PhyloNet network analysis is needed.

```

### Related tools

| Tool | Purpose | Relationship to D* |
|------|------|-------------|
| Dstar-branch | Branch-directed D* summaries and pattern counts | Branch-level functional counterpart to f-branch in this workflow; reports D* rather than f-branch's f4-ratio aggregate |
| PhyloNet | Phylogenetic-network inference | Follow-up modeling after hybridization detection |
| ABBA-BABA test | Classical gene-flow test | Related theoretical foundation |

## CLI help output

### dstar
```
D* Statistic Sliding Window Tool
dstar FASTA_FILE [ MAPPING_FILE WINDOW_SIZE ]

FASTA_FILE: input alignment (FASTA only)
MAPPING_FILE: sequence→cluster mapping or '-' for default (4 clusters required)
WINDOW_SIZE: ideally multiple of 10000 (default: 10000)

Example:  dstar input.fasta - 1000000
          dstar input.fasta mapping.txt

Mapping format (exactly 4 clusters P1,P2,P3,Po):
  seq_name1  P1
  seq_name2  P2
  seq_name3  P3
  seq_name4  Po
```

### dstar-branch

The branch-oriented executable accepts an alignment and a rooted Newick species
tree rooted with one outgroup species. Add `-a` with a sample-to-species map
when FASTA record names are individuals and the tree tips are species. Its
branch summaries include directed/undirected D* information and ABBA/BABA/BBAA
counts. This is a branch-level test, not physical-coordinate window mapping.

```bash
dstar-branch FASTA_FILE TREE_FILE OUTPUT_FILE [NUM_THREADS]
dstar-branch -a NAME_MAP FASTA_FILE TREE_FILE OUTPUT_FILE [NUM_THREADS]
```

Interface reference: [ASTER dstar-branch source](https://raw.githubusercontent.com/chaoszhang/ASTER/master/src/dstar-branch.cpp).

For WASTER, use the final matching SNP/site-pattern FASTA and rooted WASTER
tree. Because WASTER's matrix may contain discovered variable sites only, first
verify that the installed build accepts this representation and establish how
ascertainment is treated. A D* asymmetry is evidence consistent with gene flow
under the selected quartet/tree and assumptions. It neither proves
introgression nor makes a null result proof of ILS. Do not interpret Dstar's
site aggregation as chromosome-coordinate sliding-window visualization.

### Dstar and Z-scores

The native quartet output contains corrected counts and D*. The [L5 screen](../references/l5-analysis.md) can also compute the bootstrap Z-score of a corrected contrast per valid site from reviewed non-overlapping units. This is a separate statistic. Without a justified resampling scheme, report D* alone. The inspected physical-block implementation is a dataset-specific example. Confirm unit scale, ordering, seed, replicate count, tail and testing family. WASTER lacks physical localization.

### Dstar_BPP

The Dstar_BPP route adapts the published D-BPP structure by using Dstar
for global screening, then testing user-reviewed candidate introgression models
with BPP under MSCi. It replaces the original heuristic screen and does not run
Dsuite or HyDe. Its quartet hypotheses encode candidate taxon relationships,
while BPP handles explicit sampled-lineage and ghost-event model comparisons.
The name Dstar_BPP denotes this adapted route, not the original D-BPP release.

The workflow retains the expert-reviewed candidate species trees, quartet/triple
screen, candidate-event ranking, BPP comparison of sampled inflow/outflow and
ghost-introgression hypotheses, iterative cumulative network updates, pruning
or retention according to evidence, and convergence review. Record candidate
tree provenance, Dstar statistic/Z-score and uncertainty procedure, model
specification, priors, Bayes-factor/marginal-likelihood outputs, MCMC settings,
and each manual decision. A Dstar signal nominates candidate models; it does not
by itself establish cause or direction. The adapter runs a single reviewed comparison. Review convergence and revise the event set manually before a further round.
