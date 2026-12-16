# ASTRAL and wASTRAL for species trees from gene trees

## 1. Overview

ASTRAL infers a species topology from unrooted, single-copy gene trees. ASTRAL-III (Zhang et al., BMC Bioinformatics, 2018) handles partial resolution in polynomial time, reported as O((nk)^1.726). The ASTRAL-IV notes (2025, MBE) describe GPU acceleration and a 15-fold speedup in a benchmark. ASTER provides CASTLES-II substitution branch lengths and wASTRAL weighting by support, length or both. Check the actual binary and version before using these examples.

## 2. References

### ASTRAL-III
- **Title** ASTRAL-III: polynomial time species tree reconstruction from partially resolved gene trees
- **Authors** Chao Zhang, Maryam Rabiee, Erfan Sayyari, Siavash Mirarab
- **Journal** BMC Bioinformatics, 2018
- **DOI** https://doi.org/10.1186/s12859-018-2129-y

### wASTRAL
- **Title** Weighting by Gene Tree Uncertainty Improves Accuracy of Quartet-based Species Trees
- **Authors** Chao Zhang, Siavash Mirarab
- **Journal** Molecular Biology and Evolution, 2022
- **DOI** https://doi.org/10.1093/molbev/msac215

### CASTLES
- **Title** Phylogenomic branch length estimation using quartets
- **Authors** Yasamin Tabatabaee, Chao Zhang, Tandy Warnow, Siavash Mirarab
- **Journal** Bioinformatics, 2023
- **DOI** https://doi.org/10.1093/bioinformatics/btad221

### ASTER (package paper)
- **Title** ASTER: A Package for Large-scale Phylogenomic Reconstructions
- **Authors** Chao Zhang, Rasmus Nielsen, Siavash Mirarab
- **Journal** Molecular Biology and Evolution, 2025
- **DOI** https://doi.org/10.1093/molbev/msaf172

## 3. Input

Supply k unrooted Newick trees (.tre, .nwk or .newick). Match leaf names to species or supply a mapping. Ordinary ASTRAL uses topology. For wASTRAL, verify the required support scale and/or lengths in substitutions per site. Consider sensitivity to hybridization and gene flow.

For example, IQ-TREE can estimate gene trees from alignments with `-m MFP` or `-m BEST`. The original examples used ≥50 trees and regions above 1,000 bp. Evaluate effective sequence length, variation, coverage and uncertainty for this dataset before choosing a route.

## 4. Output

Read topology, branch units and support separately. Older ASTRAL coalescent units differ from CASTLES-II substitutions per site. Check the length setting. localPP is local posterior support under model assumptions. Quartet frequencies measure relative support for alternatives. Bootstrap values summarize replicate recovery. Historical examples used localPP >0.95 and bootstrap >70 or >95 on a percentage scale.

In the three-sided die analogy, 1,000 observations split 300/400/300 give frequencies 0.3/0.4/0.3. The preference for B can have high posterior support even with appreciable discordance. Frequencies alone do not specify an exact posterior.

## 5. Command examples

### Legacy Java ASTRAL-III

```bash
# Default localPP
java -jar astral.5.7.8.jar -i gene_trees.tre -o species_tree.tre 2> log
# Gene-only bootstrap
java -jar astral.5.7.8.jar -i gene_trees.tre -b bs_files -o output.tre --gene-only
# Score a supplied topology
java -jar astral.5.7.8.jar -q given_species.tre -i gene_trees.tre -o scored.tre 2> log
# Quartet support (-t 2 selects localPP in this example)
java -jar astral.5.7.8.jar -i gene_trees.tre -o species_tree.tre -t 1 2> log
```

### ASTER executables

```bash
astral4 -i gene_trees.tre -o species_tree.tre -t 8
wastral -i gene_trees_with_bs.tre -o species_tree.tre
```

The recorded ASTRAL-IV example processed 63,430 trees for 363 birds in two hours on 32 cores. wASTRAL-s weights support, wASTRAL-bl weights branch lengths and wASTRAL-h combines them. For a separate gene-only bootstrap, resample the tree list with replacement, run wASTRAL for each replicate (historically 100) and count split recovery. This measures gene sampling variation. The support-input preset alone does not generate replicates.

## 6. Principles

ASTRAL uses dynamic programming to maximize quartet agreement within a candidate search space. Consistency results depend on multispecies coalescent (MSC) assumptions. wASTRAL can downweight poorly supported branches. A reported 1,000-gene, 200 bp benchmark reduced error from 9% to 6% with hybrid weighting and observed roughly linear scaling in gene count.

CASTLES uses expected gene-tree branch lengths under the MSC and a quadratic dynamic program for quartet averages. It accounts for incomplete lineage sorting (ILS). The cited benchmarks reported better accuracy than IQ-TREE `-te` and over an order of magnitude less runtime than concatenated RAxML.

## 7. FAQ

**EN — Does ASTRAL need branch lengths?** Ordinary ASTRAL can use topology alone. Keep original trees for weighted analyses before using `nw_topology`.

**中文 — ASTRAL 基因树需要枝长吗？** 普通 ASTRAL 只需拓扑。使用 `nw_topology` 前保留原树，供加权分析使用。

**EN — What does `--gene-only` mean?** Legacy Java bootstrap resamples gene trees alone. Omit this flag without bootstrap.

**中文 — --gene-only 是什么意思？** 旧版 Java 的 bootstrap 仅重采样基因树。不做 bootstrap 时无需此选项。

**EN — How does localPP differ from a quartet score?** localPP reports local posterior support. A normalized quartet score summarizes quartet agreement. A 0.95 posterior threshold is context dependent.

**中文 — localPP 和 quartet score 的区别？** localPP 表示局部后验支持度，标准化四叶树得分表示一致程度。是否采用 0.95 阈值取决于分析背景。

**EN — Is `--gene-only` needed for localPP?** No. The legacy default reports localPP. Use `-b` and `--gene-only` for gene-only bootstrap.

**中文 — 不加 --gene-only 得不到 localPP？** 不需要。旧版默认输出 localPP。仅对基因树重采样时使用 `-b` 和 `--gene-only`。

**EN — Why is a length −1?** Check rooting, placeholders and output units before treating it as a biological estimate.

**中文 — 枝长是 -1 怎么回事？** 先检查定根、占位值和输出单位，再判断能否作生物学解释。

**EN — Can ASTRAL lengths be used for dating?** Coalescent units cannot be used directly. Substitution lengths still require a clock model and calibration.

**中文 — ASTRAL 枝长能用于分歧时间估算吗？** 溯祖单位不能直接用于定年。替换单位的枝长仍需要时钟模型和校准。

**EN — How can older ASTRAL trees get branch lengths?** IQ-TREE `-te` can fit lengths on a fixed topology. This fit does not explicitly model ILS as CASTLES does.

**中文 — 不用 ASTRAL-IV，用旧版 ASTRAL 怎么估枝长？** IQ-TREE `-te` 可固定拓扑拟合枝长。这种拟合没有像 CASTLES 那样显式考虑 ILS。

**EN — Can gene trees use different substitution models?** Yes. Check model adequacy per locus. IQ-TREE `-m BEST` is one example.

**中文 — 基因树不同替换模型会干扰 ASTRAL 吗？** 可以。逐位点检查模型适合性，例如使用 IQ-TREE `-m BEST`。

**EN — Can ASTRAL use fewer than 50 trees?** Yes. Review informative loci and uncertainty. A concatenated IQ-TREE or RAxML analysis can provide a comparison.

**中文 — 少于 50 个基因树能用 ASTRAL 吗？** 可以。先检查有效位点及不确定性，也可用 IQ-TREE 或 RAxML 的串联分析进行对照。

**EN — Why are samples missing?** Check input trees, species spelling, mapping and special characters.

**中文 — ASTRAL 结果中样品缺失怎么办？** 检查输入树、物种拼写、映射和特殊字符。

**EN — How should uneven tree quality be handled?** Review signal and support. Consider wASTRAL when the weights are interpretable. Retain low-support branches.

**中文 — 基因树质量不均怎么办？** 检查信号和支持度。权重可解释时可考虑 wASTRAL，保留低支持内枝。

**EN — Should large trees use bootstrap?** Compare replicate cost with the uncertainty of interest. Report localPP separately from bootstrap.

**中文 — 大树跑不跑 bootstrap？** 根据关注的不确定性和重复计算成本决定。分开报告 localPP 和 bootstrap。

**EN — Is `-r` mandatory for gene-only resampling?** The cited Java bootstrap example defaults to 100 replicates. ASTER uses `-r` for placement rounds.

**中文 — gene-only resampling 需要 -r 参数吗？** 所引 Java 版 bootstrap 示例默认重复 100 次。ASTER 的 `-r` 控制放置轮数。

**EN — Are there restrictions on species names?** Use consistent parser-safe IDs. Check characters such as `@`.

**中文 — 物种名有限制吗？** 使用一致且可解析的 ID，检查 `@` 等特殊字符。

## 8. Troubleshooting

- An unrooted representation may have a zero root edge or dummy terminal lengths of 1. Investigate negative lengths separately.
- Unexpected species counts can arise from irregular IQ-TREE labels. Reconcile labels and mapping files.
- `-u 0` requests topology alone. It may hide NaN annotations without resolving their cause.
- In the archived gCF comparison four splits differed between the assumed identical trees. Compare splits first.
- For zero support compare versions, including the C++ implementation. If pp1 < pp3 or q1 < q3, examine alternatives and consider `-R` for additional rounds.

## 9. Related methods

Single-copy trees feed ASTRAL-IV or wASTRAL. Multicopy trees can use ASTRAL-Pro. CASTER uses alignments directly and avoids gene-tree estimation error. The historical speed comparison reported 800× in a particular setting. WASTER accepts reads. TAPER masks alignment anomalies upstream.

## 10. Long-branch repulsion and conflict

Short alignments can produce ML gene-tree errors that propagate into summary trees. A conflict with concatenation or anomalous alternative splits for a long-branched taxon in phyparts warrants investigation. The original notes describe a luminous Agaricales example reported by Yan Zhuyue and interpreted by Chao Zhang as possible long-branch repulsion.

The current workflow retains weak branches. Consider wASTRAL with correctly parsed support. The following archived contraction and support examples are for interpreting old logs only. Verify option spelling against the installed IQ-TREE version.

```bash
# Historical examples only
nw_ed genetree 'i & (b<=10)' o
nw_ed genetree 'i & (b<=0.95)' o
iqtree -s gene.fa -te gene.treefile -abeyes -pre gene_rerun
```

Compare alternative split frequencies and, where appropriate, parsimony trees from first and second codon positions. Evaluate gene-tree error, ILS and gene flow as competing explanations.

## 11. Recorded CLI help

### astral4 (v1.25.4.8)

```
astral4 [ --ARG_NAME ARG_VALUE ... ] input_file
Abbr  Arg                Type    Default              Description
-h    --help             Preset                       Printing the help message
-C    --scoring          Preset                       Scoring only (r=1 s=0)
-R    --moreround        Preset                       More rounds (r=16 s=16)
-t    --thread           Integer 1                    Number of threads
-o    --output           String  <stdout>             Output species tree file
-u    --support          Integer 1                    0:topo only, 1:length+support, 2:detailed, 3:freqQuad.csv
-i    --input            String  <last arg>           Input gene trees (Newick)
-a    --mapping          String                       Gene→species mapping file
-c    --constraint       String                       Constraint/score tree
-g    --guide            String                       Guide trees for hints
-r    --round            Integer 4                    Initial placement rounds
-s    --subsample        Integer 4                    Subsampling rounds
-l    --lambda           Float   0.5                  Yule process lambda
      --root             String                       Root at species
      --sulengthtype     Integer 1                    1:species BL, 2:mean gene BL
      --length           String  SULength             SULength/CULength
      --genelength       Float   1000                 Avg gene sequence length
```

### wastral (v1.25.4.8)

```
wastral [ --ARG_NAME ARG_VALUE ... ] input_file
-C    --scoring          Preset                       Scoring only
-R    --moreround        Preset                       More rounds
-B    --bayes            Preset                       aBayes mode (x=1 n=0.333 d=0.333)
-S    --bootstrap        Preset                       Bootstrap mode (x=100 n=0 d=0, default)
-L    --lrt              Preset                       Likelihood mode (x=1 n=0 d=0)
-t    --thread           Integer 1                    Number of threads
-o    --output           String  <stdout>             Output file
-u    --support          Integer 1                    0-3 output detail
-a    --mapping          String                       Mapping file
-c    --constraint       String                       Constraint tree
-g    --guide            String                       Guide trees
-r    --round            Integer 4                    Placement rounds
-s    --subsample        Integer 4                    Subsampling rounds
-x    --max              Float   -1                   Max support (auto-detect)
-n    --min              Float   -1                   Min support (auto-detect)
-d    --default          Float   0                    Default support
      --mode             Integer 1                    1:hybrid, 2:support only, 3:length only, 4:unweighted
      --treeweights      String                       Gene tree weights file
      --root             String                       Root at species
```
