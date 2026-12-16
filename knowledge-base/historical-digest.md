# Historical ASTER digest
Historical source collection, 2026-06-19

Selected scientific notes from community discussions, correspondence and literature. Use [current routes](../tool-selector/references/data-routes.md) and [current answers](../tool-selector/references/comparison-guide.md) for decisions. Legacy commands and estimates are examples.

## Method selection

ASTRAL-IV summarizes unrooted single-copy gene trees. Check whether branch lengths use coalescent or substitution units. CASTLES-II estimates substitution lengths.
wASTRAL weights trees using interpretable branch support and/or lengths. ASTRAL-Pro3 handles families with gene-to-species mappings.
CASTER-site scores aligned nucleotides directly. CASTER-pair evaluates nearby site pairs. Review phase assumptions and alignment quality.
WASTER accepts short reads or assemblies for shallow relationships. The reported 1.5× example is dataset specific.
TAPER masks anomalous alignment segments. D* is a method discussed for gene flow. See [current L5 analysis](../references/l5-analysis.md) for executable routes.

Workflow examples

1. OrthoFinder → single-copy CDS → protein-guided MAFFT → sequence evaluation → IQ-TREE or RAxML-NG → reviewed trees → ASTRAL-IV or wASTRAL.
2. OrthoFinder → multicopy families → aligned CDS → family trees and copy map → ASTRAL-Pro3.
3. Review masking → Progressive Cactus or lastz-based alignment → review homology and coordinates → CASTER-site or CASTER-pair.
4. Reads → WASTER topology → fixed-topology ML lengths. WASTER can also supply a guide for Cactus.
5. Evaluate clock assumptions and calibration separately for divergence times.

Core concepts

Short intervals between divergences and large ancestral populations can preserve ancestral polymorphism and generate incomplete lineage sorting (ILS). Gene-tree estimation error (GTE) also produces discordance. wASTRAL can mitigate GTE. Direct site methods bypass gene-tree estimation but remain sensitive to alignment and model errors. Coding regions can be easier to align but may experience selection. Noncoding regions still require a neutrality assessment.

Installation and troubleshooting

Historical installation options included release archives, conda install aster, make on Linux or WSL, and MinGW with make.bat on Windows. Verify each required executable independently if an optional asterisk build fails. Check WASTER output paths (-o), memory and scratch. Validate species IDs, scaffold mappings and repeat masking for CASTER. Use the current runtime and confirmation references before execution.

## Bilingual FAQ

EN — What does --gene-only do?
Legacy ASTRAL resamples gene trees for bootstrap. Omit it without bootstrap.
中文 — --gene-only 有什么用？
旧版 ASTRAL 做 bootstrap 时仅重采样基因树。不做时无需此项。

EN — Does ASTRAL need branch lengths?
Ordinary ASTRAL uses topology alone.
中文 — ASTRAL 需要枝长吗？
普通 ASTRAL 只需要拓扑。

EN — Why is a branch length −1?
Check rooting, placeholder values, output mode and version.
中文 — 枝长为什么是 −1？
检查定根、占位值、输出模式和版本。

EN — How do localPP and quartet scores differ?
localPP is local posterior support. A normalized quartet score measures agreement. Interpret 0.95 in context.
中文 — localPP 与四叶树得分有何区别？
前者是局部后验支持度，标准化四叶树得分衡量一致性。0.95 需结合情况解读。

EN — Are lengths suitable for dating?
ASTRAL-III uses coalescent units. CASTLES-II substitution lengths still need a clock and calibration.
中文 — 枝长能定年吗？
ASTRAL-III 使用溯祖单位。CASTLES-II 的替换单位枝长仍需要时钟和校准。

EN — Why might ASTRAL and Pro differ on single-copy trees?
Check species labels, mappings, search settings, scores and ties.
中文 — 单拷贝下 ASTRAL 与 Pro 结果为什么不同？
检查物种标签、映射、搜索参数、得分和并列最优解。

EN — Which CASTER variant should I try?
Site is faster. For pair, verify phase and alignment assumptions first.
中文 — 如何选择 CASTER？
site 较快。选择 pair 前先核实定相和比对假设。

EN — What does CASTER need?
Provide aligned nucleotide sequences with consistent sample labels and verified homology.
中文 — CASTER 需要什么输入？
提供样本标签一致、同源性经过核查的核苷酸比对。

EN — Can WASTER handle high coverage?
Pilot memory and runtime. Confirm any subsampling before changing the input.
中文 — 高覆盖度能跑 WASTER 吗？
先小规模检查内存和耗时。修改输入前确认降采样方案。

EN — Should I check paralogs before CASTER?
Yes. Review copy evidence and outlier windows. Coordinate uniqueness alone cannot establish orthology.
中文 — CASTER 前要检查旁系同源吗？
要。检查拷贝证据和异常窗口。坐标唯一不能证明直系同源。

EN — May loci use different models?
Yes. Assess model fit per locus and retain a record.
中文 — 不同位点能使用不同模型吗？
可以。逐位点评估模型拟合并保留记录。

EN — Why are species missing?
Check names, special characters, mapping and filtered input trees.
中文 — 物种为什么缺失？
检查名称、特殊字符、映射和过滤后的输入树。

EN — Does a phyparts share below 33% establish gene flow?
No. Check taxon coverage, paralogy, uncertainty and all alternative splits.
中文 — phyparts 占比低于 33% 能证明基因流吗？
不能。检查类群覆盖、旁系同源、不确定性和各替代分支。

EN — Why do concatenation and summary methods disagree?
Compare locus coverage, model fit, long branches, ILS and gene flow.
中文 — 串联法和总结法为何不一致？
比较位点覆盖、模型拟合、长枝、ILS 和基因流。

EN — How do I sort FASTA records by length?
Use seqkit sort with its length option and verify order.
中文 — 如何按长度排序 FASTA？
使用 seqkit sort 的长度选项并检查顺序。

EN — What if RYKMSWBDHV cause errors?
Verify the program's IUPAC support. R means A or G and Y means C or T. Confirm any conversion to N.
中文 — RYKMSWBDHV 导致报错怎么办？
核实软件对 IUPAC 的支持。R 为 A 或 G，Y 为 C 或 T。转成 N 前先确认。

EN — What is a parsimony-informative SNP?
At least two states occur at least twice each in the observations.
中文 — 什么是简约信息 SNP？
至少有两种状态分别出现至少两次。

EN — How should long-branch effects be evaluated?
Compare alternative splits and, for CDS, first and second codon positions. Consider wASTRAL with reliable weights. Retain weak branches.
中文 — 如何评估长枝影响？
比较替代分支，CDS 可比较第一和第二密码子位点。权重可靠时可考虑 wASTRAL，保留弱支持内枝。

EN — Is there an age limit for CASTER?
Assess alignment quality and divergence jointly. No universal age cutoff is assumed.
中文 — CASTER 有年代限制吗？
结合比对质量和分化程度判断，不设通用年代阈值。

EN — What if missingness is high?
In the ordinary alignment workflow, exclude the affected row at ≥50% missingness and recount remaining samples. WGA windows have separate rules.
中文 — 缺失严重怎么办？
常规比对按行排除缺失率 ≥50% 的序列，再重新统计样本。全基因组窗口另有规则。

## Approaches to phylogenomic inference

Bayesian co-estimation (BPP, StarBEAST3) samples gene and species histories jointly, with substantial computational cost. Summary methods (ASTRAL, wASTRAL, ASTRAL-Pro) estimate trees per locus before inferring a species tree. Direct site methods use an alignment under explicit site-pattern assumptions. Concatenation fits a common topology across a supermatrix, optionally using partitions. A supertree combines input trees with possibly incomplete taxon coverage. Choices depend on homology, sampling, recombination and the desired inference.

## Historical software notes

OrthoFinder and OrthoMCL identify homologous groups. MAFFT and MUSCLE align sequences. IQ-TREE, RAxML and FastTree estimate trees with different search and support procedures. phyparts summarizes conflict. Examine alternative splits, long branches, missingness, paralogy and potential introgression before assigning a biological cause. Check masking before Cactus. Preserve coordinate and sample mappings across scaffold processing. RepeatMasker can dominate runtime. Profile a representative region before projecting full costs.

The historical Java ASTRAL examples used -q to score a supplied topology, -t 2 for localPP and -t 1 for quartet support. In ASTER the -t flag sets threads. The old notes discussed collapsing bootstrap values below 10 or posterior values below 0.95. Current workflows preserve these branches and evaluate weighting. The historical 50-tree, 1,000 bp, 30% missingness, 5 GB/10× and 100/200 Mya examples do not establish general cutoffs.

## Research notes and publication context

ASTRAL-III (2018) addresses partially resolved gene trees. ASTRAL-Pro (2020) extends quartet reasoning to multicopy families. wASTRAL (2022) uses branch uncertainties. CASTLES (2023) and CASTLES-Pro (2025) address branch lengths. TAPER (2021) detects local alignment anomalies. ASTER (2025) packages large-scale methods. CASTER (2025) uses site or site-pair scores. WASTER uses de novo k-mer patterns. See the separate ASTER-doc files for recorded commands, simulations, empirical examples, limitations and detailed bilingual answers. Preserve version, sampling design, model, branch units and support definition when preparing a methods section. Report unresolved conflict and distinguish simulation benchmarks from evidence on new data.

## Source links recorded in the original digest

https://doi.org/10.1093/molbev/msaf172
https://gitee.com/chaos_zhang/ASTER
https://github.com/chaoszhang/ASTER
https://github.com/ForBioPhylogenomics/tutorials/tree/main/divergence_time_estimation_with_snp_data
https://github.com/chaoszhang/ASTER/blob/master/tutorial/astral-pro.md
https://github.com/chaoszhang/ASTER/blob/master/tutorial/caster-site.md
https://asterlab-web.github.io/
https://doi.org/10.1186/s12859-018-2129-y
https://doi.org/10.1093/molbev/msaa161
https://github.com/chaoszhang/A-pro
https://doi.org/10.1093/molbev/msac138
https://doi.org/10.1111/2041-210X.13696
https://github.com/chaoszhang/TAPER
https://doi.org/10.1126/science.adk9688
https://doi.org/10.1093/molbev/msag073
https://doi.org/10.1093/bioinformatics/btad221
https://github.com/ytabatabaee/CASTLES
https://doi.org/10.1093/gbe/evaf200
