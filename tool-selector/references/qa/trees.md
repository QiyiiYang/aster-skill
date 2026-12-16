# Tree inference and review

[All topics](../comparison-guide.md) · [Current routes](../data-routes.md) · [Confirmation](../../../references/analysis-confirmation.md)

### How do concatenation partitions, model selection and inference connect?

**Question / 问题** How do concatenation partitions, model selection and inference connect? / 串联分析中的初始分区、选模和建树是什么关系？

**Answer (English)**

L3-03 concatenates reviewed alignments in a recorded order and writes initial partitions. Two CDS loci split by three codon positions produce six initial partitions. Model selection can retain them or merge them when authorized. Merging changes partition membership while preserving matrix columns and order. Confirm the target engine before model selection, then select ML or Bayesian inference. ML uses IQ-TREE 3 or RAxML-NG 2 with bootstrap support. MrBayes requires confirmed priors and MCMC settings and convergence checks across independent runs. Bootstrap and posterior probabilities have different interpretations.

**回答（中文）**

[L3-03](../../../references/concatenation.md) 先按审核顺序把比对拼成一份序列矩阵，同时生成初始分区。例如两个 CDS 各按三个密码子位置分区，初始就有六个分区。第二步可保持六个分区分别选择替换模型，或在用户允许时由 ModelFinder 或 PartitionFinder 2 尝试合并分区。即使合并为两个模型分区，矩阵的列顺序和序列长度仍保持不变。

选模前先问目标引擎，第三步再确认 ML 或贝叶斯法。两种方法都读取第二步的最终分区和模型结构。ML 用 IQ-TREE 3 或 RAxML-NG 2，报告自举支持度。贝叶斯法用 MrBayes，还须确认先验与 MCMC 参数，并在检查独立运行的收敛情况后解读后验概率。两种数值不能直接等同。

### Which model selectors support concatenation?

**Question / 问题** Which model selectors support concatenation? / 串联法用哪种选模工具？

**Answer (English)**

For RAxML-NG with retained partitions, recommend its MOOSE selector. Its native modifiers are passed to RAxML-NG. MrBayes can use supported ModelTest-NG or ModelFinder outputs, with PartitionFinder 2 greedy or ModelFinder MF+MERGE when partition merging is authorized. Confirm priors, partition rates and MCMC separately. IQ-TREE 3 naturally pairs with ModelFinder. Cross-engine comparisons require supported models and documented settings. Scores from different selectors cannot simply be pooled to choose the smallest value.

**回答（中文）**

- 计划使用 RAxML-NG 并保留既有分区时，推荐 MOOSE。它可以独立选模，保留原生模型修饰符，该结果只交给 RAxML-NG。
- 计划使用 MrBayes 并保留既有分区时，可用 ModelTest-NG 或 ModelFinder。需要合并分区时可用 PartitionFinder 2 greedy 或 ModelFinder 的 MF+MERGE。预先选定模型结构后仍需确认频率先验、分区速率与 MCMC 设置。
- 计划使用 IQ-TREE 3 时，优先考虑 ModelFinder。若多台引擎需要比较，可共同使用受支持的 ModelFinder、ModelTest-NG 或 PartitionFinder 2 模型表。各工具可能使用不同的起始拓扑和参数估计方法，应分别报告方案，不能跨工具简单挑最小的分数。

### How are weak branches and unusually long tips reviewed?

**Question / 问题** How are weak branches and unusually long tips reviewed? / 如何处理低支持分支和异常长枝？

**Answer (English)**

L3-05 records support in its native scale. Preserve weak single-copy branches and recommend evaluating wASTRAL, subject to its weight requirements. Multicopy trees use ASTRAL-Pro with a copy map. TreeShrink proposes candidates based on their influence on tree diameter. Review alignments and possible paralogy, contamination or real rate variation before user-confirmed removal and partial rebuilding. Do not automatically collapse branches, delete tips or remove the species from other loci. RF on shared leaves is diagnostic for single-copy trees and cannot select trees for agreement with a reference. DVMC and saturation require suitable outgroup or alignment evidence. trimAl is an alternative selected after per-record missingness filtering, with explicit automated1, gappyout, strict, strictplus, nogaps, noallgaps or manual non-gap threshold settings. Do not automatically chain it with TAPER. Project CDS column removal through complete codons and rebuild coordinate maps for reference windows. Follow the current evaluation contract for handoff readiness.

**回答（中文）**

[L3-05](../../../references/gene-tree-evaluation.md)按原始量纲统计支持度。弱支持单拷贝树保留拓扑并建议评估 wASTRAL，多拷贝按拷贝映射交给 ASTRAL-Pro。TreeShrink 依据叶子对树直径的影响提出候选。异常叶可能来自比对错误、旁系同源、污染或真实速率差异，需要结合原始比对判断。不会自动删叶、收缩内枝或剔除该物种的其他基因。用户确认后，可在比对副本中删除指定拷贝，重新估计受影响的树及支持度，再复核完整树集。

**EN — Should disagreement with a reference tree exclude a locus?** No. Discordance can be real. Compare unrooted RF on shared leaves for single-copy data only. Review DVMC with a supplied outgroup or saturation with original alignments. Confirm metrics and scope, then show retained, excluded and pending loci. Missing results remain pending.

**是否按与参考树的差异筛树？** 参考树偏差可能来自真实基因树冲突。仅在单拷贝数据中按共同叶计算无根 RF，禁止把拓扑一致性作为筛选条件。用户可指定外群检查 DVMC，或提供原始比对检查饱和度。需要比较方案时，先确认指标和范围，展示各方案保留、排除和待复核的位点。结果缺失时保持待审。

也提供 trimAl 作为替代选项：相同的逐序列 ≥50% 缺失筛选后，由用户选择
`automated1/gappyout/strict/strictplus/nogaps/noallgaps`，或显式指定手动
`gap_threshold` 的非 gap 比例。TAPER 屏蔽残基，trimAl 删除比对列；不默认串联二者。
CDS 在蛋白 guide 上选列，再删除原始完整密码子；参考窗口同步重建坐标映射。
方法或阈值须用户选择，运行后重新统计，再审查后续建树条件。
整个位点汇总缺失率可作报告，不能替代逐序列过滤；其他整位点过滤条件需另行确认。
三层统计和上述过滤入口已实现，最终tree-ready交接以当前评估契约和验收状态为准。详见
[评估契约](../../../references/pipeline-L3-02-sequence-evaluate.md)。
