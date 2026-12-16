# Questions and answers

[All topics](../comparison-guide.md) · [Current routes](../data-routes.md) · [Confirmation](../../../references/analysis-confirmation.md)

## Boundary questions / 边界询问

### Can phenotype, organelle and nuclear trees be combined?

**Question / 问题** Can phenotype, organelle and nuclear trees be combined? / 表型树、线粒体树和全基因组树能合并吗？

**Answer (English)**

For an extant species backbone, prioritize nuclear genomic evidence while retaining locus or window information. Analyze organelle trees separately as linked genealogies and use them to diagnose discordance. Phenotypic trees provide complementary evidence. Harmonize labels, roots and outgroups, and report conflicts. Fossil placement or total-evidence analyses can use morphology with an explicit extant backbone. If only three trees remain, MRP/MinCut produces a synthesis hypothesis that requires documented weights and leave-one-tree-out sensitivity checks. It does not convert organelle or phenotype conflict into independent nuclear loci.

**回答（中文）**

对于现生类群的主物种树，优先使用全基因组**核**数据，并尽可能保留其 per-locus/window 信息，而不是把它简化为一票。

- **线粒体/叶绿体树**是单一连锁细胞器基因组的谱系历史；单独推断并用于诊断线粒体捕获、渐渗或核-胞质不一致，不输入 ASTRAL，也不与核树按树数投票合并。
- **现生类群的表型树**默认作为独立补充证据；不以 supertree 或共识树改变核基因组定义的现生骨架。
- 先对重叠 taxa 统一命名、根和外群，并报告核树、细胞器树及表型树的冲突节点与支持，而非掩盖冲突。
- 只有表型矩阵能够纳入无分子数据的**化石**时，才考虑 total-evidence 或 supertree/化石放置分支。固定或以核基因组树约束现生骨架，明确化石位置主要由形态证据决定；不要把该分析称为由三类数据等权决定的现生物种树。
- 若只保留三棵树而没有原始矩阵，MRP/MinCut 等 supertree 只产生拓扑综合假说。保留原始枝与支持度、记录输入树权重和进行 leave-one-tree-out 敏感性分析；它不能把线粒体或形态冲突转化为核物种树证据。

### Can Dstar directly analyze polyploids?

**Question / 问题** Can Dstar directly analyze polyploids? / Dstar 能处理多倍体吗？

**Answer (English)**

The recorded route requires resolving the intended haplotype or subgenome representation before analysis under its supported diploid assumptions. Confirm the biological units and preprocessing. Do not infer an allele assignment.

**回答（中文）**

L5 尚待开发。当前记录的 D* 路线采用二倍体假设。多倍体不能直接套用，需先确认单倍型拆分或亚基因组表示、分析单位及其适用性，不能自行分配等位基因。

### Can ASTRAL be used with fewer than 50 gene trees?

**Question / 问题** Can ASTRAL be used with fewer than 50 gene trees? / 少于 50 个基因树能用 ASTRAL 吗？

**Answer (English)**

There is no universal 50-tree or 100-tree cutoff. Report retained tree counts, taxon coverage, informative content and the study objective, then propose dataset-specific suitability criteria for confirmation. If too few eligible single-copy genes remain under those criteria, explain why and pause that branch. Concatenation is a separate user-selected analysis with its own assumptions.

**回答（中文）**

没有通用的50棵或100棵基因树门槛。应报告保留数量、类群覆盖、信息量与研究目的，提出具体适用标准并由用户确认。若按确认的标准不足以继续，则说明原因并暂停该分支。串联法是另行选择的分析，其假设也需要评估。

### Can WASTER use deep sequencing?

**Question / 问题** Can WASTER use deep sequencing? / WASTER 能用深层测序数据吗？

**Answer (English)**

It can, but large read collections may substantially increase computation. The historical approximately 5-fold single-end example is a planning example, while 50-fold or 100-fold inputs illustrate increased cost. Confirm the input, coverage and any subsampling or splitting plan. These examples do not establish a universal sufficient depth. The recorded example combined single-end reads into one file. In the [WGS route](../data-routes.md#short-reads), distinguish the ≥1× and <100 Mya screening criteria from a proposal to reduce depth above 5× to about 5×. Confirm before changing the data. RAD locus depth has a different meaning.

**回答（中文）**

能运行，但 50×、100× 等高深度数据可能大幅增加计算成本。历史示例中单端约 5× 合并成一个文件已够用，不能据此断定所有数据都足够。当前 WGS 路线按覆盖度 ≥1×、冠群年龄 <100 Mya 初筛。高于 5× 时可建议降至约 5×。先核实输入和实际覆盖度，再请用户确认是否降采样或拆分大文件。RAD 位点深度另行判断。

### Should a large species-tree analysis run bootstrap?

**Question / 问题** Should a large species-tree analysis run bootstrap? / 大树跑不跑 bootstrap？

**Answer (English)**

Native local posterior support can be used in an eligible ASTRAL analysis. The historical 0.95 value is an interpretation threshold that requires context, and does not establish data adequacy. Keep this separate from L3-04 gene-tree support, which defaults to 1,000 UFBoot replicates and also offers aLRT. Large bootstrap runs can be expensive. Explain their added value before recommending them.

**回答（中文）**

大规模物种树的 bootstrap 成本可能很高，应先说明额外价值。适用的 ASTRAL 路线可使用 localPP。历史示例的 localPP > 0.95 需要结合数据解释，不能据此判定数据充分。L3-04 基因树支持度另行处理，默认 1,000 次 UFBoot，也可选 aLRT。

### How are highly incomplete sequences handled?

**Question / 问题** How are highly incomplete sequences handled? / 缺失严重的数据怎么办？

**Answer (English)**

Evaluate each sample record within its locus. The confirmed missingness numerator is gap plus N, ?, and X, divided by all alignment columns, with IUPAC ambiguity reported separately. Remove records with missingness greater than or equal to 50%. Retain other records and count distinct samples, including in multicopy families. In a five-sample locus with missingness 70%, 10%, 10%, 10%, 10%, remove only the 70% record. Fewer than four valid distinct samples blocks the locus for this tree route. For the TAPER option, run official multi-k TAPER with cutoff 3 once. See the [trimAl alternative](trees.md#how-are-weak-branches-and-unusually-long-tips-reviewed). For CDS, detect on the matched protein guide and project new masks to NNN. Recompute statistics without automatically repeating the 50% removal. TreeShrink belongs to subsequent tree review.

**回答（中文）**

先看缺失发生在哪个样本的哪个基因/窗口。逐条序列计算缺失率，超过用户确认的
门槛，只排除该样本在该位点的序列，保留其他合格序列；不全局删除样本，也不因
某条序列缺失高而删除整个基因。多拷贝家族逐记录判断，保留合格副本并按不同样本计数。

用户已确认按gap（-）+N/?/X占完整比对列数的比例计缺失，>=50%（含恰好50%）
排除该条序列，IUPAC单独统计。5个样本中1条缺失70%、另4条各10%，只排70%的
那条，保留基因其他4条。若不足4个不同有效样本，按既有下限阻断该位点建树并留存数据。
之后若选用 TAPER，运行一遍官方multi-k、cutoff=3的TAPER；CDS在对应蛋白guide上检测，将新屏蔽
投影为NNN。也可选择 [trimAl 替代方案](trees.md#how-are-weak-branches-and-unusually-long-tips-reviewed)。TAPER后重统计，不自动重复50%排除；TreeShrink 可在 L3-05 中检查异常叶。
