# Questions and answers

[All topics](../comparison-guide.md) · [Current routes](../data-routes.md) · [Confirmation](../../../references/analysis-confirmation.md)

## RAD-seq WASTER and branch lengths

**EN — Does RAD-seq/ddRAD/GBS require a reference?** The current QC and sample-review → WASTER → fixed-topology branch-length route does not require a reference. Still ask about available genomes and relationship priors for mode 2 database diversity. If neither exists, follow the confirmed random-species selection plan. RAD locus depth does not equal genome-wide coverage.

**RAD-seq/ddRAD/GBS需要参考基因组吗？**

当前主路线是QC与样本审查→WASTER→固定其最终拓扑估枝长，不要求参考基因组。
仍必须询问是否有基因组、是否有形态/亲缘先验以指导mode2 DB多样性；均没有时
遵循已确认的随机选物种方案，不强行改走mapping。RAD高位点深度不等于WGS高覆盖。

**EN — Will IQ-TREE/RAxML search a new tree?** IQ-TREE `-te` and RAxML-NG `--evaluate` estimate branch lengths on the complete fixed final WASTER topology. A starting tree or partial constraint does not enforce that requirement. Use the matching final tip set and matrix and verify all unrooted bipartitions afterward.

**IQ-TREE/RAxML会重新建树吗？**

这里仅估计枝长：IQ-TREE `-te`，RAxML-NG `--evaluate`。不能只把WASTER树
作为starting tree而允许搜索，也不能用允许其余分支改变的部分约束代替固定整棵树。
使用包含query/参考tip的最终树与匹配矩阵；执行后核对tip集合和全部无根二分。

**EN — Can SNP branch lengths directly provide dates?** Confirm engine, model and ascertainment treatment. The WASTER-selected panel represents selected sites. Lewis ASC conditions on variable sites without correcting all database, k-mer or RAD missingness effects. Inspect actual columns before selecting ASC. Outputs are conditional substitution lengths. Dating requires a clock and calibrations.

**SNP枝长能直接用于定年吗？**

先确认引擎、替换模型与SNP偏倚处理。WASTER选择后的panel不是完整基因组位点；
不校正时会有选择偏倚，Lewis ASC只对variable-site条件化，不消除全部DB/k-mer
选择和RAD位点缺失效应。实际列状态需检查，不能看到文件名就默认加ASC或删列。
所得枝长是指定数据/模型下的替换长度，不是时间或ILS校正枝长；定年另需时钟/校准。
命令和两个显式处理选项见[RAD工作流](../../../references/rad-seq.md)。
