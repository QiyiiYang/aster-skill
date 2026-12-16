# Questions and answers

[All topics](../comparison-guide.md) · [Current routes](../data-routes.md) · [Confirmation](../../../references/analysis-confirmation.md)

## Conflict resolution / 冲突解决

### What should be checked when concatenation and ASTRAL disagree?

**Question / 问题** What should be checked when concatenation and ASTRAL disagree? / 串联法和 ASTRAL 结果不一致怎么办？

**Answer (English)**

Check label and orthology consistency, alignment quality, missingness and model assumptions. Investigate long-branch attraction, ILS and possible gene flow using appropriate evidence. Compare eligible concatenation, site and summary frameworks on documented datasets. Preserve and report discordance instead of choosing data or parameters to match an expected topology. Short ML gene trees can propagate estimation errors into summary trees. Review weak splits and compare eligible wASTRAL and ASTRAL-IV results. Check long-branch effects in each framework.

**回答（中文）**

先核对标签、直系同源关系、比对质量、缺失情况和模型假设。再依次检查以下问题。

1. **检查长枝吸引与低支持内枝**。保留原树。单拷贝输入的枝长和支持度可信时推荐 wASTRAL 加权，复核与 ASTRAL-IV 的差异。

2. **进一步检查不一致来源**。考虑基因流、ILS 和基因树估计误差。

3. **在满足输入前提时比较不同方法**。对照串联法、CASTER 或 SVDquartets 位点法以及 ASTRAL 两步法，记录各自使用的数据及拓扑差异。

短基因的 ML 估计误差可能传递到 ASTRAL，包括历史案例讨论的长枝排斥。串联序列通常更长，但仍需分别排查长枝效应。保留并报告冲突，不能为匹配预期拓扑挑选数据或参数。
