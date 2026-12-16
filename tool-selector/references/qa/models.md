# Questions and answers

[All topics](../comparison-guide.md) · [Current routes](../data-routes.md) · [Confirmation](../../../references/analysis-confirmation.md)

## Gene tree models

**EN — How are traditional ML and CASTER multiple starts compared?** By default, read the completed ML search count N from the same locus's traditional RAxML-NG log, or explicitly confirm a common N. CASTER creates starts from the original alignment and N−1 column resamples. Every ML optimization uses the original alignment. Report IQ-TREE NNI candidate count separately, and count repeated topologies as searches.

**传统 ML 与 CASTER 多起始树怎么选？**

传统 ML 可直接选模并搜索。希望比较 CASTER 引导起点时，默认读取同位点传统 RAxML-NG 日志，按实际完成的 ML 搜索数 N 运行 CASTER 多起始方案，也可以明确两条路线相同的 N。原比对与 N−1 个列重采样矩阵产生起点，每次 ML 都用原始比对。IQ-TREE 的 NNI 优化候选数单独报告。重复拓扑仍计入搜索数。

**EN — What should be done with weak internal branches?** Both routes default to 1,000 UFBoot replicates with aLRT as an option. Preserve topology, lengths and support. Recommend eligible wASTRAL for single-copy trees, checking UFBoot 0–100 with `-S` or aLRT 0–1 with `-L`. Do not automatically collapse, remove windows or relax thresholds. Multicopy families use ASTRAL-Pro.

**基因或窗口有低支持内枝怎么办？**

两条路线默认 UFBoot 1,000 次，也可选参数 aLRT。保留原拓扑、枝长和支持度。单拷贝树若有低支持内枝，优先建议用户使用 wASTRAL 加权。核对支持标签和枝长，UFBoot 0–100 对应 `-S`，aLRT 0–1 对应 `-L`。低支持不自动删枝、删窗口或改阈值。多拷贝家族仍推荐 ASTRAL-Pro。

**EN — How do model selectors differ?** ModelFinder integrates with IQ-TREE 3, MOOSE with RAxML-NG 2, and ModelTest-NG runs independently for supported engines. Confirm model compatibility, frequencies, rate heterogeneity and BIC/AIC/AICc. Keep inputs, criteria and candidate sets comparable and report actual outputs. Tool names or passing-window counts do not establish superiority.

**模型选择工具有何差别？**

- ModelFinder 随 IQ-TREE 3 使用，支持选模后直接搜索。
- MOOSE 是 RAxML-NG 2 的内置选择器，可直接与其 ML 搜索衔接。
- ModelTest-NG 是独立工具，适合在两种引擎前复用同一套选模方法。需核对目标引擎的模型、碱基频率和速率异质性设置。

传统路线可选择 BIC、AIC 或 AICc。比较时保持输入、信息准则和候选模型范围尽量一致，核对实际输出。不能仅凭名称或通过窗数量判断哪种工具更好。见[可执行组合](../../../references/gene-trees.md)。
