# Questions and answers

[All topics](../comparison-guide.md) · [Current routes](../data-routes.md) · [Confirmation](../../../references/analysis-confirmation.md)

## Tool comparisons

### How should I choose between CASTER and ASTRAL?

**Question / 问题** How should I choose between CASTER and ASTRAL? / CASTER vs ASTRAL — 怎么选？

**Answer (English)**

Choose an eligible route from the available input. CASTER consumes alignments and scores site patterns without first estimating gene trees. HAL/MAF requires the conversion and checks in the WGA FAQ. ASTRAL summarizes Newick gene or window trees. When both inputs are available, compare eligible site and tree methods and investigate discordance. Agreement provides complementary evidence.

**回答（中文）**

取决于你能获得哪种输入数据：

- **有全基因组比对（WGA）** → CASTER。直接从比对中的每个位点计算四叶树得分，跳过基因树推断。先评估比对并核实所用版本接受的输入。HAL/MAF 在本流程中先做转换，见 [WGA 问答](wga.md#wga-faq)。
- **有基因树/基因家族树（Newick）** → ASTRAL。先为每个基因（或全基因组比对切出的每个窗口）单独建树，再汇总为物种树。输入：多个 Newick 格式的基因树文件。
- **两种输入都有** → 两个都跑，对比拓扑。CASTER（位点法）和 ASTRAL（总结法）基于不同统计框架，一致的结果更有信心。

两者不是互相替代的关系 — 是根据数据链路不同而选择的不同路径。

### How do CASTER-site and CASTER-pair differ?

**Question / 问题** How do CASTER-site and CASTER-pair differ? / CASTER-site 和 CASTER-pair 有何区别？

**Answer (English)**

Use CASTER-site first when the LCA is much younger than 100 Mya (LCA <<100 Mya). For deeper splits retain site and add CASTER-pair when phased data and other prerequisites are available. Under the site model, q1, q2 and q3 can approximate gene-tree proportions. The ideal no-ILS example has q1=1 and q2=q3=0. The LM-based pair scores rank alternatives and cannot be read as proportions. Check saturation, composition and alignment reliability. Age alone cannot establish validity, and quartet scores alone cannot diagnose gene flow.

**回答（中文）**

- **CASTER-site**：日常默认。q-scores (q1, q2, q3) 可解读为近似基因树支持比例 — 需结合模型与其他证据解释，不能单独据此判断基因流程度。在理想化的无 ILS 情况下 q1=1, q2=0, q3=0。
- **CASTER-pair**：验证用。q-scores 不能按比例解读（LM 模型更复杂）。需要 phased 数据。为更远缘关系设计。
- **选择规则**：LCA <<100 Mya → 优先推荐 CASTER-site。关系更远时仍优先推荐 CASTER-site，并在 phased 等 CASTER-pair 输入前提满足时建议同时比较 CASTER-pair；pair 不替代 site。深时分化需额外检查替换饱和、组成异质性和比对可靠性，不能仅凭年龄判定方法失效。

### How do WASTER and wASTRAL differ?

**Question / 问题** How do WASTER and wASTRAL differ? / WASTER 和 wASTRAL 有何区别？

**Answer (English)**

WASTER belongs to the CASTER tools and infers species relationships from supported raw-read or assembled-FASTA inputs, including mixed input types. wASTRAL belongs to the ASTRAL tools and summarizes gene trees using branch-length and support information.

**回答（中文）**

完全不同。WASTER 属于 CASTER 系列工具矩阵，输入 raw reads（WGS、RNA-seq、RAD-seq、target capture、assembled FASTA — 可混合输入）→ 输出物种树。wASTRAL 属于 ASTRAL 系列工具矩阵，输入加权基因树（带枝长/支持值）→ 输出加权物种树。名字像但完全不同。

### Should a within-family study use shallow WGS or target capture?

**Question / 问题** Should a within-family study use shallow WGS or target capture? / 浅层 WGS vs 靶向捕获 — 科内建树用什么？

**Answer (English)**

Present both eligible routes. WGS plus WASTER can sample genome-wide variation without a fixed probe panel. Target capture recovers selected loci for gene trees and a summary species tree, and can integrate existing capture data. Cost, genome size, coverage and data compatibility affect the choice. More SNPs alone do not establish greater reliability. Compare topologies if both routes are feasible and confirmed. WGS avoids probe synthesis and enrichment. Capture may reduce costs for large genomes and supports probe validation. The [plant (Davis, Harvard Herbaria, NEE 2025)](../../../knowledge-base/lcWGS-vs-target-capture-Davis2025.md) and [bee (Branstetter et al., 2026)](../../../knowledge-base/lcWGS-vs-UCE-Branstetter2026.md) studies illustrate dataset-specific gains in signal. Evaluate quality, homology, missingness and model fit.

**回答（中文）**

**同时介绍两条适用路线。** WASTER 可利用更广泛的基因组信号，部分研究中获得的信息量更大。靶向捕获提供基因树层面的交叉验证。实际可靠性还取决于数据质量、覆盖度、同源性、缺失情况和模型适用性。两条路线均可行且经用户确认时，建议比较拓扑。

- **WGS + WASTER**：覆盖全基因组，不受探针设计限制。可获得更多候选 SNP，但数量本身不能保证更可靠的系统发育信号。实验步骤更简（跳过探针合成和杂交富集）。
- **靶向捕获**：数百个预设位点 → 位点组装 → IQ-TREE → ASTRAL。适用于整合历史数据、超大基因组降低成本、探针验证研究。
- **文献示例**：Davis lab（Harvard Herbaria, NEE 2025）和 Branstetter et al. 2026 分别报告了植物和蜂类研究中 WGS 获取更多信息的案例，外推前需核对研究设计。

### Why compare BUSCO and targeted markers?

**Question / 问题** Why compare BUSCO and targeted markers? / BUSCO — 为什么能和靶向基因互为验证？

**Answer (English)**

BUSCO provides lineage-defined orthology markers that can complement a targeted-marker analysis. Check actual overlap before describing the sets as independent. Assembled genomes can enter genome mode. Proteins recovered from reads can enter protein mode, but incomplete target coverage must be distinguished from assembly quality. Recorded odb10 examples contain 1,614 embryophyta, 2,326 eudicots, 1,013 arthropoda, 1,367 insecta and 5,991 hymenoptera markers. These counts belong to the specified lineage release. The historical bee comparison (Branstetter et al., bioRxiv 2026) reports 3,538 BUSCOs from lcWGS and 155 from enrichment. The Angiosperms353 example reports ~40-55% of BUSCO genes outside the panel. Compare the two ASTRAL topologies in light of measured overlap.

**回答（中文）**

BUSCO（Benchmarking Universal Single-Copy Orthologs）提供了一套可与靶向捕获基因互相补充的单拷贝直系同源标记集。先核实实际重叠，再判断独立性。对于已有基因组组装的数据，BUSCO genome mode 可以直接提取。对于仅有 WGS reads 的数据，CAPTUS protein mode 可提取蛋白序列后用 BUSCO protein mode 比对——但覆盖不完整（~40-55% 的 BUSCO 基因不在 Angiosperms353 探针上），缺失率可能受探针覆盖范围影响，不能直接等同于基因组质量。

- **植物**：`embryophyta_odb10`（1,614 基因）、`eudicots_odb10`（2,326）
- **动物**：`arthropoda_odb10`（1,013）、`insecta_odb10`（1,367）、`hymenoptera_odb10`（5,991）
- BUSCO 基因树 → ASTRAL vs 靶向基因树 → ASTRAL：结合标记重叠程度解释拓扑一致性和冲突
- Branstetter et al. 2026（bioRxiv）在蜂类中证实：lcWGS 恢复的 BUSCO 数量（3,538）远超靶向富集（155）

### How should ASTRAL-Pro2, Pro and ASTRAL-III be selected?

**Question / 问题** How should ASTRAL-Pro2, Pro and ASTRAL-III be selected? / 如何选择 ASTRAL-Pro2、Pro 和 ASTRAL-III？

**Answer (English)**

Use the confirmed biological representation and objective. Missing-data percentage does not automatically select the method. Follow the per-record missingness [policy](boundaries.md#how-are-highly-incomplete-sequences-handled). An unconfirmed whole-gene 30% exclusion rule does not apply. For single-copy inputs consider ASTRAL-IV or wASTRAL with reliable weights. Use ASTRAL-Pro3 with a copy map for multicopy families. Pro2 improved missing-data handling over Pro in the [historical notes](../../../knowledge-base/ASTER-doc-ASTRAL-Pro.md#7-faq). Use Pro2, Pro or ASTRAL-III for justified legacy compatibility or reproduction outside the current template.

**回答（中文）**

方法选择按已确认的数据表示和研究目标执行；不能由缺失比例自动切换方法。
缺失过滤遵守[逐条序列处理规则](boundaries.md#how-are-highly-incomplete-sequences-handled)，不采用未经确认的整基因30%排除规则。 单拷贝使用 ASTRAL-IV，权重可靠时可考虑 wASTRAL。多拷贝家族配合拷贝映射使用 ASTRAL-Pro3。历史资料记录 Pro2 相较 Pro 改善了缺失数据处理。复现旧研究或确有兼容需要时，按原研究选择 Pro2、Pro 或 ASTRAL-III，当前模板不直接提供这些旧版入口。

### How does ASTRAL-Pro behave on single-copy genes?

**Question / 问题** How does ASTRAL-Pro behave on single-copy genes? / 使用单拷贝基因时，ASTRAL 和 ASTRAL-Pro 的结果会一致吗？

**Answer (English)**

The single-copy case reduces to the corresponding ASTRAL objective. Compare scores, implementation settings and search behavior when results differ. A topology difference alone does not establish its biological cause.

**回答（中文）**

单拷贝时 ASTRAL-Pro 的目标函数与对应的 ASTRAL 一致。拓扑或得分不同时，先核对得分、程序设置和搜索收敛情况，尤其在 ILS 强时。仅凭拓扑差异无法确定生物学原因。
