# Questions and answers

[All topics](../comparison-guide.md) · [Current routes](../data-routes.md) · [Confirmation](../../../references/analysis-confirmation.md)

## Preprocessing / 前置处理

<a id="wgdi-soi-parameters"></a>
### Why test WGDI/SOI parameter gradients, and who selects the continuation?

**Question / 问题** Why test WGDI/SOI parameter gradients, and who selects the continuation? / WGDI/SOI 为什么先做参数梯度，怎么选进入后续的一组？

**Answer (English)**

Propose a bounded sensitivity comparison, the sample or species pairs, and resource budget for user confirmation. Compare WGDI gap, score/significance and homolog-retention settings, then SOI OI thresholds and minimum block pairs. Test MCL inflation separately when justified. Report block and pair counts and lengths, species coverage, OI before and after filtering, SOG copy and missingness composition, strict single-copy counts and neighboring-setting stability. Compare members because SOG IDs can change. High OI selected by that threshold is not independent accuracy evidence. Recommend a supported, balanced and stable candidate, explain tradeoffs, and wait for the user's explicit selection. Keep all trials. Diagnostic exports are not automatically production inputs. Current scripts run individual settings and have no automatic search or recommendation scorer.

**回答（中文）**

按本 Skill 的执行规则，真实数据先做有界的参数敏感性比较。助手先提出具体候选值、
比较样本/物种对与资源预算，用户确认后试跑。WGDI 优先比较最大 gap、得分/
显著性及同源基因保留设置；再在有依据的 WGDI 结果上比较 SOI 的 OI 阈值、
最小区块基因对数，必要时单独比较 MCL inflation。不能自行扩大梯度或改生物学表示。

比较表应同时交代区块/基因对数量与长度、每物种覆盖率、过滤前后 OI、SOG 拷贝/
缺失组成、严格单拷贝数量，以及相邻参数下基因对和家族成员的稳定性。SOG 编号会变，
应比较成员；同一阈值筛出的高 OI 不能当独立准确性证据。不要只选单拷贝基因最多的
一组，也不按期望树形挑参数。

助手可以推荐覆盖较均衡、证据较充分且邻近参数结果较稳定的一组，并解释取舍；
证据不足时可以保留短名单。**推荐后必须等用户明确选择候选组，才能进入后续。**
所有试跑保留；诊断性 SOG/单拷贝统计不自动成为正式分析数据。选定后仍需 L3-02
评估，数量不足也不自动放宽。现有脚本逐组执行，尚无自动梯度搜索/推荐评分器。

具体步骤见 [WGDI/SOI 参数梯度与选择规范](../../../references/synteny-orthology.md#parameter-gradients-and-user-selected-continuation)。

### How do SOG families and strict single-copy sets enter downstream analysis?

**Question / 问题** How do SOG families and strict single-copy sets enter downstream analysis? / SOG 和严格单拷贝集合分别怎样进入下游？

**Answer (English)**

The confirmed split sends multicopy SOG families to ASTRAL-Pro and strict single-copy SOG exports to ASTRAL-IV or eligible wASTRAL. Each uses independent CDS datasets, alignment, evaluation and gene-tree inference. Preserve unique copy IDs and the gene-to-analysis-unit map. Strict sets require exactly one copy for each specified unit under the confirmed missing-data definition. wASTRAL additionally requires supported branch-length and support weights. export_sog_cds.py exports matched CDS and maps. Consult current handoff contracts for implemented boundaries and real-data acceptance.

**回答（中文）**

用户已确认：**保留多拷贝的 SOG 家族 → ASTRAL-Pro；从 SOG 提取的严格单拷贝
集合 → ASTRAL-IV / wASTRAL**。两条分别经过 L3-01 比对、L3-02 评估和L3-04基因树推断，
使用独立数据集/输出；不能把两套基因树混成一套输入。

家族路线保留各拷贝的唯一基因 ID 和 gene→分析单位映射，每个 SOG 建一棵家族树。
严格单拷贝路线核对指定分析单位每个恰有一个基因，映射校验后使用对应单位标签。
wASTRAL 还需满足所选权重模式的分支长度/支持信息要求，否则保留 ASTRAL-IV。
两条都沿用既有基因树数量/适用性检查，不为凑数自动放宽。

两条正式分支都用 **CDS** 比对/建树。`export_sog_cds.py` 已支持完整家族和严格
单拷贝的匹配CDS导出及映射；旧蛋白提取器只作诊断。当前L3-02、CDS比对与
L3/ASTRAL-Pro映射衔接边界以对应契约为准。详见[交接与实现边界](../../../references/synteny-orthology.md#confirmed-downstream-split)。

### Does the RNA route align proteins or CDS downstream?

**Question / 问题** Does the RNA route align proteins or CDS downstream? / RNA 路线后续比对的是蛋白，还是 CDS？

**Answer (English)**

The confirmed production input is genuine CDS for RNA, annotated-genome, HOG, single-copy and SOG routes. Proteins support orthology, BUSCO assessment and protein-guided alignment. Recover the same representative's translation-matched CDS, align its protein guide, then project gaps to complete original codons. Missing CDS or inconsistent IDs must be resolved. Do not substitute a different isoform, the full transcript or reverse-translated sequence. MAFFT defaults to L-INS-i, with explicit alternatives. Confirm genetic codes. Retain internal and terminal stop symbols and original CDS codons, report them, and use MAFFT --anysymbol. Do not automatically repair frameshifts or infer recoding.

**回答（中文）**

用户已确认是 **CDS**，SOG、基因组注释来源和RNA组装来源同样遵守。蛋白用于
BUSCO质量评估、OrthoFinder正交推断或共线性同源搜索；OrthoFinder内部蛋白比对
属于它自身推断过程。选定HOG/单拷贝/SOG以后，按同一代表的ID取回真实、翻译
校验一致的CDS，再交L3-01 CDS比对→L3-02评估→L3-04核苷酸基因树。缺CDS先解决，不改用整条
转录本、其他isoform或从蛋白凭空反推CDS，也不自动改走蛋白建树。
用户进一步确认CDS使用蛋白引导比对：以相同真实CDS生成蛋白guide，MAFFT比对后
将gap投影为三个核苷酸位置，取回原CDS密码子；最终仍用CDS比对进入L3-02。
MAFFT默认L-INS-i，auto等为可选方法。遗传密码表沿用明确确认的样本记录，
用户已确认内部及末端终止符/原CDS密码子全部保留，只报告、不因此排除序列，
不自动修复移码或推断重编码。MAFFT以`--anysymbol`保留guide中的`*`。
