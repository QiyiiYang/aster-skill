# Choosing inference methods for SNP data

[All topics](../comparison-guide.md) · [Current routes](../data-routes.md) · [Confirmation](../../../references/analysis-confirmation.md)

<a id="snp-faq"></a>
## Choosing inference methods for SNP data

**EN — Does a concatenated matrix require concatenation inference?** Matrix layout does not select the method. L3-03 can continue to model selection and ML/Bayesian concatenation. L4-02 can reuse an eligible matrix for CASTER or SVDquartets without prior gene trees.

**已经拼成矩阵，是否就只能用串联法？** 拼接决定数据怎样排列。选择串联法时，在 L3-03 审核矩阵后继续选模和 ML 或贝叶斯推断。选择位点法时，L4-02 可复用合格矩阵，直接比较 CASTER 和 SVDquartets 的适用条件，无需预先生成树。

**EN — When is a two-step route appropriate?** With physical coordinates and sufficiently sampled informative windows, estimate and evaluate window trees before ASTRAL-IV or eligible wASTRAL. Multicopy families use ASTRAL-Pro. Do not invent physical windows from row counts when coordinates are absent.

**何时走两步法？** 若有物理坐标，且各窗口有足够样本和信息，可按窗口建树并评估，再交给 ASTRAL-IV 或符合权重条件的 wASTRAL。多拷贝家族用 ASTRAL-Pro。缺少坐标时不能按行数虚构物理窗口。

**EN — What must be established for VCF input?** Inspect the file and upstream records, then ask about unresolved or conflicting facts. Confirm callable invariant sites, retained polymorphic states including three/four-state SNPs, multicopy exclusion and its reference-matched evidence, and heterozygote handling per sample versus whole-site removal or homozygous conversion.

**提供 VCF 后，需要补充什么信息？** 先从文件和上游记录核实[四项信息](../../../references/snp-routing.md#vcf-intake)，只询问尚未查清或有冲突的部分。

1. 保留了可调用的不变位点吗？是否只有变异记录？
2. 多态位点保留了哪些？三态、四态 SNP 是否被过滤或拆分？
3. 多拷贝区域是否已排除？使用了哪份排除 BED 或单拷贝允许区？
4. 杂合基因型是保留、按样本屏蔽、整个位点删除，还是转成纯合？

**EN — Does one heterozygous sample remove the whole column?** Homozygous recovery masks that sample-position as N and preserves other credible homozygous bases. Restoring a previously deleted whole column requires prefilter input. A general external-VCF importer is not implemented.

**一个样本杂合会删掉整列吗？** 纯合恢复时只把该样本的该位置记为 N。其他样本的可信纯合碱基保留。若上游已删掉整列，需回到过滤前的数据才能恢复。当前没有通用外部 VCF 导入器。
