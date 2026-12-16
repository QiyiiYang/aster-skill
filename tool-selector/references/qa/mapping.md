# Mapping and representation

[All topics](../comparison-guide.md) · [Current routes](../data-routes.md) · [Confirmation](../../../references/analysis-confirmation.md)

### Why were the three ref-mapping recovery modes removed?

**Question / 问题** Why were the three ref-mapping recovery modes removed? / ref-mapping 为什么不再保留三种序列恢复方式？

**Answer (English)**

The confirmed strategy masks each heterozygous GT only in that sample and restores credible homozygous genotypes. genotype_random, genotype_iupac and angsd_random are removed. The current path uses bcftools all-site, multiallelic calling, quality/depth checks and homozygous recovery without random seeds. Unreliable low-depth positions remain N. Retain invariant and three/four-state sites without biallelic or MAF restrictions. For example, AA, CC and GG samples form a valid three-state site. A fourth AC sample becomes N while the other bases remain. Multicopy exclusion requires a matching reference-specific exclusion BED or single-copy allowlist, provenance and hashes. Depth, multimapping, heterozygosity and three-state variation alone do not prove copy number. Remove obsolete representation, seed and ANGSD configuration and add copy_evidence. Do not resume old results as if generated under the new policy.

**回答（中文）**

用户已确认所有杂合GT在对应样本置N，只恢复可信纯合GT。因此原来的
genotype_random与genotype_iupac失去区别；angsd_random也不再作为平行入口。
当前统一为bcftools全位点、多等位调用→质量/深度过滤→可信纯合恢复，无随机种子。
低覆盖而无法可靠判型的位置保留N，不自动切换方法或把缺失当参考。

**EN — Can a multiallelic site contain only homozygous genotypes?** Yes. AA, CC and GG give three states across individuals. Mask AC as N for its sample alone. Keep credible homozygotes and invariant sites without a biallelic or MAF cutoff.

**三态/四态位点与杂合是否矛盾？** 不矛盾。三名个体分别为AA、CC、GG，
该位置有三种核苷酸状态，但各自均纯合，应保留。某个体为AC时，只将该个体
该位置置N，其他个体的可信纯合碱基保留。不变位点也保留，不设置双等位/MAF限制。

**EN — How are multicopy regions excluded?** Request an exclusion BED or single-copy allowlist for the exact reference and record its source and hash. Depth, ambiguous mapping, heterozygosity and three or four alleles alone cannot establish copy status.

**如何排除多拷贝？** 必须由用户提供精确参考对应的多拷贝排除BED或单拷贝允许区
及来源说明；据此屏蔽坐标，并保留证据/哈希。高深度、多重比对、杂合只能提示风险，
不能代替经过确认的拷贝证据，也不能把三态/四态直接当成多拷贝证据。

旧配置中的representation、seeds和ANGSD工具需移除，补copy_evidence后使用新输出，
不把旧结果当作新策略续跑。具体输入确认见[mapping-intake.md](../../../references/mapping-intake.md)。

### Does CASTER need an alignment first?

**Question / 问题** Does CASTER need an alignment first? / CASTER 之前需要先 align 吗？

**Answer (English)**

Yes. Use the appropriate HAL, MAF or aligned-FASTA entry and verify eligibility. WASTER can be evaluated separately when no multiple alignment exists.

**回答（中文）**

需要。已有 HAL、MAF 或对齐 FASTA 时从相应入口开始，见 [WGA 问答](wga.md#wga-faq)。没有多序列比对时可另行评估 WASTER。

### Can trees from different reference systems be combined?

**Question / 问题** Can trees from different reference systems be combined? / 不同参考体系的基因树能合并建树吗？

**Answer (English)**

The historical note suggests testing combination above 80% coverage. This is a proposal requiring confirmed locus identity, labels, copy representation, reference compatibility and missing-data criteria. Coverage alone is insufficient. Multicopy families can enter eligible ASTRAL-Pro analyses. The recorded dating recommendation uses single-copy ASTRAL-IV evidence and requires a separate dating model and calibration plan.

**回答（中文）**

历史示例在覆盖率 >80% 时建议尝试合并。仍需确认位点身份、标签、拷贝表示、参考兼容性和缺失规则。含多拷贝的低拷贝家族可评估 ASTRAL-Pro。历史定年建议采用 ASTRAL-IV 的单拷贝证据，还需单独确认定年模型和校准方案。

### How should polyploid data be represented?

**Question / 问题** How should polyploid data be represented? / 多体类群（多倍体）数据怎么处理？

**Answer (English)**

Confirm ploidy, phasing, allele or homeolog assignments and the intended analysis unit. The historical suggestion to select any two alleles is not an established preprocessing rule and must not be executed automatically. Use a method-compatible, explicitly approved representation with its assumptions recorded.

**回答（中文）**

先确认倍性、相位、等位基因或亚基因组对应关系，以及分析单位。历史上“随便取两条等位基因”的建议不能作为自动预处理规则。采用符合目标方法假设、经用户明确确认的表示。
