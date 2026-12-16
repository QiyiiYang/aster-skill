# Trigger Phrases

Full trigger phrase lists for ASTER skill routing. SKILL.md contains only the core routing logic; this file provides detailed triggers for each sub-skill.

## Tool Selector

- Which tool should I use for these data? / How do I infer a species tree? / 我有一组数据该用什么工具？/ 怎么得到物种树？
- I have WGA/gene trees/raw reads, which ASTER tool / which pipeline to use
- Which phylogenetic method suits animals, plants, fungi or bacteria? / 动物、植物、真菌或细菌建树用什么方法？
- species tree from XX for animals/plants/fungi
- How do I handle plant gene families or multicopy genes? / 植物基因家族或多拷贝基因怎么处理？
- How do CASTER and ASTRAL differ? / How do CASTER-site and CASTER-pair differ? / CASTER 和 ASTRAL 怎么选？/ site 和 pair 有什么区别？
- Can ASTRAL use fewer than 50 trees? / Can WASTER use deep reads? / Can Dstar handle polyploids? / 少于50棵树能用ASTRAL吗？/ WASTER能用深测序吗？/ Dstar能处理多倍体吗？
- What preprocessing and alignment does CASTER require? / How is paralogy reviewed? / CASTER之前需要怎样处理、比对和检查旁系同源？
- How do WASTER and wASTRAL differ? / How do Pro2 and Pro differ? / WASTER与wASTRAL、Pro2与Pro有什么区别？
- What if concatenation and ASTRAL disagree? / 串联和ASTRAL拓扑冲突怎么办？
- Can trees from different reference systems be combined? / 不同参考体系的基因树能合并吗？
- How are polyploid or highly incomplete data handled? / 多倍体或缺失严重的数据怎么处理？

## Error Doctor

- ASTER error / ASTRAL error / CASTER error / WASTER crash / ASTER、ASTRAL或CASTER报错，WASTER崩溃
- I received this error running ASTRAL or CASTER. / 运行ASTRAL或CASTER时出现这个错误。
- Why are ASTRAL lengths -1? / Why are there duplicate semicolons or unbalanced parentheses? / ASTRAL枝长为什么是-1？/ 为什么有双分号或括号不匹配？
- `stod` crash / `std::invalid_argument: stod`
- Empty FASTA file / Invalid list format / FASTA文件为空或列表格式错误
- Slurm Illegal instruction / Illegal instruction on compute node
- Missing samples in ASTRAL output / Gene-tree concordance below 33% / ASTRAL输出缺样本或一致性低于33%
- WASTER failed or produced no visible tree. / WASTER运行失败或看不到输出树。

## Parameter Advisor

- How should this parameter be set or interpreted? / 这个参数怎么设置或理解？
- What do -t and --gene-only do? / How do -g and -c differ? / -t和--gene-only是什么？/ -g与-c有什么区别？
- How many threads? / Insufficient memory / CASTER above 700 GB / 线程数怎么设？/ 内存不足或CASTER超过700GB
- What are ASTRAL length units, localFP and quartet scores? / Can they estimate divergence times? / ASTRAL枝长、localFP和quartet score怎么理解？/ 能定年吗？
- Do gene trees need lengths? / What is an informative SNP? / Why is localFP absent without --gene-only? / 基因树需要枝长吗？/ 什么是信息SNP？/ 不加--gene-only为何没有localFP？
- Can CASTER-pair scores be interpreted as ILS proportions? / What does --chunk mean? / CASTER-pair得分能解释为ILS比例吗？/ --chunk是什么？
- What errors does TAPER detect, and what are its limitations? / TAPER能检测哪些错误，有什么局限？
- Should a large tree use bootstrap? / How are lengths estimated without ASTRAL-IV? / 大树要跑bootstrap吗？/ 不用ASTRAL-IV怎么估枝长？

## Pipeline Templates

- Give me an end-to-end raw-data-to-species-tree workflow. / 给我原始数据到物种树的完整流程。
- Complete pipeline from raw reads to species tree
- How do gene trees lead to a species tree? / How is WGA performed? / 怎么从基因树得到物种树？/ 全基因组比对怎么做？
- How do I identify multicopy families and prepare the mapping file? / 多拷贝家族怎么鉴定，mapping文件怎么准备？
- CASTER gives topology only. / How can the WASTER SNP matrix be reduced? / CASTER只有拓扑怎么办？/ WASTER的SNP矩阵怎么精简？
- How can I distinguish ILS and introgression behind conflict? / 如何区分冲突中的ILS和渐渗？
- Gene-tree quality varies. / Can trees using different models be combined? / 基因树质量不一怎么办？/ 不同模型的树能合并吗？
- How do I investigate long-branch attraction or use nw_ed? / 如何检查长枝吸引或使用nw_ed？

## Writing Assistant

- How do I write methods and cite ASTRAL? / 方法部分怎么写，ASTRAL怎么引用？
- Which journal or preprint venue fits? / What about Frontiers, MDPI or bioRxiv? / 投稿期刊或预印本平台怎么选？
- Which ASTRAL-IV paper and citation format should I use? / ASTRAL-IV引用哪篇论文、什么格式？

## Environment Setup Wizard

Route setup and audit requests to the [Environment Setup Wizard](../environment-setup-wizard/README.md).

- Set up only what this route needs. / 只搭建当前路线所需的环境。
- Check my existing installation without changing it. / 检查已有环境，不做改动。
- Prepare the complete environment on our cluster. / 在我们的集群上搭建完整环境。
- Can I reuse a module, venv or standalone tool? / 可以复用 module、venv 或独立安装的软件吗？

- ASTER compilation or installation failed. / How do I install CASTER? / ASTER编译安装失败或CASTER怎么安装？
- Does failed asterisk compilation affect other tools? / asterisk编译失败会影响其他工具吗？
- How do Linux, macOS, Windows and server installations differ? / Linux、macOS、Windows和服务器怎么安装？
- Slurm Illegal instruction / Unsupported compute-node CPU instructions / Slurm报Illegal instruction或计算节点指令集不支持
