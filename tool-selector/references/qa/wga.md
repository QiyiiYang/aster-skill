# Whole-genome alignment

[All topics](../comparison-guide.md) · [Current routes](../data-routes.md) · [Confirmation](../../../references/analysis-confirmation.md)

## WGA FAQ

For conceptual questions, answer directly in the [selected language](../../../references/bilingual-interaction.md). For parameter selection, consult [parameter advice](../../../parameter-advisor/wga.md). For concrete analysis, use [intake](../data-routes.md#wga-intake).

用户只问概念时，按用户语言直接回答一次。需要选参数时转到[参数建议](../../../parameter-advisor/wga.md)，准备具体分析时回到[数据入口](../data-routes.md#wga-intake)。

### Is gene annotation required for chromosome-level assemblies?

**Question / 问题** Is gene annotation required for chromosome-level assemblies? / 已经有染色体级组装，还要做基因注释吗？

**Answer (English)**

Suitable assemblies can enter whole-genome alignment directly. Confirm whether labels represent assemblies, haplotypes or subgenomes, review soft masking and prepare a rooted guide tree with appropriate lengths. Progressive Cactus aligns related genomes, reconstructs ancestors and connects branches progressively. With GFF3, an independent coding route selects longest protein/CDS representatives, runs OrthoFinder and WGDI/SOI, then aligns matched CDS.

**回答（中文）**

全基因组比对可以从合适的组装直接开始。先确认每个标签对应的组装、单倍型或亚基因组，检查重复序列软屏蔽，准备带枝长的有根引导树。Progressive Cactus 先对近缘基因组做比对和祖先重建，再逐步连接不同分支。已有 GFF3 时，还可独立走最长蛋白或 CDS 代表转录本、OrthoFinder HOG、WGDI/SOI 和 CDS 比对路线。

### Which route should be used for genome FASTA?

**Question / 问题** Which route should be used for genome FASTA? / 只有基因组 FASTA，应该走哪条路线？

**Answer (English)**

Present the four genome routes and their products. WASTER can provide a preliminary or guide tree. Coding-gene questions with suitable GFF3 can use OrthoFinder, WGDI and SOI with CDS and separate single-copy/multicopy branches. Without annotation, ROADIES is a recommended species-tree option when random sampling is acceptable. Use coordinate-preserving alignment for chromosome-local questions and physical windows.

**回答（中文）**

先看[四条路线](../data-routes.md#genome-fasta)各自的产物。快速初步树或引导树可选 WASTER。研究编码基因且有合适的 GFF3 时，推荐 OrthoFinder + WGDI + SOI。后续对匹配的 CDS 做比对，按单拷贝和多拷贝分别建树。缺少注释、以物种树为目标并接受随机抽样时，优先推荐 ROADIES。需要定位染色体上的拓扑差异时选择坐标比对。

### When should Cactus, MULTIZ or ROADIES be used?

**Question / 问题** When should Cactus, MULTIZ or ROADIES be used? / Cactus 和 MULTIZ 怎么选？什么情况下适合 ROADIES？

**Answer (English)**

Cactus provides coordinate-preserving alignment for regional analyses and physical windows. MULTIZ/ROAST can combine suitable reference-based pairwise alignments, and the skill prepares its guide tree. ROADIES samples genome fragments, searches homologs, allows copies and summarizes local trees with ASTRAL-Pro. Fragments can overlap or be noncoding. Review sampling stability. Its sampled local alignments are not a continuous WGA coordinate resource.

**回答（中文）**

如果要保留连续坐标、分析基因组不同区域或做物理取窗，优先考虑 Cactus。已有相对指定参考的配对比对时，可考虑 MULTIZ/ROAST，当前 Skill 为它生成引导树。只需从多份组装推断物种关系、希望减少对注释和引导树的依赖时，可选 [ROADIES](../../../references/roadies.md)。它从基因组抽样片段，搜索同源序列，允许多拷贝，最后用 ASTRAL-Pro 汇总局部树。抽样片段可能重叠，也可能来自非编码区。结果需要检查抽样稳定性。需要参考坐标时不能把这些局部片段当作连续 WGA。

#### ROADIES iteration

**EN — Does ROADIES infer a tree in every iteration?** Each round estimates local trees for newly sampled fragments, adds their copy maps to accumulated local trees and reestimates the species tree using ASTRAL-Pro. Earlier species trees do not constrain later topology.

**ROADIES 每轮都会重新建树吗？** 每轮对新抽取的片段估计局部树，然后合并历轮局部树列表及拷贝对应关系，用 ASTRAL-Pro 重新估计物种树。前几轮的局部树会复用。没有拼接片段序列，也不把上一轮的物种树固定为骨架。

**EN — When does ROADIES stop?** With 250 initial fragments, the first four rounds add 250, 250, 500 and 1,000 fragments if the run continues. Filtering affects how many trees survive. The [reviewed script](https://github.com/TurakhiaLab/ROADIES/blob/main/workflow/scripts/converge.py#L463-L472) measures the fraction of internal species-tree branches meeting the local PP threshold (default 0.95). It stops at 100%, or from round two when the absolute change is less than one percentage point. This version allows up to nine rounds. Check the installed version.

**什么时候停止？** 以初始 250 个片段为例，若继续运行，前四轮分别新增 250、250、500、1,000 个片段。实际成树数受过滤影响。[原生脚本](https://github.com/TurakhiaLab/ROADIES/blob/main/workflow/scripts/converge.py#L463-L472)统计物种树内部枝中 local PP 达到阈值的比例，默认阈值为 0.95。比例达到 100% 可立即停止。从第二轮起，相邻两轮比例的绝对差小于 1 个百分点也会停止。该版本最多运行 9 轮。请依实际版本核对。

**EN — Does stopping establish topological stability?** The same high-support fraction can describe different branches. Report the stopping reason and compare focal relationships, support and adjacent-round topological distances separately. Native stopping alone does not establish convergence.

**停止是否说明拓扑稳定？** 同样比例的高支持内枝可能对应不同分支。报告停止原因，建议另行比较关键类群关系、支持度和相邻轮次的拓扑距离。单轮运行不能据此宣称收敛。

### Why review Cactus preprocessing after RepeatMasker?

**Question / 问题** Why review Cactus preprocessing after RepeatMasker? / 做过 RepeatMasker，为什么还要问 Cactus 预处理？

**Answer (English)**

Soft masking marks repeat bases in lowercase while retaining sequence. Cactus can additionally mask high-frequency sequence internally. Verify the input masking provenance and actual configuration. Compare coverage and repeat composition before proposing further masking.

**回答（中文）**

软屏蔽用小写标记重复碱基，保留原始序列。Cactus 还可能在内部做高频序列屏蔽。应核实输入 mask 来源和实际配置。重复区覆盖偏低时，先比较处理前后的覆盖和重复组成，不能仅凭小写比例判断需要再次屏蔽。

### How can guide trees be prepared for Cactus and MULTIZ?

**Question / 问题** How can guide trees be prepared for Cactus and MULTIZ? / 没有引导树怎么办？Cactus 和 MULTIZ 能共用一棵树吗？

**Answer (English)**

WASTER topology followed by fixed-topology ML branch-length estimation is a recommended entry. A reviewed BUSCO single-copy analysis is another candidate. Both aligners can share reviewed relationships, but Cactus requires appropriate substitutions-per-site lengths and separate review of SNP-panel distances. ROAST uses a binary topology. Ask the user how to resolve polytomies. See the guide-tree contract.

**回答（中文）**

可优先用 WASTER 获取拓扑并固定拓扑估计 ML 枝长，也可从已筛选的 BUSCO 等单拷贝基因获得候选树。两条路线可以共用经过审阅的类群关系。Cactus 需要核实每位点替换数尺度，SNP 面板估计的距离要单独审查。ROAST 只取二叉拓扑，遇到多分叉先请用户决定。详见[引导树准备](../../../references/wga-guide-tree.md)。

### Does a guide tree determine the final tree, and must the reference be an outgroup?

**Question / 问题** Does a guide tree determine the final tree, and must the reference be an outgroup? / 引导树会决定最终物种树吗？参考基因组必须是外群吗？

**Answer (English)**

The guide controls progressive alignment order, while its lengths affect search and ancestor reconstruction. Downstream inference uses the alignment, which can carry guide-related bias. Propose alternative reasonable guides for disputed relationships when needed. The export reference defines coordinates. Outgroup, guide root and export reference can be selected separately.

**回答（中文）**

引导树决定渐进比对的顺序，枝长影响序列搜索灵敏度和祖先重建。下游物种树仍由比对证据估计，引导偏倚可能通过比对传递。对关键争议分支可提议比较不同合理引导树。导出参考提供坐标轴，不承担定根作用。外群、引导树根、导出参考可分别选择。

### Why convert HAL to MAF, and what if MAF already exists?

**Question / 问题** Why convert HAL to MAF, and what if MAF already exists? / 已有 HAL，为什么还要 hal2maf？已有 MAF 呢？

**Answer (English)**

HAL stores genomes, ancestors and their relationships. hal2maf exports alignment columns relative to a selected reference. cactus-hal2maf orchestrates chunks, calls, normalization and merging. A different reference can usually be exported again from HAL. A compliant existing single MAF can enter audit directly. FASTA without provenance cannot reconstruct removed genomic intervals.

**回答（中文）**

HAL 保存多个基因组、祖先及其对应关系。底层 `hal2maf` 按选定参考取出比对列，`cactus-hal2maf` 负责分块、调用、规范化和合并。改变参考通常只需从 HAL 重新导出。已有合规 single MAF 可直接进入审计。只有 FASTA 时，应先核实原始坐标和来源，不能逆推出被删区间。

### How is paralogy risk reduced before CASTER?

**Question / 问题** How is paralogy risk reduced before CASTER? / 跑 CASTER 前怎样减少旁系同源干扰？

**Answer (English)**

Confirm the biological unit of each row. --noAncestors removes ancestors, --onlyOrthologs limits the reference projection, --noDupes controls traversal along paralog edges and must actually reach the underlying command, and --outType single heuristically chooses one row per species per block. None alone establishes biological single copy. Audit strand-normalized original coordinates across the complete MAF and stop handoff if bases are reused. A query base at position 100 can appear in two individually valid blocks. AlnFilter2 examines local gap patterns and does not resolve copy assignment.

**回答（中文）**

先确认各行代表的生物学单位，再分别检查下列问题。

| 问题 | 工具或检查 | 仍需注意 |
|---|---|---|
| 要不要祖先行 | `--noAncestors` | 去掉祖先行不会消除拷贝 |
| 是否只投影相对参考的直系同源关系 | `--onlyOrthologs` | 可能存在共同直系同源拷贝 |
| 遍历 HAL 时是否沿旁系同源边移动 | `--noDupes` | 核实外层是否真正传给底层 |
| 同一块中一个物种出现多行 | `--outType single` | 以启发式规则择一，不能证明生物学单拷贝 |
| 同一原始碱基出现在不同块 | 对整个输入 MAF 做正反链统一坐标审计 | 若有复用则停止交接，回查导出、样本表示和参考范围 |

例如某条 query 的第 100 位在两个块中各出现一次，两个块都能满足每物种一行。只有跨块核对才能识别这类复用。AlnFilter2 检查局部缺口模式，不能解决拷贝归属。

### What does AlnFilter2 with window 10, step 1, max_gap 1 and max_pos 1 remove?

**Question / 问题** What does AlnFilter2 with window 10, step 1, max_gap 1 and max_pos 1 remove? / 10 列、步长 1、max_gap=1、max_pos=1 到底会删什么？

**Answer (English)**

A column exceeds the first threshold when at least two present sequences contain gap or N. A second distinct excessive pattern event in the 10-column window exceeds the event threshold. A continuous four-column shared gap can count once and survive. Two shared gaps separated by a normal column count twice and delete the whole window, including unaffected rows. A changed set of missing rows can also create another event. Absent species are not filled as gap rows. Blocks shorter than the window remain and are reported separately. This filter does not mask only the affected sample.

**回答（中文）**

先在每一列看有多少条在场序列是 gap 或 N。两条及以上才超过第一个阈值。再看窗口里有几个连续的超限模式，第二个事件才超过窗口阈值。下例用四个样本演示。

```text
             连续同一模式      两段分开的模式
A            AAAAAAAAAA        AAAAAAAAAA
B            AA----AAAA        AA--A-AAAA
C            AA----AAAA        AA--A-AAAA
D            AAAAAAAAAA        AAAAAAAAAA
```

左侧 B、C 连续缺失四列，计一次，保留。右侧缺失被正常列隔开，计两次，整个 10 列窗口连同 A、D 一起删除。相邻列若由 B、C 缺失变成 C、D 缺失，也可能计两次。缺席整个块的物种不补 gap。短于窗宽的块原样保留并单列报告。该方法不做单样本局部屏蔽。

### Is stricter filtering always better, and how should reports be read?

**Question / 问题** Is stricter filtering always better, and how should reports be read? / 过滤越严格越好吗？如何读过滤报告？

**Answer (English)**

Review the removed and retained regions, species coverage, gap-pattern evidence and the selected biological objective. Stronger filtering can remove useful signal. Use matched source records to interpret removed fractions, retain provenance and let the user confirm a concrete plan before continuation.

**回答（中文）**

先看被删除的区域是否确有比对异常，再看外群和各分支的覆盖损失。真实长 indel、高变异和低覆盖各有不同来源。一个五物种试验中，758,615 列有 460 列短块直通，758,155 列进入可检测块，删去 76,584 列，最终保留 682,031 列。保留率 89.90% 只描述这次抽样，不能用作其他数据的达标线。该试验额外统计的 403,162 列有至少四个物种提供 A/C/G/T，其中也可能有不变位点。

### Can export chunks, local filtering windows and physical tree windows use the same length?

**Question / 问题** Can export chunks, local filtering windows and physical tree windows use the same length? / 导出分块、局部滑窗、建树窗口能共用同一个长度吗？

**Answer (English)**

They have different units and purposes. Export chunks allocate reference bases, AlnFilter2 scans alignment columns within MAF blocks, and physical windows use original reference coordinates. Reference-gap columns have no independent reference-base coordinate. Adjacent FASTA columns can be distant in the genome after filtering. Check mappings for physical windows and pair distances.

**回答（中文）**

三者单位和目的各异。导出分块以参考碱基分配计算，AlnFilter2 按单个 MAF 块中的比对列查错，建树窗口按原参考基因组物理坐标取样。参考 gap 没有单独的参考碱基坐标，过滤也可能让相邻 FASTA 列隔着很长的基因组区间。物理窗口和 pair 距离必须核对映射。

### Do CASTER and window trees share missingness rules?

**Question / 问题** Do CASTER and window trees share missingness rules? / CASTER 和窗口树是否用同一套缺失率过滤？

**Answer (English)**

They may share an audited, confirmed alignment. CASTER-site does not automatically inherit per-locus 200/300 bp, 50% missingness or TAPER rules. The CASTER study's local coverage exclusion served specific visualization and testing. CASTER-pair additionally requires phase, distance and model checks. Window trees evaluate each sample within its window, then count valid species. Fewer than four species blocks the window-tree route. A bird-study rule removing samples shorter than half the window median uses a different denominator from alignment-column missingness. The physical-window module compares confirmed configurations and exports the selected FASTA. A 1,000 bp physical window retaining 700 reference bases plus 20 reference-gap columns has 70% reference coverage and 720 alignment columns. Without matched MafFilter records, the reason for the remaining 300 bp is unknown. Fixed, spaced, sliding and best-subwindow schemes have distinct sampling properties. Best-subwindow selection favors high ACGT coverage. Review counts, occupancy, information and sample effects. Overlapping windows are not independent replicates, and the highest retention does not automatically win.

**回答（中文）**

两者可以共享通过坐标审计、经确认的比对。CASTER-site 可利用存在缺失的全基因组数据，不自动套用按基因的 200/300 bp、50% 缺失或 TAPER 规则。[CASTER 论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC12038793/)中的局部低覆盖排除用于特定可视化和检验。CASTER-pair 还需核查相位、距离和模型。

窗口树单独评估每个样本在窗口内的有效长度，再计有效物种数。少于四个物种的窗口不能进入该窗口树路线。可讨论[鸟类研究](https://www.nature.com/articles/s41586-024-07323-1)中低于窗口序列长度中位数一半的样本筛选方法，注意分母与按比对总列数计算缺失率不同。[物理窗口模块](../../../references/wga-windows.md)可比较多组参数并单独导出用户确认的 FASTA。

**EN — Why do physical width, reference coverage and alignment length differ?** A 1,000 bp interval with 700 retained reference bases and 20 reference-gap columns has 70% reference coverage and 720 aligned columns. Without matching MafFilter records the other 300 bp cannot be attributed to filtering. Missingness uses alignment columns, while reference coverage measures physical coverage.

**为什么物理窗宽、参考覆盖和比对长度不一样？**

例如参考区间 1,000 bp，其中只有 700 bp 留在比对中，另有 20 列参考 gap 归入这个窗口。物理宽度仍是 1,000 bp，参考覆盖 70%，实际比对为 720 列。若没有相匹配的 MafFilter 记录，无法判断余下 300 bp 中多少被滤去。缺失率按实际比对列计算，参考覆盖率单独限制大片空白。

**EN — How should window schemes and filtering be compared?** Fixed, spaced, sliding and coverage-selected windows answer different sampling questions. Review pass counts, occupancy, informative sites and sample effects. Best-coverage selection can bias coverage. Overlapping windows are not independent replicates. Do not automatically select maximum retention.

**怎样选窗和比较过滤强度？**

固定窗按相邻区间取样，间隔窗在窗口间留空，滑窗用于局部变化诊断。择优窗在指定搜索段内选 A/C/G/T 覆盖最高的一段，可能偏向高覆盖区域。比较时查看各组保留数、通过比例、占有率和信息位点分布，并核对受影响样本。不能把重叠窗当作独立重复，不能自动选通过数最多的一组。
