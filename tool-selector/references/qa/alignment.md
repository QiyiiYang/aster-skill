# Alignment and sequence length

[All topics](../comparison-guide.md) · [Current routes](../data-routes.md) · [Confirmation](../../../references/analysis-confirmation.md)

### What are the alignment defaults and CDS rules?

**Question / 问题** What are the alignment defaults and CDS rules? / alignment 默认方法和 CDS 处理方式是什么？

**Answer (English)**

The confirmed default is MAFFT L-INS-i using --localpair --maxiterate 1000. auto, G-INS-i, E-INS-i and FFT-NS-1/2 require explicit selection. Sample count does not automatically switch methods. CDS uses protein-guided codon projection, while eligible unaligned noncoding sequences can use nucleotide alignment. Reference-coordinate mapping windows retain their existing alignment. Run the confirmed 200/300 bp prefilter before aligning unaligned loci and validate its handoff with alignment_pipeline.py. Confirm parameters, genetic codes, stop handling and resources, reusing unchanged prior confirmations. Passing alignment still requires L3-02 evaluation.

**回答（中文）**

用户已确认默认MAFFT L-INS-i（--localpair --maxiterate 1000）；也提供auto、
G-INS-i、E-INS-i和FFT-NS-1/2，需明确选择，不按样本数自动换方法。
CDS固定走蛋白引导的密码子投影，非编码未比对核酸可直接NT比对；已有参考坐标的
mapping窗口不重比对。先执行200/300 bp长度预过滤，再用L3-01 alignment_pipeline.py
消费其完整性校验后的交接。蛋白guide只供内部比对，最终建树输入保持真实CDS。
具体参数、遗传密码表、末端终止处理及资源需先确认；已确认且不变的默认/方案可复用。
比对通过仍pending L3-02质量评估，不能直接送入建树。

### How are multiple transcripts of the same gene reduced?

**Question / 问题** How are multiple transcripts of the same gene reduced? / OrthoFinder 同一基因的多个转录本怎么处理？

**Answer (English)**

Choose the longest protein/CDS representative for each gene. UTR or full-mRNA length is excluded from ranking. Keep the matched protein, CDS and source ID map together. Use explicit gene-transcript relationships. Similarity clusters do not establish genes. Retain distinct genes and genuine duplicate copies. Confirm missing relationships and tie handling. The dual input entries rank by protein length and preserve product maps.

**回答（中文）**

用户已澄清“最长”指每个基因最长的蛋白／CDS isoform，UTR／完整mRNA长度不参与排序；同步保留对应蛋白、CDS 和
来源 ID 映射。按明确的 gene–transcript 关系选择，不把 CD-HIT 相似性簇当成基因。
不同基因及真实重复拷贝分别保留，不在整个基因家族中只选最长的一个基因。
缺少基因／转录本／产物对应关系或存在等长候选时，先补齐信息和确认规则。
完整mRNA长度仅作可选证据。现有双入口按蛋白长度执行代表选择并校验匹配CDS翻译；后续按该
代表的精确ID导出CDS，而不是蛋白比对数据集。

<a id="orthofinder-sets"></a>
### How do HOG and single-copy sets support phylogeny?

**Question / 问题** How do HOG and single-copy sets support phylogeny? / OrthoFinder HOG 与单拷贝集合怎样用于建树？

**Answer (English)**

The supplied environment fixes OrthoFinder at the recorded accepted version, currently 3.2 in aster_skill_3.12, with small synthetic native acceptance and real-data acceptance pending. Runtime records the version without following new releases automatically. RNA has a formal entry, but upstream L2-01 currently supports nuclear genetic code 1, with a general adapter for nonstandard external products still absent. OrthoFinder normally infers its internal species tree. A user-selected WASTER tree can be supplied through -s after checking rooting, Newick validity, unique tips and exact analysis-unit matching. Do not root, prune or merge units without confirmation. Changing the tree requires affected HOG inference and ancestor-node identification again. HOG sets require a selected ancestor and scope, may contain multiple copies, and enter ASTRAL-Pro after family-tree inference. MCL-only early-stop output is not a HOG result. Single-copy sets require explicit copy and missing-data definitions and independent evaluation. Report retained numbers, coverage and information. If the dataset is inadequate under confirmed study-specific criteria, pause the branch and explain. No universal tree-count cutoff or automatic relaxation applies. Both coding routes use matched CDS through L3-01, L3-02, and L3-03 or L3-04.

**回答（中文）**

**EN — Must the user choose an OrthoFinder version for each run?** No. The provided environment pins 3.2 after native synthetic validation. Verify and record the installed version. Do not update it automatically.

**版本需要用户选吗？** 不需要逐次选择。用户已确认使用我们提供环境中的固定版本，
先更新到最新稳定版并完成环境验收，再冻结版本；运行时只核对和记录，不自动追随
最新版。提供的 `aster_skill_3.12` 已安装 3.2，并完成合成数据的原生小型验收；
真实研究数据仍待验收。RNA 正式入口已实现，但上游 L2-01 当前只支持标准核遗传密码 1，
非标准密码外部产物的通用适配尚未实现，见[RNA 交接](../../../references/rna-orthofinder-handoff.md)
和[环境记录](../../../references/environment.md#orthofinder-version-policy)。

**EN — Where does the OrthoFinder species tree come from?** The full run infers one by default. A user-selected external tree such as a WASTER tree must be rooted before passing it with `-s`.

**OrthoFinder 内部使用的物种树从哪里来？** 用户已确认默认由 OrthoFinder 在
完整运行中自行重建。也可推荐 WASTER 提供外部树，待用户选择后使用。
外部树通过 `-s` 提供且必须有根，见[官方参数说明](https://github.com/OrthoFinder/OrthoFinder#command-line-options)。
先确认具体树文件、定根方案和分析单元/物种标签，检查 Newick、重复 tip 及与输入
类群的精确对应；WASTER 输出不能未经检查直接视为合格的有根树。
不自行定根、裁剪或合并样本。更换树后重新推断受影响的 HOG，并按新结果识别祖先
节点，不能沿用旧节点编号。这棵内部/外部参考物种树用于 HOG 等同源关系解释，
后续仍可用以下两套数据分别重建物种树。完整运行已实现外部有根树检查与适配，
分阶段模式的限制见[输入契约](../../../references/orthofinder-inputs.md)。

两套数据均可继续，分别评估、分别建树：

- **HOG 集合**：先确认祖先节点和分析类群。HOG 不保证每物种单拷贝，保留实际
  基因拷贝，逐家族比对、建树；多拷贝基因家族树连同 gene–species 映射交给
  ASTRAL-Pro。不能将只有 MCL 分组的提前终止结果直接称为 HOG。
- **单拷贝集合**：明确单拷贝及缺失数据定义，报告评估前后基因数、物种覆盖和
  信息量，依次逐基因比对、评估、建树，再进入适用的 ASTRAL 路线。

如果适合建树的单拷贝基因太少，须说明实际保留数量及原因，明确告知用户
该数据集不适合继续预定系统发育分析，并暂停这一分支。没有通用的固定数量门槛，
应结合取样、缺失、信息量和分析目的提出具体标准并先获确认；不能自行放宽过滤、
替换集合或继续生成物种树。HOG 分支可按自身已确认的方案独立评估。

序列适用性评估和过滤归 L3-02，三层统计、逐序列缺失与 TAPER 已实现。
审核通过的比对已可交给 L3-03 串联或 L3-04 基因树，真实全链仍待验收。
L3-04 当前仅接收核酸，已确认的基因组/RNA 编码基因路线均取匹配 CDS 进入比对和建树，
蛋白保留为正交证据和CDS比对的内部guide。CDS缺失或映射不一致先暂停解决。
详见[交接契约](../../../references/rna-orthofinder-handoff.md)。

### Should the first prealignment length filter use 200 or 300 bp?

**Question / 问题** Should the first prealignment length filter use 200 or 300 bp? / alignment 前首次长度预过滤选 200 bp 还是 300 bp？

**Answer (English)**

Ask the user to choose 200 bp as the more permissive option or 300 bp as the stricter option. Remove only individual sample-locus records below the selected effective length. Equality passes. Do not preselect either choice. Reuse an unchanged confirmed plan when available. A grass phylogeny used a per-sample trimmed-sequence threshold below 200 bp with a separate whole-alignment threshold below 500 bp. The T-BAS MAFFT workflow offers a below-300 bp option. These are distinct from amino-acid, whole-alignment and relative-length rules. Confirm the effective-length definition, such as ACGT count for homozygous mapping outputs. Invariant bases count. A padded physical span is not effective length or shared coverage. Count distinct remaining samples and block loci with fewer than four. Other occupancy criteria require confirmation. Prealignment filtering only permits alignment. Mapping windows keep their existing coordinate alignment and are assessed in L3-02. Post-trimming length filtering requires a separately confirmed plan.

**回答（中文）**

未比对序列进入alignment之前，必须先做一次逐样本/位点长度预过滤。
首次过滤必须先向用户提供两档选择，并等待明确回复：

- **200 bp，较宽松**：排除有效长度 <200 bp 的样本序列，保留更多200–299 bp片段。
- **300 bp，较严格**：排除有效长度 <300 bp 的样本序列，同时排除200–299 bp片段。

不预选、不自动采用其中一档；同意提供这两个选项不等于已经选定实际分析阈值。
助手可结合保留率、共享覆盖和信息量推荐，但由用户决定。已有明确确认且数据范围、
定义及方案不变时可复用，不重复询问。阈值恰好相等的序列通过这一项长度检查。

两档都有实践依据，没有统一的科学硬下限：禾本科核系统发育研究按样本剔除修剪后
<200 bp序列，另以<500 bp过滤整个比对，见[研究Methods](https://doi.org/10.1111/nph.20263)；
[T-BAS多位点MAFFT工作流](https://tools.cifr.ncsu.edu/mafft)提供可选<300 bp短序列过滤。
不能把整比对长度阈值、蛋白aa长度或相对长度条件当作这里的逐样本bp门槛。

预过滤阶段已确认在alignment之前；仍需确认有效长度定义。对当前纯合mapping输出，可提出按ACGT数计长、
不计N/gap的方案；不变碱基计入，长度不等于信息位点数或样本间共享覆盖长度。
该定义仍需实际分析确认，不能直接用包含N填充的窗口总跨度代替。

只排除该样本在该基因/窗口的短序列，不据此全局删样本或因一个短样本删除整位点。
重新统计后少于4个不同样本才整位点排除；同一样本多个拷贝不重复计数。
其余样本数条件仍待用户明确，不自动继承80%占有率。详见
[L3-02契约](../../../references/pipeline-L3-02-sequence-evaluate.md)。
L3-01的[长度预过滤接口](../../../references/pipeline-L3-01-alignment.md)已提供
独立核酸预过滤接口（模块说明以源码/发布包的对应入口为准）；L3-02已实现统计与逐序列过滤入口，具体交接以当前契约为准。
预过滤通过只允许进入比对，不等于适合建树。已有参考坐标的mapping窗口不重比对，
初始长度筛查留在L3-02；修剪后是否再用相同长度阈值过滤，另行确认方案。
