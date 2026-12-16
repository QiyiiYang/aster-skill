# Response language

Use one language per reply by default. Apply this rule to explanations, questions, options, confirmations, progress, diagnostic reports and recovery advice.

1. Honor the user's explicit language preference. Show multiple language versions only when explicitly requested.
2. For a Chinese request, reply in Chinese. For an English request, reply in English. For other languages, use English or translate the English material into the user's language.
3. For mixed text, follow the language of the actual request. Ignore pasted logs, quoted material, filenames, commands and tool names when inferring it. For a short ambiguous follow-up, retain the conversation language.

English and Simplified Chinese examples below and in other guides are alternative references. Select one phrasing and omit language labels. Check both sources when details differ and keep all applicable conditions, evidence, uncertainty and consequences in the chosen language. Preserve commands, flags, IDs, paths, scientific names, numbers, units and machine-readable field names. Maintained documentation, headings, code comments and CLI diagnostics remain in English.

Apply this to input selection, biological assumptions, references, sample inclusion, thresholds, methods, resources and reruns. Read the relevant comparison Q&A and module contract. Examples do not add requirements or override confirmed decisions.

## Questions and choices

- **EN** Which input files, samples and sample-to-species mapping should this analysis use?
  **中文** 本次分析使用哪些输入文件、样本和样本到物种的对应关系？
- **EN** Which reference, target set or BUSCO lineage should be used? Please confirm its exact version and applicable scope.
  **中文** 使用哪份参考、靶标集合或 BUSCO lineage？请确认具体版本和适用范围。
- **EN** For the initial per-sample length filter, choose 200 bp, excluding sequences shorter than 200 bp, or 300 bp, excluding sequences shorter than 300 bp. Which effective-length definition should be used?
  **中文** 首次逐样本长度过滤选择 200 bp（排除短于 200 bp 的序列），还是 300 bp（排除短于 300 bp 的序列）？有效长度采用哪种计算口径？
- **EN** Are callable invariant sites, biallelic sites and sites with three or four alleles retained? Which evidence establishes multicopy exclusion, and how were heterozygous genotypes handled?
  **中文** 是否保留可调用的不变位点、二态位点及三态或四态位点？多拷贝排除依据是什么，杂合基因型如何处理？
- **EN** Do you select TAPER with the listed settings or trimAl with an explicitly specified method? Review the expected masking or column removal before confirming.
  **中文** 选择所列参数的 TAPER，还是明确指定方法的 trimAl？请先审核预期的序列屏蔽或列删除方式再确认。
- **EN** Which model selector and downstream inference engine should be used? Please confirm candidate models, criterion, support method and search settings in the proposed configuration.
  **中文** 选择哪种替换模型选择工具和下游建树引擎？请确认方案中的候选模型、准则、支持度方法和搜索设置。
- **EN** Does the proposed CPU, memory, time, scratch, scheduler and persistent-output configuration fit this run?
  **中文** 拟用的核数、内存、时限、暂存盘、调度器和持久输出配置是否适用于本次运行？

## Answers and confirmation summaries

Give the complete answer once in the selected language. Preserve the evidence behind each recommendation.

**EN** Credible heterozygous genotypes are masked as N only in the affected sample at that coordinate. Credible homozygous bases in other samples are retained. Triallelic or tetra-allelic variation across samples does not by itself establish multiple genomic copies.

**中文** 可信杂合基因型只在对应样本的该坐标屏蔽为 N，其他样本的可信纯合碱基保留。样本间出现三态或四态变异，本身不能证明存在多个基因组拷贝。

When preparing execution, summarize confirmed choices, unresolved items and proposed parameters once in the selected language. Reuse applicable prior confirmations. Do not ask the examples above again when their answers are already established. Follow [analysis confirmation](analysis-confirmation.md) before any dependent analysis.
## Decision prompts by stage

Use only the rows relevant to unresolved decisions. Replace the bracketed fields with reviewed values. Keep the option order identical. When a decision depends on evidence, include the evidence and its limitations in the selected language.

| Stage | English | 简体中文 |
|---|---|---|
| Routing | Which result do you need, a preliminary tree, local histories, a species tree from assemblies or a coding-gene analysis? | 你需要初步树、局部演化历史、由组装直接推断的物种树，还是编码基因分析？ |
| WASTER | Which reference genomes and representative samples should enter mode 2? If neither reference genomes nor relationship priors are available, confirm the random selection plan and seed. | 哪些参考基因组和代表样本进入 mode 2？若既无参考基因组也无亲缘先验，请确认随机选择方案和种子。 |
| Sample review | Based on [report], should [sample] enter the backbone, be deferred for combined placement, or be omitted from this run with its data retained? | 根据 [report]，将 [sample] 纳入骨干、暂缓至合并放置，还是本轮不分析并保留原数据？ |
| RNA and mapping | Confirm [library type], [strandedness], [ploidy], [pooling] and the QC evidence applicable to this input. | 请确认该输入适用的 [library type] 文库类型、[strandedness] 链特异性、[ploidy] 倍性、[pooling] 混池状态和质控证据。 |
| Targets | Which exact target FASTA, lineage or region set should we use? Please confirm its source and version. | 使用哪份靶标 FASTA、谱系库或区域集合？请确认来源和版本。 |
| Orthology | Select full or core_assign. For core_assign, confirm the core samples and ordered expansion batches. | 请选择 full 或 core_assign。使用 core_assign 时，请确认核心样本及各扩展批次的顺序。 |
| Synteny | Which WGDI/SOI parameter set should continue after reviewing [comparison]? Use families, strict single-copy groups or both? | 看过 [comparison] 后，选择哪组 WGDI/SOI 参数？后续使用家族集、严格单拷贝集，还是两者都用？ |
| Alignment | Confirm the sequence type and alignment method. For CDS, confirm each genetic code and whether to retain or strip the terminal stop during alignment. | 请确认序列类型和比对方法。对于 CDS，请确认各样本的遗传密码表，以及比对时保留还是移除末端终止密码子。 |
| WGA | Confirm the guide, reference, masking and export scope. Audit coordinates only or also run MafFilter with [settings]? | 请确认引导树、参考、屏蔽和导出范围。仅审计坐标，还是同时按 [settings] 运行 MafFilter？ |
| Windows | Select fixed, spaced, sliding or best-coverage windows. Confirm width, step, overlap, partial tails and the thresholds in [plan]. | 请选择固定、间隔、滑动或覆盖择优窗口。请确认窗宽、步长、重叠、尾窗处理和 [plan] 中的阈值。 |
| Inference | Choose concatenation, two-step inference, site-based inference or an explicit comparison. Confirm the matrix or tree set, mappings and model assumptions. | 请选择串联法、两步法、位点法或明确的对照方案。请确认矩阵或树集、映射关系和模型假设。 |
| Review | Which flagged records should we keep, exclude from a working copy or reestimate? The original data will remain intact. | 标记的记录中，哪些保留、从工作副本排除或重新估计？原始数据会保留。 |
| Resume | Resume the verified checkpoint, or start in a fresh directory with [changes]? | 从已校验的检查点续跑，还是按 [changes] 在新目录开始？ |

**EN — Ready for confirmation.** The confirmed inputs are [inputs]. The proposed choices are [options]. The remaining questions are [open items]. Please approve this scope or specify changes. Dependent steps will wait.

**中文 — 待确认。** 已确认输入为 [inputs]，拟采用的选项为 [options]，尚需确定 [open items]。请确认此范围或指出需要修改之处。相关步骤会等待确认。
