# Parameter Advisor

Use the [response language](../references/bilingual-interaction.md) for every reply. The English and Chinese examples are alternatives. Present only the selected version unless the user explicitly asks for both.

For an explanation, answer directly and label unverified assumptions. For a concrete plan, apply [confirmation](../references/analysis-confirmation.md). Reuse explicit decisions for unchanged inputs. Ask only about unresolved choices that affect the current stage. Do not silently adopt a preset, run a pilot, change an environment or submit work.

| Entry | Identify the relevant choices |
|---|---|
| L1-01, L1-02, L1-03 | [Read preparation, WASTER and fixed lengths](upstream.md#l1) |
| L2-01, L2-02, L2-03, L2-04, L2-05 | [Recovery, references, lineage, mapping and orthology](upstream.md#l2) |
| L3-01 and L3-02 | [Locus alignment and evaluation](inference.md#alignment), [WGA](wga.md), [windows](../references/wga-windows.md) or [ROADIES](../references/roadies.md) |
| L3-03, L3-04, L3-05 | [Matrices, gene trees and review](inference.md#tree-estimation) |
| L4-01 and L4-02 | [Species trees](inference.md#species-trees) |
| Interrupted or changed run | [Recovery and release checks](recovery.md) |

## Distinguish evidence from decisions

Record each setting with its value and units, source, applicable input, uncertainty and decision status. Refer to [shared settings](../references/parameters.md) and the selected [execution contract](../references/pipeline-execution.md). If the software version cannot be checked, state that limit.

| Source | How to present it |
|---|---|
| Software default | Cite the installed version and actual interface. State what happens if omitted. |
| Project policy | Separate required checks from proposed defaults and selectable alternatives. State the affected record, locus, window or sample. |
| Published example | Give the study context and transfer limitations. Keep the citation. |
| Pilot measurement | Name the dataset size, host, version, concurrency and metric. Do not generalize a single observation. |
| Proposal | Explain the intended benefit, trade-off and a way to compare candidates. Keep pending until confirmed. |

Use [task dependencies](../environment-setup-wizard/README.md#map-selected-stages-to-dependencies) for the chosen options. Never treat a discovered file or recorded default as user approval.

## Resource estimates

Count simultaneous processes, threads per process, nested parallelism and any reserved coordinator CPUs. For one homogeneous pool, the CPU bound is `floor((allocated_cpus - reserved_cpus) / threads_per_job)`. If the bound is zero, change the proposal. With 8 CPUs and no reserve, six two-thread jobs need 12 CPUs. At most four fit the CPU budget.

Use measured per-job peak memory and scratch on representative inputs, including large cases. Report the number of observations and whether scheduler memory is per process or aggregate. For independent jobs, subtract shared overhead and an explicit safety margin from each budget before dividing by the corresponding per-job peak. Use the smallest of CPU, memory and scratch bounds. Include persistent output and copy-back needs separately. If measurements are missing, give a CPU ceiling only and propose a user-approved pilot. Estimate elapsed time by batch count and observed job durations, including staging and retries. State uncertainty for heterogeneous workloads.

## Confirmation

**EN — Proposed settings** For [stage], I will reuse [confirmed values]. I suggest [pending values and units] based on [source]. The trade-off is [effect]. The estimated resource limit is [bound and uncertainty]. Do you approve [specific pending decisions]?

**中文 — 参数建议** 对于[步骤]，沿用已确认的[设置]。根据[依据]，建议[待确认的数值和单位]，其取舍是[影响]。预计资源限制为[上限和不确定性]。是否同意[具体待确认项]？
