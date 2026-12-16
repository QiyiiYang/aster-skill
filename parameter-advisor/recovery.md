# Handoff and recovery checks

Use [Error Doctor](../error-doctor/README.md) and the [selected stage contract](../references/pipeline-execution.md). Preserve prior outputs. A scheduler completion flag alone cannot authorize reuse.

| Observed state | Decision |
|---|---|
| Missing persistent files, interrupted transfer or partial directory | Pause downstream work. Retain logs, original inputs and recoverable scratch. Compare file names, sizes and hashes. Confirm any restoration to a separate destination. |
| Completed output and matching signature | Check the recorded files and actual output hashes. Use the stage's supported resume option only when the input, settings, code and runtime still match. |
| Changed parameter, software, evidence or approval | Identify the earliest affected stage and dependent outputs. Preserve the original run. Confirm the new plan and destination. Reuse unaffected upstream stages only after validation. |
| ROADIES checkpoint | Check plan identity, verified iteration and manifest integrity using the [native checkpoint contract](../references/roadies.md). Do not edit a manifest to make a failed check pass. |

For L3-04 → L3-05 → L4-01, distinguish per-locus recovery, publication, review and release. Require the reviewed release inventory including decisions, mapping and tree hashes. A changed decision invalidates that release. For L3-03 → L4-02 compare the approved receipt fingerprint, matrix inventory, locus geometry and species mapping. Preserve a failed attempt separately. Verify output species and publication before accepting recovery.

**EN — Can we resume?** [Evidence] shows [stage] is [complete, incomplete or changed]. I recommend preserving [artifacts] and checking [specific condition]. May I proceed with [proposed recovery]?

**中文 — 可以续跑吗？** 根据[证据]，[步骤]目前[完整、缺失或发生变化]。建议保留[原有文件]，核实[具体条件]。是否同意执行[恢复方案]？
