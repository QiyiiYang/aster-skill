# Error Doctor

Use the [response language](../references/bilingual-interaction.md) for every reply. The English and Chinese examples are alternatives. Present only the selected version unless the user explicitly asks for both.

Follow [diagnostic triage](../references/diagnostics.md#triage). Use the first failing step, actual execution host and exact error to choose a check. Read one relevant section. When several causes fit, name the evidence that distinguishes them.

| Observed symptom | First check |
|---|---|
| Command unavailable, missing import or shared library | [Environment](references/environment-errors.md) |
| Missing path, permission, scheduler failure or interrupted copy | [Execution](references/execution-errors.md) |
| Empty record, mismatched labels, malformed tree or file list | [Input](references/input-errors.md) |
| Specific program error or unexpected output labels | [Tool cases](references/tool-errors.md) |
| Successful exit with missing, stale or surprising outputs | [Result validation](references/result-validation.md) |
| Scale, model assumptions, concept or method mismatch | [Common pitfalls](references/common-pitfalls.md) and [knowledge index](../knowledge-base/INDEX.md) |

Treat a symptom as a lead. Label each cause as confirmed, suspected or unresolved. Record whether evidence comes from the current run, a test fixture, a historical case or an inference. Include the tool version or say it is unknown. Do not claim that an earlier workaround applies to the current installation.

Keep investigations read-only unless authorized. Preserve originals, logs and partial results. Follow [confirmation](../references/analysis-confirmation.md) before changes, installations, parameter or method switches, resubmission or reuse. Use [response language](../references/bilingual-interaction.md).

**EN — What information is missing?** Please provide [missing evidence] from [failed step], with private values removed. We need it to distinguish [cause A] from [cause B].

**中文 — 还缺哪些信息？** 请提供[失败步骤]的[缺失证据]，并隐去敏感信息。这有助于区分[原因 A]和[原因 B]。

**EN — What did the checks show?** [Evidence] supports [finding]. [Alternative] remains unresolved. I recommend [correction] and [minimal verification]. Do you approve this change?

**中文 — 检查结果如何？** [证据]支持[判断]。[其他可能原因]仍待排查。建议[修复方案]，再用[最小验证步骤]检查。是否同意这项改动？
