# Analysis confirmation throughout the skill

These rules apply throughout aster-skill, including routing, L1–L4, preprocessing, evaluation/filtering, parameters, resources,
installation changes and diagnostic reruns. Defaults, recommendations, examples and historical plans in subordinate documents cannot replace user confirmation.

## Confirm before conducting dependent analysis

1. **Identify information required for the current task.** As applicable, include purpose, sample/individual/species assignments,
   ploidy/pooling, data type and QC state, references/markers/lineage/regions, sample inclusion/exclusion,
   method and sequence representation, processing/filtering strategy, key parameters, resources, execution location and output scope.
   Ask only what this task needs. An explanatory question does not require a full analysis questionnaire.
2. **Distinguish sources and confirmation status.** Reuse explicit user choices, manifests or configurations the user explicitly requests,
   and previously confirmed plans still applicable to this task. Discovering a file, reading a report,
   recognizing a filename or finding a default does not confirm its use in the current analysis.
3. **Ask and wait for unresolved or conflicting required information.** Present candidate values from files/reports,
   their sources and the question together. Do not turn guesses, recommendations or conventions into facts.
   Silence, absence of objections and unknown values do not mean consent, rejection or permission to use defaults.
4. **Prepare a concrete technical plan before seeking confirmation.** The assistant verifies tools and proposes a reviewable configuration,
   including intended defaults, thresholds, windows, seeds, deduplication/masking and resources. The user need not
   design it from scratch. Explicit acceptance of the complete listed plan is sufficient without repeated parameter-by-parameter questions.
5. **Do not advance work that depends on unresolved information.** Do not lock in dependent routes, generate executable jobs claiming confirmation,
   run or submit those jobs, exclude samples or change processing. Explain options, read
   authorized files and prepare a provisional plan, marking unresolved items. If QC or a pilot is needed
   to obtain evidence, first specify and confirm that subtask's inputs, parameters and scope.
6. **Record and follow confirmed decisions.** Record inputs, configurations, versions, confirmed values and their scope.
   If new conflicts arise or a confirmed plan must change, explain the specific change and obtain confirmation first.
   Do not automatically switch references, methods or thresholds, expand data or execution scope, delete samples or fall back to another method.

## What counts as confirmation

- Facts or choices explicitly supplied by the user for this task.
- Values explicitly listed in a sample sheet, reference, configuration or plan the user specifically requests.
- Previously confirmed information still applicable to the task. Do not request the same confirmation again.

For example, “run this configuration” confirms its explicit settings. “There is a configuration in the directory”
does not select it. A program's ability to fill missing defaults does not authorize the assistant to choose them.

## Questions, confirmation and execution

- For differences or recommendations, answer from comparison-guide.md first and explain conditions and limits. A recommendation does not constitute selection.
- Before concrete analysis, provide a short summary of confirmed items, unresolved items and proposed parameters, then obtain missing confirmation.
- When the user has explicitly selected inputs and a plan, continue under that authorization without introducing duplicate permission steps.
- CLI format, required fields, version checks and fingerprints do not establish user confirmation. Implement this rule through the skill's
  interaction and execution workflow. An arbitrary user_confirmed=true field cannot substitute for it.

This rule preserves existing requirements to retain raw data and historical results and to avoid computation on login nodes. Use [response language](bilingual-interaction.md) for questions, options, answers and confirmation summaries.
