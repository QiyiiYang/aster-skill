# Input checks

Start with the [format checklist](../../references/diagnostics.md#input-checks) and the selected [module contract](../../references/pipeline-execution.md). These checks generate hypotheses until confirmed on the supplied input.

| Symptom | Read-only evidence | Proposal and minimal verification |
|---|---|---|
| Empty input or truncated records | Compare bytes, decompression status, record counts and upstream completion. Distinguish an inaccessible file from a valid empty selection. | Locate a complete source or explain why no records passed. Recheck counts before proceeding. |
| Duplicate, unmatched or missing labels | Compare literal IDs including whitespace, paired IDs, mapping keys and expected sample or copy counts. | Present an explicit old-to-new mapping for review. Verify uniqueness and coverage on a copy. |
| Parse error | Locate the first failing record. Compare delimiters, expected fields, balanced Newick structure, support syntax and line endings with the selected version. | Propose a format-specific conversion only after identifying the field. Reparse a small approved example and compare identifiers. |

Stop on ambiguous identity or missing provenance. Never silently rename records or infer missing biological choices. See [tool cases](tool-errors.md).
