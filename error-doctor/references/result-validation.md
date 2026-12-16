# Result validation

Use [execution contracts](../../references/pipeline-execution.md) and the selected module's declared outputs. These checks distinguish process completion from output acceptance.

| Symptom | Evidence | Proposal and verification |
|---|---|---|
| Successful exit with missing outputs | Compare expected paths, nonempty records, skipped stages, persistent copy and completion receipt. | Identify the first incomplete handoff. Recheck the expected files at the persistent destination. |
| Suspected stale or mixed results | Compare input hashes, software versions, parameters, sample IDs and timestamps against the receipt. | Keep incompatible runs separate. Verify provenance before reuse. |
| Unexpected topology, labels or support | Check expected tip set, mapping, rooting, support scale, model assumptions and recorded filtering. | Report discrepancies with competing explanations. Refer to [tree review](../../references/gene-tree-evaluation.md) and [model assumptions](common-pitfalls.md#taxon-biology-and-model-assumptions). |

Pause downstream use if required evidence is missing. A surprising result alone does not justify deleting data or changing the model. Ask for a decision before any rebuild.
