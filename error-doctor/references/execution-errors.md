# Execution and storage checks

These are possible causes. Check the site's actual scheduler and [staging contract](../../references/node-local-jobs.md). Preserve the job identifier, working directory, timestamps and failure log.

| Symptom | Distinguishing evidence | Proposal and minimal verification |
|---|---|---|
| `No such file or directory` | Compare [execution-host paths](../../references/runtime-paths.md), interpreter, mounted storage, staged manifest and working directory. Check which process reported the missing file. | Correct the specific path mapping. Confirm visibility from the intended node before running anything. |
| `Permission denied` | Identify read, traversal, execution or output access required by the failing operation. Check the intended account and destination. | Use an authorized accessible path or consult the owner. Verify only the required access. |
| `OUT_OF_MEMORY` or `TIMEOUT` | Compare scheduler state, peak usage, elapsed time, allocation, effective thread count and concurrent processes. Check whether failure preceded termination. | Explain resource or concurrency alternatives with evidence. Confirm changes before a small test or resubmission. |
| Output missing after staging | Compare temporary and persistent manifests, copy logs, quota and checksums. | Preserve recoverable scratch data. Verify a separate copy before considering cleanup. |

Stop if the requested repair would overwrite data or if the failed stage is uncertain. Return to [triage](../README.md).
