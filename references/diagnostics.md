# Diagnostic workflow

Apply the [Skill-wide user-confirmation rule](analysis-confirmation.md) to every
concrete task: confirm required inputs/choices and the proposed settings before
using them. A recommendation, default or discovered file does not authorize a
choice. Reuse still-applicable explicit confirmations, and wait for unresolved
required information before dependent execution or changes.

## Triage

1. Capture the exact command, tool/version, exit code, stderr, scheduler state, and the smallest relevant log section.
2. Determine whether the failure is installation, resource allocation, input format, parameter compatibility, filesystem/permission, or biological-model misuse.
3. Reproduce with a read-only parser or a minimal input when feasible. Do not rerun a full compute job merely to diagnose it.
4. Use [Error Doctor](../error-doctor/README.md) to locate the matching symptom, [common pitfalls](../error-doctor/references/common-pitfalls.md) and the relevant [tool notes](../knowledge-base/INDEX.md#tool-documentation).
5. Report the supported cause, competing causes, diagnostic evidence, proposed correction, and a minimal verification command.

## Input checks

- FASTA: non-empty records, unique identifiers, legal symbols, equal alignment length when required.
- Newick: balanced structure, one tree per record, expected taxa, legal support/branch-length syntax, no accidental duplicate semicolons.
- List/mapping files: documented column count, absolute paths where required, no blank records, all referenced files exist.
- FASTQ: valid pairs, matching sample identifiers, readable gzip streams, non-zero records.
- SLURM: requested CPU/memory/time agree with script concurrency; inspect `sacct`/job logs before changing parameters.

Do not silently sanitize biological identifiers. Produce a mapping table whenever labels are changed.
