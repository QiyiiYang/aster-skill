# Tool-specific cases

The cases below are observations from [format errors](common-pitfalls.md#format-errors). Confirm the installed release and the first failing record before applying any interpretation.

| Symptom | Evidence and competing explanations | Proposed correction and check |
|---|---|---|
| wASTRAL `stod` | Inspect the failing support field and composite label syntax. Compare the intended support type and scale with the parser. | Confirm the field, then verify parsed values and unchanged tip IDs on a copy. Avoid global character removal. |
| CASTER `FASTA file empty` | Distinguish an empty FASTA from a malformed path list or inaccessible entry. Check the actual list format against the selected version. | Verify the first referenced file and the separate mapping before changing the list. |
| ASTRAL-Pro labels remain gene IDs | Check mapping coverage, whitespace and intended copy identities. | Review unresolved labels with the user. Verify complete species mapping on the reviewed copy. |
| WASTER line count is zero | Inspect byte count, terminating newline, requested output path, exit status and file access. | Verify actual records before attributing the symptom to program failure. |

Stop if the evidence cannot distinguish invalid input from an interface mismatch. Consult the [tool index](../../knowledge-base/INDEX.md#tool-documentation) for the applicable release.
