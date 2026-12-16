# Environment checks

These checks apply to the selected runtime. The [wizard](../../environment-setup-wizard/README.md#map-selected-stages-to-dependencies) defines the [dependency catalog](../../environment-setup-wizard/dependencies.json) and verification limits.

| Symptom | Evidence to compare | Proposed correction and verification |
|---|---|---|
| `command not found` or unavailable executable | Task IDs, recorded executable, execute permission and subprocess search path on the actual node. Compare parent and child processes. | Correct the binding or subprocess path for the affected component. Verify the absolute executable and child lookup in the same context. |
| `ModuleNotFoundError` | Bound interpreter, minimum version, declared imports, prefix and activation. A working login shell can use a different interpreter. | Reuse a compatible interpreter where possible. Verify the affected import under the selected runner. |
| Shared library or build mismatch | Required library, platform, activation hooks and package/build record. Distinguish a missing library from a stale runtime. | Propose a compatible runner or isolated environment. Repeat the affected probe and a small approved functional check. |

A missing PATH candidate alone cannot justify installation. The scoped import and unrelated-tool cases have local test coverage. Native library issues need target-host evidence. Stop if the environment owner, scope or acceptable changes are unclear. Older [installation links](../../references/installation.md) lead to the same wizard. Return to [triage](../README.md).
