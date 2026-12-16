# Large-tree numerical precision in L4-01

Read this with [L4-01](pipeline-L4-01-two-step.md) and
the [confirmation rule](analysis-confirmation.md). This document describes
selection and implementation. It does not claim native validation or
automatic executable selection. The structured driver requires explicit choices.

## Evidence and program selection

The [official ASTRAL-IV tutorial](https://github.com/chaoszhang/ASTER/blob/master/tutorial/astral4.md)
flags possible overflow above 5,000 species-tree taxa and recommends
`astral4_int128`. The [official wASTRAL tutorial](https://github.com/chaoszhang/ASTER/blob/master/tutorial/wastral.md)
flags floating-point precision or underflow issues above 2,000 species-tree taxa
and recommends `wastral_precise`.

The user supplied an author explanation on 2026-12-14 distinguishing the following
implementations. Its original discussion URL was not supplied. The integer and
floating-point widths below follow that supplied explanation.

| Program | Arithmetic | Selection concern |
|---|---|---|
| `astral4` | 64-bit integer quartet counts | Integer overflow on large datasets |
| `astral4_int128` | 128-bit integer quartet counts | Larger counting range with additional computation |
| `wastral` | 64-bit floating-point quartet weights | Loss of precision or underflow |
| `wastral_precise` | Extended floating-point precision, dependent on compiler/platform | Higher computational cost, especially for high-precision search |

Do not treat the guidance thresholds as universal safe bounds. Report the union
of species, maximum leaves per input gene tree, tree count and copy state.
Multi-copy family trees still follow ASTRAL-Pro, with species defined by their
reviewed mapping. Do not switch them to ASTRAL-IV based on leaf count alone.
The quoted thresholds concern species-tree taxa. They do not establish a
separate numerical limit for every multi-copy implementation.

## Two distinct high-precision stages

Per the user's restriction, the driver permits `astral4_int128` only above
5,000 union species and `wastral_precise` stages only above 2,000 union species.
Ordinary-size datasets use `astral4` and eligible standard `wastral`, with no
precise follow-up. Invalid high-precision requests stop before tool execution.
These are project scope gates adopted from the guidance thresholds. Inputs
above the gates still require confirmation of the chosen precision/search mode.

1. Fixed-topology annotation runs `wastral` followed by
   `wastral_precise -C -c wastral_first.nw`. The precise stage re-scores and
   annotates the supplied topology, including LocalPP. It cannot correct an
   inaccurate first-stage topology. Numerical precision does not establish
   biological correctness or statistical calibration.
2. Guide-initialized refinement runs `wastral` followed by
   `wastral_precise -g wastral_first.nw -r 0 -s 0`. In the author explanation
   supplied by the user, this permits NNI moves without the other tree-search
   rounds. It may change the topology. Verify the selected build's behavior
   before native acceptance. The tutorials describe the guide and search-round
   flags but do not independently specify this NNI-only behavior.

Keep reviewed support scaling and weighting settings identical across stages.
`-c` and `-g` each require a tree filename. Never silently substitute one mode
for the other. Neither local refinement nor fixed-topology annotation guarantees
the globally optimal weighted quartet topology.

## Integration requirements

- Inspect input counts and record precision warnings before execution.
- Ask the user to confirm the unweighted executable and weighted-stage choice,
  along with the existing weight, thread and resource plan.
- Bind each chosen executable to its execution-host absolute path through the
  shared runtime configuration. Do not infer binaries from a server name or
  silently fall back when a high-precision binary is unavailable.
- Record executable/build information, stage commands, guide or fixed-tree hash,
  outputs, wall time and peak memory. Validate unchanged topology for the fixed
  stage and report topology changes for the NNI stage.
- Test small and large-data command selection with doubles, then validate native
  fixed-topology and NNI behavior separately. Mock tests cannot establish
  numerical precision or search semantics.

As of 2026-12-14 `infer_species_tree.py` implements these explicit selections,
and `run_astral.sh` forwards its configuration. Synthetic tests cover command
selection, handoff integrity, large-leaf diagnostics and topology invariants.
No server installation or native species-tree run was performed for this update.
