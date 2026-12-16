# Fixed-topology ML branch lengths for every WASTER route

All WASTER tree-producing routes now require this final step, not only RAD-seq:
WGS, RNA-seq, target capture, RAD/ddRAD/GBS, assembled genomes and mixed input.
The user confirmed the universal requirement on 2026-12-11. Decompression,
BBMerge, QC and DB-only preparation are not tree inference and remain separate.

`waster_pipeline.py run` requires an explicit branch engine, executable/version,
model, SNP treatment and seed **before mode 2 starts**. Do not choose these from
tool presence or defaults. Reuse choices explicitly confirmed for the same task.
Threads/timeout reuse the confirmed run budget; stages execute serially.

After all queries have been combined, the driver uses `final/all.nw` and
`final/all.snp.fa`, including reference and deferred tips. With no queries it
uses the finalized copy of the backbone. It stages those inputs to the supplied
scratch workspace, runs the existing estimator there, then archives outputs and
logs to `branch_lengths/`. The complete fixed topology is held, not just used as
a starting tree or partial constraint.

## Integrated run and shell configuration

Add these required options to the existing reviewed WASTER `run` command:

```bash
  --branch-engine USER_SELECTED_ENGINE \
  --branch-executable /absolute/selected/executable --branch-version PINNED_VERSION \
  --branch-model USER_CONFIRMED_MODEL \
  --branch-snp-treatment USER_CONFIRMED_TREATMENT --branch-seed CONFIRMED_SEED
```

`waster.sh` requires the corresponding JSON parameters `BRANCH_ENGINE`,
`BRANCH_EXECUTABLE`, `BRANCH_VERSION`, `BRANCH_MODEL`, `BRANCH_SNP_TREATMENT`,
`BRANCH_SEED`; select the executable from the confirmed runtime's absolute
`tools.iqtree`/`tools.iqtree3` or `tools.raxml-ng`. The engine values are `iqtree`
or `raxml-ng`. The runtime may use direct execution, conda, mamba or micromamba;
no site prefix is embedded. `waster_slurm.sh` executes that rendered complete
wrapper and needs no second manual branch-length job.

## Completion, failures and migration

`final/all.nw` remains the original WASTER topology with its original annotations.
`branch_lengths/branch_lengths.nw` is the ML-length tree; the root completion
receipt's `topology_tree` and `final_tree` distinguish them. `branch_alignment`
records the actual selected ML input, while `final_matrix` retains the original
WASTER panel. Native support is not replaced by new ML support. These are unrooted
topology/length fits: any explicit WASTER `root_label` remains recorded for
downstream rooting, and the ML tree's serialization root is not a biological root.

The root `COMPLETE` marker is written only after branch-length success. Failure
leaves the completed WASTER stages and copies failed ML logs out of disposable
scratch into the persistent partial stage. Matching `--resume` verifies/reuses
topology checkpoints and resumes the missing branch stage. Damaged outputs or
changed branch settings are rejected. `estimator.complete.json` documents the
actual scratch execution; outer `branch_lengths/complete.json` verifies persistent
copies and is the checkpoint used after scratch removal.

Old run directories and shell configs predate this required stage. Keep their
outputs unchanged and re-render configs with explicit choices. Changed driver
signatures require a new integrated run directory. For an existing completed
topology/panel, the standalone interface below can estimate lengths in a new
directory without repeating mode 2/3. It is a valid recovery/handoff entry for
every WASTER data type, not a RAD-only helper.

## Explicit model and SNP treatment

WASTER selected the panel during DB/k-mer discovery. Some columns can appear
constant/all-missing in the current cohort; the `.snp.fa` filename does not
establish absence of constant sites. The wrapper reports actual observed states.

- `--snp-treatment uncorrected_panel`: preserve all supplied panel columns; use
  an explicit model without ASC. Report an uncorrected selected-panel fit,
  rather than a genome-wide substitution rate.
- `--snp-treatment lewis_variable`: explicitly retain columns with at least two
  resolved A/C/G/T states, dropping observed-constant/all-missing columns. Require
  IQ-TREE `+ASC` or RAxML-NG `+ASC_LEWIS` in the selected model. Preserve a
  run-length map to original panel columns. This conditions on variable sites;
  it does not model the complete k-mer/DB discovery or RAD locus-dropout process.

No model or treatment is selected by default. Explain and obtain the user's
choice first. Never invent genomic coordinates or absent invariant-site counts.
A separate full-site homologous alignment can instead be supplied for lengths,
but its source, suitability and exact matching tips require confirmation.

Lengths are model-based substitutions per site under the chosen data/correction,
not coalescent units or calendar time. Fixing a WASTER topology does not make
the concatenation likelihood account for ILS. See the
[RAD FAQ](../tool-selector/references/comparison-guide.md#rad-seq-waster-and-branch-lengths).

## Executable interface

Use absolute Python/tool paths from the explicitly selected runtime. IQ-TREE
3+ is required by this wrapper and identical tips are retained. The two engines
are alternatives; running both is not mandatory.

```bash
/absolute/prefix/bin/python /absolute/skill/pipeline-templates/L1-01-waster/estimate_branch_lengths.py \
  --alignment /persistent/waster/final/all.snp.fa \
  --topology /persistent/waster/final/all.nw \
  --engine USER_SELECTED_ENGINE --executable /absolute/selected/executable \
  --version PINNED_VERSION --model USER_CONFIRMED_MODEL \
  --snp-treatment USER_CONFIRMED_TREATMENT \
  --threads CONFIRMED_CPUS --seed CONFIRMED_SEED \
  --output-dir /persistent/fixed-topology-lengths
```

On storage/compute clusters, follow the generic
[node-local staging contract](node-local-jobs.md): stage skill/inputs to the
selected scratch workspace, run inside an allocation, copy all results/logs back.
The entry checks allocation and CPU budget; it does not submit or select paths.
`--allow-local` is for reviewed small runs, not login-node computation.

Outputs: original topology copy, support-free working topology, chosen alignment,
column map, input/tool/code fingerprints, explicit plan, native engine outputs
and `branch_lengths.nw`. Sources remain unchanged. Mismatched IDs/topology,
invalid/missing edge lengths, tool failure, timeout or changed source prevents
publication and preserves partial logs. `--resume` requires matching inputs,
parameters, runtime/code and output hashes. A changed plan needs a new directory.

Official interfaces: [IQ-TREE fixed trees](https://iqtree.github.io/doc/Command-Reference),
[ASC](https://iqtree.github.io/doc/Substitution-Models#ascertainment-bias-correction),
[RAxML-NG evaluation](https://github.com/amkozlov/raxml-ng/wiki/Tutorial).
