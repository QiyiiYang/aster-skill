# Alignment and inference settings

Use [shared settings](../references/parameters.md) and the [resource budget](README.md#resource-estimates). Keep the selected biological unit, evidence and confirmed settings together.

## Alignment

- **L3-01** For unaligned loci, offer 200 bp or 300 bp and confirm the length basis once. Keep records equal to the cutoff. Reuse applicable decisions. The project default is MAFFT L-INS-i. Confirm alternatives and [CDS handling](../references/parameters.md#confirmed-alignment-method). Coordinate-aligned inputs retain their alignment.
- **L3-02** For ordinary alignments apply the per-record ≥50% missingness policy and recount distinct samples. Confirm TAPER or trimAl and its required options. Preserve the other passing records. Review post-filter statistics before release. Do not transfer this policy to raw WGA.
- **WGA and ROADIES** Keep [MAF filter settings](wga.md), [physical window geometry](../references/wga-windows.md) and [iterative sampling](../references/roadies.md) separate. For ROADIES confirm mode, convergence settings, budget and checkpoint location. Report cumulative evidence, stop reason and stability separately.

## Tree estimation

| Module | Proposal and confirmation | Acceptance evidence |
|---|---|---|
| L3-03 | Confirm [matrix cohort and partitioning](../references/concatenation.md). For inference confirm compatible selector, criterion, engine and support or MCMC settings separately. | Review sample order, locus boundaries and missingness. A site-method handoff needs only the reviewed matrix. Inspect convergence for Bayesian results. |
| L3-04 | Confirm [selector and engine](../references/gene-trees.md), starting-tree policy, seeds and CPU budget. Project default support is 1,000 UFBoot replicates. Parametric aLRT is optional. | Match search counts by locus when selected. Preserve weak branches and native support units. |
| L3-05 | Confirm [review metrics](../references/gene-tree-evaluation.md), an optional threshold in native units, any TreeShrink settings and decisions. | Keep flagged candidates pending until reviewed. Record decisions and any study-specific minimum. Never impose a general 50-tree cutoff. |

## Species trees

**L4-01** Check the reviewed copy state, species mapping and support scale. Use single-copy ASTRAL-IV or eligible weighting, and ASTRAL-Pro3 for multicopy inputs. The [precision checks](../references/astral-large-trees.md) use distinct species. The current driver restricts `astral4_int128` to more than 5,000 and `wastral_precise` to more than 2,000. Neither choice is automatic. Fixed annotation preserves the initial topology. Guide-based NNI can change it.

**L4-02** Confirm matrix integrity, nonoverlap, sample mapping, [site evidence](../references/snp-routing.md), phase, linkage and ascertainment. For CASTER distinguish site and pair eligibility, rounds, chunk, seed and support. For SVDquartets confirm quartet sampling, counts where applicable, ambiguity handling and bootstrap unit. Report the number of independent blocks available for the proposed resampling unit.

**EN — Which values still need a decision?** I will retain [confirmed settings]. For [stage], please select [remaining choice] based on [trade-off].

**中文 — 还需要选择哪些参数？** 我会保留[已确认设置]。对于[步骤]，请根据[取舍]选择[剩余选项]。
