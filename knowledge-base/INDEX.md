# Phylogenetics evidence index

Use the [response language](../references/bilingual-interaction.md) for every reply. The English and Chinese examples are alternatives. Present only the selected version unless the user explicitly asks for both.

Start with the question. Open only the relevant item and, if needed, its cited source. Use [data routes](../tool-selector/references/data-routes.md) for current decisions and [bilingual Q&A](../tool-selector/references/comparison-guide.md) for answers. Report disagreements with the evidence, version and scope. Use [Error Doctor](../error-doctor/README.md) for an observed failure.

## Tool documentation

These notes include historical commands, empirical examples and tool-specific FAQs. Check the release and implemented interface before applying an example.

| Question | First source | Additional context |
|---|---|---|
| Which program or version does a name refer to? | [Suite overview](ASTER-doc-general.md) | Check the relevant [upstream documentation](../references/upstream-guide.md) for the installed release. |
| How do single-copy and weighted objectives differ? | [ASTRAL and wASTRAL](ASTER-doc-ASTRAL.md) | [Precision and large trees](../references/astral-large-trees.md) |
| What changes with multiple copies? | [ASTRAL-Pro and CASTLES-Pro](ASTER-doc-ASTRAL-Pro.md#7-faq) | [Current family routes](../tool-selector/references/data-routes.md#gene-trees) |
| What do site and pair scores mean? | [CASTER](ASTER-doc-CASTER.md) | Check interpretation against the selected CASTER release and input contract. |
| What input and outputs does WASTER support? | [WASTER](ASTER-doc-WASTER.md) | [Current workflow](../references/waster-workflow.md) |
| Which anomalies can TAPER detect? | [TAPER FAQ](ASTER-doc-TAPER.md#6-faq) | [Evaluation policy](../references/route-checks.md#alignment-through-species-trees) |
| What is D*? | [Method description](ASTER-doc-Dstar.md) | [L5 implementation status](../references/downstream.md#l5-analysis-modules) |
| Which target recovery tools are described? | [CAPTUS](CAPTUS.md), [GeneMiner2](GeneMiner2.md), [HybSuite](HybSuite.md) | [Supported routes and reference requirements](../tool-selector/references/data-routes.md#target-recovery) |

For prerequisites and upstream context, see the [upstream guide](../references/upstream-guide.md).

## Resource catalogs

Use [database lookup](database-lookup.md) to locate candidates by taxon. Check [probe sets](target-probe-sets.md) and the [master table](all-probe-sets.md) for coverage. Confirm the user's actual reference set before adoption. A catalog entry establishes neither availability nor permission.

## Comparisons and research notes

| Topic | Source type and scope |
|---|---|
| BUSCO and targeted markers | [Method comparison](busco-vs-uce.md). Check lineage release and actual marker overlap before claiming independence. |
| Low-coverage WGS and capture | [Plant comparison](lcWGS-vs-target-capture-Davis2025.md) and [bee comparison](lcWGS-vs-UCE-Branstetter2026.md). Preserve source publication status. Separate observed marker recovery from general reliability. |
| UCE assembly | [Assembler comparison](uce-assembly-comparison-bossert2024.md). Scope conclusions to tested data and methods. |
| Inference assumptions and disagreement | [Theory papers](paper-summaries-theory.md) and [review notes](Kubatko2026_evolving_view.md). Check the assumptions behind each claim. |
| Published platform workflows | [Platform case studies](paper-summaries-platforms.md). The reported branch contraction is study-specific. Follow [current branch review](../references/gene-tree-evaluation.md) when making recommendations. |

## Using historical literature summaries

Literature and platform summaries provide context for their cited studies. Confirm current software behavior against the installed version and upstream documentation. Historical commands, thresholds, or examples do not authorize changes to an analysis.

For earlier community Q&A and bibliography, see the [historical digest](historical-digest.md). Treat historical material as context and verify current tool behavior against the installed release.
