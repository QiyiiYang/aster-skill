# L5-01 Overall discordance

This module describes discordance across loci, sites, windows or genomic regions. It does not assign a cause. Method and biological unit depend on the supplied evidence.

**WASTER exception:** WASTER has no physical-coordinate sliding-window visualization input in this workflow. Its topology plus matching SNP/site-pattern FASTA bypasses this general descriptive module and goes directly to the Dstar/Dstar-branch evidence assessment in [L5-02](pipeline-L5-02-discordance-attribution.md). This skips orthology and per-locus gene-tree estimation steps, not all possible sources of uncertainty.

## Input classes

- Sequence or site-pattern evidence. Distinguish aligned loci from whole-genome alignments and coordinate-based windows.
- Gene or window trees. Preserve locus identity, filtering/support evidence and copy-to-species mapping.
- Within each class, establish whether sequence, locus or tree records have validated physical coordinates and ordering. Without that, do not claim genomic localization.
- Accept a reviewed species-tree reference only from the approved upstream sources in the [discordance source contract](downstream.md#discordance-species-tree-sources). Exclude concatenation-inferred trees and the internal OrthoFinder species tree.

## Candidate summaries

For trees without physical positions, PhyParts or gene concordance factors summarize gene-tree agreement/conflict. Quartet Sampling evaluates concordant and alternative resolutions against a supplied tree and alignment. **Phytop** visualizes ASTRAL's q1/q2/q3 quartet frequencies and reports ILS/IH indices as descriptive, preliminary discordance summaries. Its supported input is an ASTRAL-annotated tree, for example from the C++ `-u 2` output option. It does not establish the cause of discordance.

For tree sets with genomic positions, Twisst summarizes topology weights by window. **PHLAG** uses a species tree, focal branch labels and position-ordered gene trees to flag regions whose quartet statistics depart from its MSC null model. A flagged region indicates unexplained heterogeneity for follow-up, not a unique cause. **DensiTree** can visually overlay a tree set to show topological or branch-length spread; it does not calculate discordance statistics or causes, and does not replace quantitative summaries.

For sequence or WGA evidence with coordinates, CASTER regional scores can summarize site-pattern support by window. Keep this distinct from gene-tree summaries.

These candidates have different inputs and inferential scope. A support, frequency, index, flag or visualization alone does not explain its cause.

Confirm the input class, target branches or taxa, positional evidence, mapping, thresholds and intended comparisons. Preserve raw summaries and uncertainty. The [environment catalog](environment.md#l5-environment) supports software checks. Real-data acceptance remains open.

## Execution

Use the [L5 configuration and output contract](l5-analysis.md). Run one confirmed method per output directory.

```bash
"$PYTHON_BIN" "$ASTER_SKILL_ROOT/pipeline-templates/L5-01-discordance/discordance.py" --config plan.json --output-dir results --validate-only
```

After checking the plan, omit `--validate-only` within a scheduler allocation. The corresponding `run_discordance.sh` template binds PYTHON_BIN, CONFIG_FILE and OUTPUT_DIR.
