# L3-01 whole-genome alignment guide trees

When preparing only a guide tree, use the [intake questions](../tool-selector/references/data-routes.md#wga-intake) to confirm Cactus, MULTIZ/ROAST or both. Existing HAL, MAF or alignment matrices resume at their appropriate stage. The guide orders alignment and does not replace final species-tree inference.

## Confirm the tree source

| Available material | Route | Input for this stage |
|---|---|---|
| Trusted reference tree | `supplied`, with version, taxa and root verified | One Newick tree |
| No trusted tree, with genomes or suitable reads | Recommend [L1-01 WASTER](waster-workflow.md), confirm references and representative samples, infer topology and select IQ-TREE 3 or RAxML-NG for [fixed-topology branch lengths](waster-branch-lengths.md) | `waster`, using `branch_lengths/branch_lengths.nw`. Confirm SNP-panel effects on the distance scale |
| Existing BUSCO or other single-copy markers | Confirm one comparable sequence per species, align and evaluate loci, then use a user-selected method such as L3-03 concatenated ML | `single_copy_ml`, a reviewed nucleotide ML tree. Confirm coding-region versus genome-wide scale differences |
| User-specified topology | `user_topology`, with topology alone sufficient for ROAST. If Cactus lengths are absent, estimate them by fixed-topology ML on matching nucleotide alignments | Newick with the specified relationships. Do not fill lengths with a common constant |

Run those inference steps independently. Time trees, protein distances and support-only trees cannot be declared nucleotide substitutions per site. Pause the Cactus route if a suitable alignment or reliable scale is absent. Confirm ROAST reference, HAL export reference and rooting outgroup separately. Never automatically assign a reference as outgroup.

## Preview and confirmation

Use L3-01 `wga_stage.sh` with `STEP=guide-tree`, or the direct entry below. Follow the [WGA execution contract](wga-workflow.md), resolve paths relative to configuration and run production tasks within allocated compute resources. Only Python and Biopython are needed. The following inputs and parameters are demonstrations.

`cohort.tsv` can reuse a genome table containing `sample`. If the optional `tree_tip` column exists, every row must specify its original tree label. Without that column, match identical names. Target labels map one-to-one, without collapsing multiple genomes into one species. Extra source tips are removed only when subsetting to this manifest. The example source tree is `((a1:0.01,B:0.02):0.03,(C:0.04,D:0.05):0.06);`.

```tsv
sample	tree_tip
A	a1
B	B
C	C
D	D
```

```json
{
  "schema_version": 1, "dataset_id": "example",
  "resources": {"cpus": 1, "memory_mb": 512, "disk_mb": 10, "timeout_seconds": 300},
  "tree": "source.nwk", "samples": "cohort.tsv", "source": "supplied",
  "targets": ["cactus", "roast"],
  "rooting": {"mode": "outgroup", "outgroup": ["C","D"], "outgroup_fraction": 0.5},
  "required_clades": [["A","B"]],
  "lengths": {"units": "substitutions_per_site", "basis": "example DNA ML", "branch_scale": 1.0},
  "approval_sha256": null
}
```

- Use `{"mode":"keep"}` for an accepted rooted tree. An unrooted tree requires one or more retained outgroup samples, separable by one edge. Specify `required_clades` using target names and confirm an empty list when none are required. Stop on conflict without changing topology to force agreement.
- Cactus roots on the outgroup edge. `outgroup_fraction` specifies the original edge fraction assigned to the root-to-outgroup side and must be strictly between 0 and 1. The example equal split is an explicit choice. Its exact position cannot be inferred from an unrooted ML tree. Merge old root-adjacent lengths and suppress unary nodes while preserving sample-to-sample path lengths. If subsetting removes the original root, review the retained taxa's most recent common ancestor again.
- For `["roast"]` alone, set `lengths` and rooting `outgroup_fraction` to `null`. Branch lengths are not alignment parameters. `["cactus"]` alone can retain polytomies. Strip original internal labels, support and comments in all routes while preserving the source file.

```bash
"$PYTHON_BIN" "$ASTER_SKILL_ROOT/pipeline-templates/L3-01-alignment/wga_pipeline.py" \
  --step guide-tree --config preview.json --output-dir preview
```

The first pass writes only `guide_review.json`, a plan and completion records. Show the candidate tree, ID map, removed tips, root sides, required clades, length range, scaling and warnings. Ask the user to confirm the final tree and deliverable targets. Exit status or a summary does not automatically approve it. After approval, copy the configuration to `approved.json` and change only `approval_sha256` to the preview `complete.json` value `result.review_sha256`. The hash binds the tree, sample table and review. Changed files require another preview.

```bash
"$PYTHON_BIN" "$ASTER_SKILL_ROOT/pipeline-templates/L3-01-alignment/wga_pipeline.py" \
  --step guide-tree --config approved.json --output-dir released
```

## Outputs and handoff

- **[Progressive Cactus](https://github.com/ComparativeGenomicsToolkit/cactus/blob/v4.0.0/doc/progressive.md)**. Point `align` configuration `guide_tree` to `released/guide_inputs.json`, retaining adjacent `guide_review.json` and `cactus.nwk`. Verify the dataset, hashes, length scaling and genome-tip names. `guide_rooted=true` and confirmed units and scaling remain required. Preserve original substitution lengths in the tree and apply `--branchScale` once during `align`. An already usable, explicitly confirmed Newick remains supported.
- **[MULTIZ / ROAST](https://github.com/multiz/multiz/blob/master/docs/formats.md#the-guide-tree)**. Pass the entire `roast.tree` line as one quoted argument, such as `"$(cat released/roast.tree)"`. It is a binary tree without lengths, commas or a semicolon. Names must match `[A-Za-z][A-Za-z0-9_]*` and the pairwise MAFs and filenames. Ask the user to resolve polytomies or incompatible names. For both targets, release only the usable Cactus tree with `partial` status. For ROAST alone, block release. LASTZ pairwise execution and ROAST merging are not implemented. An eligible single MAF can enter WGA coordinate audit.
