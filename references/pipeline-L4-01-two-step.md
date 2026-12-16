# L4-01 Two-step inference with ASTRAL-IV, wASTRAL and ASTRAL-Pro

First reconstruct gene, family or window trees separately in [L3-04](pipeline-L3-04-gene-trees.md) and review them in [L3-05](pipeline-L3-05-gene-tree-evaluate.md). This module then summarizes them into a species tree. Window trees from [SNP data](snp-routing.md) enter the single-copy branch with verified analysis units. For direct matrix inference, see [L4-02 site-based methods](pipeline-L4-02-site-based.md).

Before a concrete analysis, follow the [Skill-wide user-confirmation rule](analysis-confirmation.md).
Confirm all task-required information/choices and the proposed parameter/resource
plan with the user first. Defaults, examples and discovered file values are not
confirmation. Reuse explicit confirmations that still apply; wait on unresolved
required items instead of deciding for the user.

**Input**: `gene-trees` (Newick files, single- or multi-copy)
[Pipeline stages and handoff](pipeline-execution.md)

## Method Selection

| Copy state and tree properties | Method |
|------|------|
| Single-copy gene trees with branch lengths/support suitable as wASTRAL weights | **ASTRAL-IV + wASTRAL** |
| Single-copy gene trees without valid wASTRAL weights | **ASTRAL-IV** |
| Multi-copy gene-family trees | **ASTRAL-Pro3** |
| Multi-copy gene-family trees with a documented reason to use the legacy sparse-data implementation | **ASTRAL-Pro2** |

For [WGDI/SOI datasets](synteny-orthology.md#confirmed-downstream-split),
the confirmed destinations are copy-preserving SOG family trees → ASTRAL-Pro3
(`COPY_STATE=multi`) and strict single-copy SOG locus trees → ASTRAL-IV /
eligible wASTRAL (`COPY_STATE=single`). These inputs must already have passed
L3-01 alignment, L3-02 evaluation and L3-04 gene-tree inference, then [L3-05 review](pipeline-L3-05-gene-tree-evaluate.md). Validate species grouping from the
family gene-to-unit map before invoking the wrapper; its copy-state selector
does not itself establish a correct mapping. Do not pool both tree collections.
For an L3-05 release set INPUT_DIR to the complete release directory. The wrapper verifies the tree
and mapping hashes, copy state and count gate. It passes the headerless gene-to-species table
with `-a` for families. Keep the release receipt together with its files. External collections
need their own validated grouping and support review. Keep standalone external inputs
in a dedicated folder without internal stage markers. The driver verifies all
reviewed outputs against the L3-05 inventory before reuse and after inference.
Missing decisions or a legacy receipt without output hashes require restoration
of a verified release or a fresh reviewed release in a separate directory.

Assess the tree set without a universal 50/100-tree cutoff. Report informative
tree count, taxon coverage and locus independence. Confirm any dataset-specific
minimum in L3-05 `min_informative_trees` before release. An absent criterion keeps
a warning and does not establish biological adequacy. Empty sets or no informative
trees cannot enter inference. External tree sets require the same user review.


Executable entry `infer_species_tree.py` enforces input integrity and explicit
method choices. `run_astral.sh` forwards a structured JSON configuration to it.
Legacy shell parameters COPY_STATE/HAS_WEIGHTS/CONDA_ENV must migrate to this
configuration. Precision selection is mandatory, with no automatic fallback.

## Structured execution

Run inside a scheduler allocation with the selected runtime Python, or use the
rendered shell entry with CONFIG_FILE, OUTPUT_DIR and PYTHON_BIN. Paths in the
JSON resolve relative to that JSON. Runtime binaries use execution-host absolute
paths through the shared manager-independent runtime binder.

```bash
/chosen/environment/bin/python /installed/aster-skill/pipeline-templates/L4-01-two-step/infer_species_tree.py \
  --config confirmed.json --output-dir species-tree
```

Example configuration for an ordinary-size dataset follows. Replace paths and
version probes with values verified for the selected installation. The example
resource values and version placeholders are not an approved analysis plan.

```json
{
  "schema_version": 1,
  "user_confirmed": true,
  "input_dir": "reviewed-release",
  "copy_state": "single",
  "has_weights": true,
  "astral_variant": "astral4",
  "wastral_mode": "standard",
  "external_support": null,
  "runtime_file": "runtime.json",
  "tool_versions": {
    "astral4": "REPLACE",
    "wastral": "REPLACE"
  },
  "version_probes": {
    "astral4": {"args": ["-h"], "exit_codes": [0]},
    "wastral": {"args": ["-h"], "exit_codes": [0]}
  },
  "resources": {"cpus": 16, "memory_mb": 8192, "disk_mb": 1024, "timeout_seconds": 7200}
}
```

Choose `astral_variant` as `astral4` or `astral4_int128`. Choose `wastral_mode`
as `none`, `standard`, `fixed_precise` or `nni_precise`. `has_weights` must agree.
For families use `copy_state=multi`, `astral_variant=null`, `has_weights=false`
and `wastral_mode=none`, and pin only `astral-pro3`. Tool versions/probes must
match exactly the selected tools. Bind every selected binary in runtime.json.
Missing precise executables cause failure, without substitution.

High-precision programs are restricted to extremely large species sets.
`astral4_int128` requires more than 5,000 union species. `fixed_precise` and
`nni_precise` require more than 2,000 union species. At or below these boundaries,
use `astral4` and, when weighting is selected, `standard`. Ineligible precision
configurations fail before launching any tool. Above the boundaries the choice
still requires user confirmation. These project execution gates follow the
official guidance thresholds and are not universal numerical safety limits.

For an L3-05 release use `external_support=null`; its reviewed support flag is
retained in both weighted stages. External weighted sets require explicit
`ufboot` or `alrt` support units and independently reviewed inputs. External
families require a headerless gene_to_species.tsv. External informative counts
currently count trees with a nontrivial tip bipartition, while L3-05 supplies
the reviewed species-aware count for released families.

The driver records counts, precision warnings, commands, tool-version probes,
logs, stage timing, output hashes and completion receipt. Outputs publish only
after validation. Existing output requires matching `--resume`. Fixed-stage
topology changes fail validation. NNI changes are recorded in summary.json.
`--allow-local` is reserved for explicitly approved small tests.

## Commands

### ASTRAL-IV (single-copy gene trees)

```bash
cat *_tree.nw > all_gene_trees.nw
astral4 -i all_gene_trees.nw -o species_tree.nw -t 16
```

### wASTRAL (single-copy trees with valid weights)

For weak internal support, keep the original ML topology and prefer wASTRAL.
Inspect L3-04 `published/support.json`. Use `-S` for UFBoot percentages
or `-L` for parametric aLRT on 0–1 when setting the range explicitly. Keep
different support types separate. L3-05 supplies the explicit flag through handoff.json.
External collections require an explicit reviewed scale in `external_support`.

```bash
wastral -i all_gene_trees.nw -o species_tree_wastral.nw -t 16
# Compare with ASTRAL-IV baseline
astral4 -i all_gene_trees.nw -o species_tree_astral.nw -t 16
# Investigate discordance using locus information, model fit and biological alternatives
```

### Large datasets and optional high-precision stages

Review [large-tree precision and search modes](astral-large-trees.md)
before selecting executables. The official tutorials flag overflow risk above
5,000 species-tree taxa for `astral4` and numerical precision risk above 2,000
species-tree taxa for `wastral`. Inspect both the union of species and the maximum
leaf count per gene tree. These are guidance thresholds, not universal safety
guarantees. Confirm the executable and precision/search mode before execution.

Use `astral4_int128` for the large-data unweighted route when confirmed.
The structured driver supports this choice and the high-precision stages below.
Native high-precision numerical and search behavior still requires acceptance.

Fixed-topology high-precision scoring and LocalPP annotation leave the first
stage topology unchanged. In this example `-S` denotes confirmed UFBoot
percentages. Use the same reviewed weight settings in both stages.

```bash
wastral -i all_gene_trees.nw -S -o wastral_first.nw -t 16
wastral_precise -i all_gene_trees.nw -S -C -c wastral_first.nw -o wastral_fixed_precise.nw -t 16
```

For guide-initialized NNI refinement, the author explanation supplied by the
user prescribes the following second stage. It can change the topology and
does not guarantee a global optimum. Confirm this behavior against the selected
build before execution. Do not combine this search mode with `-C -c`.

```bash
wastral_precise -i all_gene_trees.nw -S -g wastral_first.nw -r 0 -s 0 -o wastral_nni_precise.nw -t 16
```

### ASTRAL-Pro3 (multi-copy gene families)

```bash
astral-pro3 -i all_gene_trees.nwk -a gene_to_species.tsv -o species_tree.nw -t 16
```

### ASTRAL-Pro2 (multi-copy, high missing data >30%)

```bash
astral-pro2 -i gene_family_trees.nw -o species_tree.nw -t 16
```

### Parallel concatenation route

Use [L3-03 concatenation](pipeline-L3-03-concatenation.md) for species-wise matrix
construction, partitions, model selection and ML/Bayesian inference. Concatenating
FASTA files with `cat` does not construct the required species-wise supermatrix.

## Notes

- After reviewing tree-set adequacy, select the ASTRAL variant from copy state and available tree information, not crown age
- Run methodologically distinct, constructible routes and compare them
- If wASTRAL and ASTRAL-IV conflict, examine gene-tree error, weight sensitivity, model fit and biological discordance
- For deep phylogeny, separately assess saturation, compositional heterogeneity, alignment reliability, and model fit
