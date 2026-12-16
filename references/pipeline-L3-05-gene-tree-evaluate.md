# L3-05 Gene-tree, window-tree and family-tree evaluation

Read the [confirmation and interpretation rules](gene-tree-evaluation.md) before execution. The independent `evaluate_gene_trees.sh` entry uses PYTHON_BIN, CONFIG_FILE, OUTPUT_DIR, RESUME=yes/no and STEP=assess/rebuild/release. As in [L3-04](pipeline-L3-04-gene-trees.md), use absolute compute-node Python paths with Biopython and NumPy. Resolve manifest paths from the configuration directory. Production tasks run within one allocated node. `--allow-local` is for small local tests. Example values do not authorize real-data analysis.

## Assessment

```json
{
  "schema_version": 1, "user_confirmed": true,
  "published": "inference/published",
  "resources": {"cpus": 1, "memory_mb": 4096, "disk_mb": 2048, "timeout_seconds": 3600},
  "weak_below": null, "treeshrink": null
}
```

```bash
"$PYTHON_BIN" "$ASTER_SKILL_ROOT/pipeline-templates/L3-05-gene-tree-evaluate/evaluate_gene_trees.py" \
  --step assess --config assess.json --output-dir review
```

- `published` must contain complete L3-04 receipts, combined and individual locus trees, status, support metadata and mappings. Check hashes, labels, tip sets, internal branches, supports and lengths. Stop on failure.
- When `weak_below` specifies a user-confirmed threshold in the original scale, count internal branches strictly below it separately. With null, still summarize support distributions.
- For TreeShrink, replace `treeshrink` with the object below. Explicitly choose one mode, `auto`, `per-gene`, `per-species` or `all-genes`, and one quantile parameter. Other native parameters use defaults from the user-confirmed version.

```json
{
  "runtime_file": "treeshrink-runtime.json", "version": "1.4.0",
  "mode": "all-genes", "quantile": 0.05, "centroid": false
}
```

Bind `tools.treeshrink` to the absolute executable path of official `run_treeshrink.py` in the [runtime configuration](runtime-paths.md). Verify its interpreter and `-v` version. A command named `treeshrink` in some environments is a different wrapper. Use an independent input copy with one tree per line in original order. Family mode provides a headerless mapping through `-g`. Verify candidate IDs line by line in `screen/results/screen.txt`. Native logs and any pruned trees remain in `screen/` for review only.

| File | Contents |
|---|---|
| `tree_metrics.tsv` | Tip, species and copy counts, resolution, bipartitions, total length, diameter, terminal lengths and internal support statistics per tree |
| `internal_branches.tsv` | Postorder internal-branch IDs, lengths, original supports, weak-support flags and four-species bipartitions per locus |
| `tips.tsv`, `samples.tsv` | Tip lengths, samples, TreeShrink candidates and sample occurrence counts. Flags remain blank when screening is disabled |
| `summary.json` | Support type, scale, provisional tree-count classification and review summary |
| `decisions.template.tsv` | Decision template with review summaries, initially all pending |

## Optional diagnostics and profile comparison

The following fields may be added to assess configurations as needed. Examples illustrate format. Confirm scope, outgroups and reference trees first. Family trees support saturation analysis. Do not directly apply species outgroups or species reference trees to them.

```json
{
  "alignment_manifest": "loci.tsv",
  "diagnostics": {"saturation": true, "outgroup": ["Out1"], "reference_tree": "reference.nwk"},
  "profiles": {
    "all_loci": {},
    "coverage": {"observed_species_fraction": [0.8, null]},
    "combined": {"observed_species_fraction": [0.8, null], "treeness": [0.1, null]}
  }
}
```

- Saturation analysis and partial rebuilding require the original L3-04 manifest, matching FASTA files and original `plan.json` beside the release directory. Resolve relative manifest paths from the manifest directory. Check file digests, order and IDs individually. Rebuilt batches instead use their `alignments.tsv` and `published/lineage.json`.
- `tree_metrics.tsv` adds means and population standard deviations of internal lengths, terminal lengths, tip-to-tip paths and supports, plus Treeness and total length divided by tip count. Optional metrics include status columns and leave missing values blank. See [interpretation rules](gene-tree-evaluation.md) for algorithms and limits.
- Recommend retention only when all profile conditions hold. Bounds are inclusive and null leaves that end unlimited. Allowed columns are listed in `tree_diagnostics.py` `ALLOWED`. RF, support and TreeShrink flags cannot be exclusion thresholds. Inspect `profile_summary.tsv` and `proposal.<profile>.tsv`. Profiles produce proposals only. Missing values or candidate tips result in pending status. Even a profile with no pending entries requires presentation and user confirmation before copying decisions outside the directory and exporting.

## Rebuild only after user-confirmed candidate-tip removal

Copy `tip_decisions.template.tsv` outside the assessment directory. For each candidate in original order, specify keep or remove and a reason. Preserve review, locus, tip, record_id and sample. If no tips are removed, review the per-locus decision table directly.

```json
{
  "schema_version": 1, "user_confirmed": true,
  "published": "inference/published", "assessment": "review",
  "alignment_manifest": "loci.tsv", "gene_config": "inference.json",
  "tip_decisions": "approved_tips.tsv",
  "resources": {"cpus": 4, "memory_mb": 8192, "disk_mb": 4096, "timeout_seconds": 3600}
}
```

```bash
"$PYTHON_BIN" "$ASTER_SKILL_ROOT/pipeline-templates/L3-05-gene-tree-evaluate/evaluate_gene_trees.py" \
  --step rebuild --config rebuild.json --output-dir revised
```

1. Use the original L3-04 configuration as `gene_config`. Preserve route, tool versions, selection criterion, base seed, copy state, start strategy and support settings. Threads and concurrency must fit current resources. Derive subset locus seeds again in L3-04 order. Selected models and supports may change. Only CASTER `starts=match` also requires `matching_config` pointing to a confirmed traditional RAxML-NG configuration. Rerun the matching search on the modified subset first.
2. Budget for a complete alignment copy and inference space for affected loci. Remove only specified records, preserving columns, CDS triplets and other copies from the same species. If fewer than four species remain or no definite variation remains, stop before inference and list affected loci. The user must reconsider retaining candidates or excluding the whole locus.
3. `changed.tsv` and `changed_map.tsv` list affected loci only. `refit/` retains partial inference. `alignments.tsv`, `sequence_map.tsv` and `published/` describe the complete merged batch. Original coordinate and sample-scope information still points upstream. Retain original inputs and tool bindings.
4. `reassessment/` recomputes metrics and reruns TreeShrink across the full batch. `before_after.tsv` records metric changes in rebuilt loci. Further candidate handling requires another directory and review. Final export uses `revised/published`, `revised/reassessment` and that round's new decisions. Old decisions cannot be reused.

## Export after user confirmation

Copy the decision template outside the assessment directory. Enter `keep` or `exclude` for every locus in original order, retaining `review`. All exclusions and decisions involving TreeShrink candidates require `reason`. Modified original trees, assessment results or missing decisions block export.

```json
{
  "schema_version": 1, "user_confirmed": true,
  "published": "inference/published",
  "resources": {"cpus": 1, "memory_mb": 4096, "disk_mb": 2048, "timeout_seconds": 3600},
  "assessment": "review", "decisions": "reviewed.tsv"
}
```

```bash
"$PYTHON_BIN" "$ASTER_SKILL_ROOT/pipeline-templates/L3-05-gene-tree-evaluate/evaluate_gene_trees.py" \
  --step release --config release.json --output-dir released
```

Check `gate` in `handoff.json` first. blocked produces a report without an executable tree set. warning or normal also releases `all_gene_trees.nwk` and headerless `gene_to_species.tsv`. Preserve topology, supports and branch lengths unchanged. Hand the full directory to [L4-01](pipeline-L4-01-two-step.md) INPUT_DIR. Verify COPY_STATE=single/multi and HAS_WEIGHTS. L4-01 uses `-S` for single-copy UFBoot, `-L` for parametric aLRT and `-a` for family trees. Use a new directory when changing profiles. `--resume` reuses only complete, matching results.

## Tree counts and information sufficiency

There is no universal 50/100-tree eligibility threshold. The `release` configuration may include a user-confirmed
positive integer `min_informative_trees`. Below it, produce only a blocked report. Omission or null
means no numerical threshold is specified. Nonzero sets receive a warning handoff and still require review of information sufficiency.
Zero trees with four-species bipartitions always blocks release. normal means only that explicitly specified count criteria are met.
It does not establish coverage, independence or biological suitability. Existing assessment results may be retained. Apply new rules through reassessment and release in a new directory.
