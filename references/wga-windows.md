# WGA physical windows and filtering before tree inference

After L3-02 window selection, the complete select output directory can enter [L3-03 concatenation](concatenation.md). Concatenation accepts nonoverlapping reference intervals only. Even if overlapping windows were authorized upstream, first confirm a nonoverlapping subset.

Downstream [gene-tree model selection and inference](gene-trees.md) can independently consume the selected manifest. L3-04 uses
`input_kind=windows` and `manifest`. Published absolute-path manifests can be used on clusters.

Start from [coordinate-unique WGA conversion outputs](wga-workflow.md). Three independent stages end with selected nucleotide alignments. Follow the [analysis-confirmation policy](analysis-confirmation.md), checking reference species, chromosome scope and one-to-one sample/species mapping before confirming window schemes and thresholds. Include the reference in the sample table. Resolve representation first if multiple samples represent one species. Values below illustrate configuration structure.

## Invocation and execution requirements

Run a single-node Linux job with confirmed absolute Python and Biopython paths. Resolve relative input directories against the JSON directory and use a new output directory. Render `L3-01-alignment/wga_windows.sh` with `PYTHON_BIN`, `CONFIG_FILE`, `OUTPUT_DIR`, `STEP`, `RESUME=yes/no` and the execution-side skill root, or call the commands below. Retain original `complete.json` and complete input-stage directories and verify hashes. Separate work, configuration, original inputs and downstream outputs.

```bash
P=/absolute/path/to/python
T=/absolute/path/to/aster-skill/pipeline-templates
"$P" "$T/L3-01-alignment/wga_windows.py" --step extract --config extract.json --output-dir raw
"$P" "$T/L3-02-sequence-evaluate/wga_window_evaluate.py" --step compare --config compare.json --output-dir comparison
# Prepare select.json separately after reviewing statistics and obtaining the user's choice
"$P" "$T/L3-02-sequence-evaluate/wga_window_evaluate.py" --step select --config select.json --output-dir selected
```

`--resume` reuses only successful outputs with matching configuration, provenance, code and hashes. `--allow-local` is for explicit small tests. One process indexes reference intervals and reads windows without retaining the complete genome matrix in memory. Pilot a few reference sequences to estimate runtime, memory, indexes, candidate count and hashing cost. Resource configuration checks allocation and timeout. Scheduler enforcement determines memory limits. Preserve full stage directories during [staging](node-local-jobs.md). Manifest absolute paths must point to accessible published locations. Do not rewrite sealed stage contents.

## 1. L3-01 extraction

```json
{
  "schema_version": 1,
  "resources": {"cpus":1,"memory_mb":4096,"disk_mb":8192,"timeout_seconds":14400},
  "convert_dir": "converted",
  "maffilter_dir": "filtered",
  "one_sample_per_species": true,
  "insertions": "left",
  "schemes": [
    {"name":"fixed1k","mode":"fixed","width":1000,"step":1000,"search":null,"tail":"drop"},
    {"name":"spaced1k","mode":"spaced","width":1000,"step":10000,"search":null,"tail":"drop"},
    {"name":"slide1k","mode":"sliding","width":1000,"step":500,"search":null,"tail":"drop"},
    {"name":"best1k","mode":"best","width":1000,"step":10000,"search":2000,"tail":"drop"}
  ]
}
```

- `convert_dir` must contain `reference_lengths.tsv` and `source_maf.json`. Reconvert audited `wga_inputs.tsv` into a new directory if older outputs lack them. Reference lengths come from MAF srcSize. Enumerate only selected references present in conversion. Partial exports still use full reference lengths and can yield many empty windows.
- `maffilter_dir` points to the MafFilter stage matching the converted input SHA-256, or explicitly equals `null`. Removed fraction is deleted reference bp divided by deleted plus retained reference bp in the window. Insertions are excluded. Without evidence, deleted amount, fraction and unaligned amount are `NA`. A zero denominator also gives `NA`. Unaligned amount includes reference positions absent from this MAF and does not identify their biological cause.
- Original forward-reference coordinates are zero-based and half-open. `width`, `step` and `search` are in bp. Start each reference at zero, advance by step and never cross chromosomes. Fixed, spaced and overlapping schemes respectively have step equal to, greater than and less than width. Scheme names are unique. `tail=drop` records undersized terminal windows. `keep` uses their actual width as denominator.
- `best` requires width ≤ search range ≤ step. Search only the specified leading segment of each step interval, comparing complete candidate windows one bp apart. Truncate at chromosome ends and apply the tail rule when less than one window remains. The rolling score is A/C/G/T cells across all samples in reference-coordinate columns divided by physical width times sample count. Uncovered positions contribute zero, insertions do not contribute and ties choose the leftmost window. This implements auditable coverage-based selection.
- `insertions` accepts `left`, `right` or `drop`. Use the opposite anchor if the preferred one is absent. Discard and record nonadjacent or absent dual anchors. Anchors assign ownership without generating reference coordinates. A column appears at most once within a nonoverlapping scheme. Do not fill physical gaps. Absent samples retain converted gaps. Preserve case and IUPAC symbols.
- `windows.tsv` records physical width, retained reference bp and coverage, insertion columns, alignment columns, best-window score and empty/tail status. `insertions.tsv.gz` preserves assignment with -1 for absent anchors. `window_maps.tsv.gz` maps raw window columns to conversion units. `statistics_inputs.tsv`, `sample_map.tsv` and `sequence_map.tsv` feed existing sequence_metrics reports. Do not submit an empty manifest when all windows are empty.

## 2. L3-02 comparison and filtering

```json
{
  "schema_version": 1,
  "resources": {"cpus":1,"memory_mb":4096,"disk_mb":8192,"timeout_seconds":14400},
  "extract_dir": "raw",
  "pairwise": "off",
  "profiles": [
    {"name":"missing","min_acgt":null,"missing_ge":0.5,"median_fraction":null,
     "min_site_occupancy":null,"min_species":4,"min_occupancy":0.7,
     "min_reference_coverage":0.5,"min_effective_columns":300,"min_pi":1,
     "min_pair_overlap":null,"max_maffilter_removed":null},
    {"name":"relative","min_acgt":null,"missing_ge":null,"median_fraction":0.5,
     "min_site_occupancy":0.5,"min_species":4,"min_occupancy":0.7,
     "min_reference_coverage":0.5,"min_effective_columns":300,"min_pi":1,
     "min_pair_overlap":null,"max_maffilter_removed":null}
  ]
}
```

Combine each scheme independently with each profile using the same raw windows. Supply every field and explicitly disable optional thresholds with `null`, except required `min_species` and `min_occupancy`. Fractions range from 0 to 1. Equality passes minimum thresholds. Apply the following once without automatic MAFFT, TAPER, trimAl or repeated MAF filtering.

1. **Samples** are removed only within the current window if they contain no ACGT or meet any enabled exclusion. Conditions include effective length below `min_acgt`, below the raw-window median nonzero ACGT length times `median_fraction`, or missingness reaching `missing_ge`. Missingness counts gap, N, ?, X over actual alignment columns including ends. Report IUPAC separately. Validate the upstream MAF alphabet under its existing contract.
2. **Columns** without ACGT are removed. Compare the remaining fraction of ACGT-bearing samples after row removal with `min_site_occupancy`. Retain eligible invariant and polymorphic columns. Remove rows left without ACGT and recount species without iterative threshold relaxation.
3. **Windows** without variation or with fewer than four valid species are rejected. Apply `min_species`, `min_occupancy` using all original species as denominator, raw `min_reference_coverage`, filtered `min_effective_columns` and parsimony-informative count `min_pi`. Warn separately for zero PI. `max_maffilter_removed` requires sourced deletion evidence. `min_pair_overlap` requires `pairwise=all`, which can be costly for many samples.
4. **Review** uses the same sequence_metrics implementation in `metrics.tsv.gz`, with one raw-window row and one row per profile. It reports effective columns, occupancy, variable/invariant and two-to-four-state columns, PI and density over effective columns, entropy, GC, nRCFV and optional pairwise overlap. `sample_decisions.tsv.gz`, `site_decisions.tsv.gz` and `decisions.tsv` record reasons at each level. `comparison.tsv` pass fractions include empty and dropped-tail windows. Its three medians include passing windows only. The user selects a combination after reviewing sample-loss patterns and low-information warnings. Never automatically choose the most permissive or highest-yield combination.

## 3. Separate export after confirmation

```json
{
  "schema_version": 1,
  "resources": {"cpus":1,"memory_mb":4096,"disk_mb":8192,"timeout_seconds":14400},
  "compare_dir":"comparison",
  "comparison_sha256":"replace with comparison_sha256 returned by this compare run",
  "scheme":"fixed1k",
  "profile":"missing",
  "user_confirmed":true,
  "allow_overlapping":false
}
```

Set `user_confirmed=true` only after explicit selection. Sliding windows additionally require confirmed shared sites and permission for overlap. They are not independent replicates. Zero passing windows blocks export. `selected/alignments/` contains only top-level `.fasta` files passing the chosen combination, read by L3-04 through its selected manifest. `l3_inputs.tsv` records scope, paths and overlap. Preserve sample/sequence maps, conversion provenance and `filtered_maps.tsv.gz`. The latter maps final columns to raw windows and conversion units, then joins `genome_maps.tsv.gz` for strand-aware genomic intervals and `block_maps.tsv.gz` for source blocks. MafFilter `fragments.tsv.gz` can trace prefilter blocks. Reference-gap interpretation remains anchor-based. This stage delivers inputs without launching tree analysis.
