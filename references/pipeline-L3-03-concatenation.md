# L3-03 Concatenation, partition model selection and ML or Bayesian inference

Receive nucleotide alignments directly from [L3-02](pipeline-L3-02-sequence-evaluate.md). Read the [confirmation and selection rules](concatenation.md) first. The configurations below are examples and require actual confirmed values.

The entry point is `concatenate.py`. The legacy template name `concatenate_iqtree.sh` is supported through STEP values matrix, models, tree or bayes. Run matrix → models → tree or bayes. The third stage requires model selection and rejects the former direct MFP or fixed-model tree configuration. Render PYTHON_BIN, CONFIG_FILE, OUTPUT_DIR, STEP and RESUME=yes/no using the [execution specification](pipeline-execution.md). Legacy directory scanning arguments are disabled. Use an absolute Python executable with Biopython on the execution host and bind external engines through the [runtime configuration](runtime-paths.md). Use a new directory for each stage and execute within one node allocation. Resolve configuration-relative paths from the configuration directory. Reserve `--allow-local` for small local tests.

For [site-based inference](pipeline-L4-02-site-based.md), run only the first stage below. After reviewing the matrix and coordinates, hand it to CASTER or SVDquartets without concatenation model selection or inference. See [SNP routing](snp-routing.md).

## 1. Generate the supermatrix and partition files

```json
{
  "schema_version": 1, "user_confirmed": true,
  "input_kind": "filtered", "source_dir": "filtered",
  "statistics_dir": "post_filter_stats", "dataset_id": "D",
  "loci": "all", "copy_state": "single",
  "missing": "pad_N", "partition": "locus",
  "resources": {"cpus": 1, "memory_mb": 4096, "disk_mb": 4096, "timeout_seconds": 3600}
}
```

```bash
entry="$ASTER_SKILL_ROOT/pipeline-templates/L3-03-concatenation/concatenate.py"
"$PYTHON_BIN" "$entry" --step matrix --config matrix.json --output-dir matrix
sha256sum matrix/complete.json
```

- `filtered` accepts a complete TAPER or trimAl output directory. Recompute statistics with L3-02 `sequence_metrics.py --evaluate-inputs filtered/statistics_inputs.tsv --output-dir post_filter_stats` before review. Use only alignments, sequence maps and sample tables verified by those statistics. Reference-mapping BED column coordinates identify duplication.
- For `windows`, set source_dir to the WGA select output, statistics_dir to null and dataset_id to the selected scheme. Read l3_inputs.tsv, sequence_map.tsv and sample_map.tsv. Select one profile. Check half-open reference intervals and stop on overlap. A nonoverlapping subset may be used.
- Set `loci` to `"all"` to retain manifest order or to a confirmed ordered array such as `["gene7","gene2"]`. Each locus requires at least four distinct samples containing A/C/G/T. Preserve invariant columns, gaps, IUPAC and existing N/?, convert to uppercase and convert unknown X to N. Validate CDS triplets and whole-codon gaps.
- `missing` accepts `pad_N` or `complete`. The latter stops if any record is absent. Both retain the complete sample-table scope. Neither automatically selects copies, removes entirely missing samples or realigns sequences.
- `partition` accepts `none`, `locus`, `codon` or `locus_codon`. The last two partition by the three codon positions across the matrix or within each gene. Concatenated coordinates are 1-based and inclusive. A stride of 3 selects the same codon position every three columns.
- Inspect supermatrix.fasta, loci.tsv, records.tsv, samples.tsv, partitions.tsv, partitions.nex and summary.json. records.tsv lists records actually present. For unpartitioned data, partitions.nex still records the full interval. The matrix is written in sample batches. Reserve space for at least two matrix copies and statistics tables.

## 2. Run partition model selection separately

Show the matrix, initial partitions and sample statistics, then obtain confirmation before execution. Digests below refer to complete complete.json files in their respective directories. Confirm example versions and parameters with the user first.

```json
{
  "schema_version": 1, "user_confirmed": true,
  "matrix_dir": "matrix", "receipt_sha256": "SHA-256 of the matrix completion receipt",
  "search": "MF", "criterion": "BIC", "seed": 2000,
  "models": ["JC","F81","K2P","HKY","SYM","GTR"],
  "rates": ["E","I","G","I+G"],
  "runtime_file": "runtime.json",
  "tool_versions": {"iqtree3": "3.1.3"},
  "version_probes": {"iqtree3": {"args": ["--version"], "exit_codes": [0]}},
  "resources": {"cpus": 4, "memory_mb": 8192, "disk_mb": 4096, "timeout_seconds": 86400}
}
```

```bash
"$PYTHON_BIN" "$entry" --step models --config models.json --output-dir choice
sha256sum choice/complete.json
```

All options below use `--step models`. Confirm the downstream engine before choosing a selector. When switching, update search, tool_versions and version_probes together, and bind absolute executables in runtime.json. Use a new directory for each model selection. A completion receipt from another selection cannot be reused.

| search | Tool key | Version probe | Partition treatment |
|---|---|---|---|
| MF, MF+MERGE | iqtree3 | 3.x, --version | Retain, allow merging |
| MOOSE | raxml-ng | 2.x, --version | Retain, native models for RAxML-NG only |
| ModelTest-NG | modeltest-ng | 0.1.7, --version | Retain |
| PF2-greedy | partitionfinder2 | 2.1.1, --version | Greedy search with the PhyML backend |
| PF2-rcluster | partitionfinder2 | 2.1.1, --version | Clustering with the bundled RAxML backend |

- `MF` retains initial partitions. `MF+MERGE` may merge initial partitions. Select BIC, AIC or AICc. Unpartitioned data use one model selection across the full sequence.
- MOOSE runs independent `--moose`, limits candidate models and rate categories, and disables heuristic skipping. Preserve model modifiers from select.raxml.moose.bestModel. It produces only selected.raxml. Other engines reject this result.
- ModelTest-NG reads initial partitions with `-q` and requires substitution schemes and frequency classes. JC/F81, K2P/HKY and SYM/GTR are pairs. Selected pairs in one run must use the same frequency classes, for example all six, HKY and GTR only, or JC and K2P only. The program does not silently expand candidates. For multiple partitions, verify coordinates and criterion reports for every partition. Whole-matrix selection reads the unique selected model.
- For PF2, set seed to null because official 2.1.1 has no custom seed interface here. Explicitly set branchlengths to linked or unlinked. greedy uses the example candidate scope. rcluster also requires rcluster_percent (>0 and ≤100), positive rcluster_max, at least two partitions, models limited to GTR and rates G, I+G or both. Recover original partition membership from analysis/best_scheme.txt and validate site counts and coverage. Run this tool in its [dedicated environment](environment.md).
- Candidate scope is limited to supported nucleotide models. Select nonempty subsets of the example models and rates. E denotes equal rates, I invariant sites, G four discrete Gamma categories and I+G their combination. Stop on models that cannot be converted. Do not simplify them without authorization.
- Check original, region, iq_model, raxml_model, nst, mb_rates and frequencies in `choice/models.tsv`. Temporary search trees from model selection are excluded from final tree delivery. Each initial partition must appear exactly once. All selectors except MOOSE produce selected.nex and selected.raxml. Obtain user confirmation before stage three.

## 3A. Maximum likelihood

```json
{
  "schema_version": 1, "user_confirmed": true,
  "matrix_dir": "matrix", "receipt_sha256": "SHA-256 of the matrix completion receipt",
  "selection_dir": "choice", "selection_sha256": "SHA-256 of the model-selection completion receipt",
  "engine": "iqtree3", "support": "ufboot", "replicates": 1000, "seed": 2000,
  "runtime_file": "runtime.json",
  "tool_versions": {"iqtree3": "3.1.3"},
  "version_probes": {"iqtree3": {"args": ["--version"], "exit_codes": [0]}},
  "resources": {"cpus": 4, "memory_mb": 8192, "disk_mb": 4096, "timeout_seconds": 86400}
}
```

```bash
"$PYTHON_BIN" "$entry" --step tree --config ml.json --output-dir ml
```

IQ-TREE 3 infers trees with models in selected.nex and validates its native report. UFBoot requires at least 1,000 replicates. For RAxML-NG 2, change engine, tool_versions and version_probes to `raxml-ng` and the actual version, set support to `fbp` and confirm standard bootstrap replicates. This engine reads selected.raxml. Both routes retain native results and export `concatenation.nwk` after validating tips, branch lengths and percentage supports.

## 3B. Bayesian inference

```json
{
  "schema_version": 1, "user_confirmed": true,
  "matrix_dir": "matrix", "receipt_sha256": "SHA-256 of the matrix completion receipt",
  "selection_dir": "choice", "selection_sha256": "SHA-256 of the model-selection completion receipt",
  "runtime_file": "runtime.json",
  "tool_versions": {"mb": "3.2.10"},
  "version_probes": {"mb": {"args": ["-v"], "exit_codes": [0]}},
  "runs": 2, "chains": 4, "generations": 1000000,
  "sample_every": 1000, "diagnose_every": 5000, "temperature": 0.2,
  "burnin_fraction": 0.25, "seed": 2000, "swap_seed": 5613,
  "priors": "mrbayes_defaults", "unequal_frequencies": "dirichlet",
  "partition_rates": "variable",
  "resources": {"cpus": 1, "memory_mb": 8192, "disk_mb": 8192, "timeout_seconds": 86400}
}
```

```bash
"$PYTHON_BIN" "$entry" --step bayes --config bayes.json --output-dir bayes
```

- Bind the absolute serial MrBayes 3.2 executable as `tools.mb`. Use CPU execution with BEAGLE disabled. Require at least two independent runs and two chains per run. The diagnosis interval must be a multiple of the sampling interval, and generations a multiple of the diagnosis interval. The example generation count does not guarantee convergence.
- JC/F81, K2P/HKY and SYM/GTR map to nst 1, 2 and 6. JC, K2P and SYM fix equal frequencies. For other models, choose empirical fixed frequencies or dirichlet estimation with Dirichlet(1,1,1,1). The latter retains unequal-frequency structure and introduces a prior. Share topology and branch lengths. Unlink exchange rates, transition/transversion ratio, frequencies, Gamma shape and invariant proportion across partitions. Set partition_rates to fixed or variable, using fixed when only one final partition remains. Execute only after explicit acceptance of other priors from the corresponding version defaults.
- `analysis.nex` contains the matrix, final partitions, models and commands. `taxa.tsv` records temporary labels. Inspect posterior.run*.p, posterior.run*.t, posterior.mcmc, posterior.pstat, posterior.con.tre and diagnostics.json. Summaries include average standard deviation of split frequencies, minimum ESS, PSRF range and missing counts. Unestimated values do not establish convergence.
- `consensus.pending.nwk` restores sample labels and retains posterior probabilities on a 0–1 scale. Its status is pending_convergence_review. Review independent-run traces, split frequencies, ESS, PSRF and burn-in adequacy before drawing a final conclusion.

Use a separate directory for every stage. `--resume` reuses only complete results with matching validation. Changing the matrix or partitions requires new model selection. Changing candidate models requires rerunning stages two and three.
