# L3-04 Nucleotide gene trees, window trees and multicopy family trees

Follow the [user confirmation rules](analysis-confirmation.md) to confirm reviewed loci, species/copy mappings, route, selector, criterion, search engine, seed, software versions and resources. Example values illustrate the format. See the [selection guide](gene-trees.md) for parameter discussion.

## Independent entry point

`gene_trees.sh` is a renderable template using `PYTHON_BIN`, `CONFIG_FILE`, `OUTPUT_DIR` and `RESUME=yes/no`. Bind the execution host's skill root and absolute Python path. Legacy `INPUT_DIR`, `B10K_PIPELINE_DIR` and `CONDA_ENV` arguments cannot be reused directly. The commands below may also run within a single allocated compute node.

```bash
/absolute/python /absolute/skill/pipeline-templates/L3-04-gene-trees/gene_trees.py \
  --config /absolute/analysis.json --output-dir /absolute/new-result
```

Small synthetic tests may explicitly use `--allow-local`. Cluster jobs use [node-local staging](node-local-jobs.md), with configuration, manifests and paths adjusted to staging. The script has no dependency on a specific hostname, external project scripts, bc or nw_ed. Biopython validates trees and labels internal branches. Python ≥3.10 is required. `runtime_file` follows the [environment binding specification](environment.md). Tools may be explicitly bound across prefixes.

## Input constraints

Each task contains one dataset_id, one sequence type and one copy state. Read only files listed in the manifest. Required TSV columns are `dataset_id locus path sequence_kind`. Resolve relative FASTA paths from the manifest directory and other relative paths from the JSON directory. `sequence_kind` is `nt` or `cds`. CDS requires whole-codon columns and gaps. Analyze each locus under one nucleotide model. Unaligned sequences, proteins and SNP-only ascertainment-correction tasks are unsupported direct inputs.

| input_kind | Required files and review |
|---|---|
| windows | L3-02 select `l3_inputs.tsv` or a relocated release manifest, with `profile reference_sequence start0 end0 overlapping`. Use the confirmed one-sample-per-species design. `sequence_map=null` means FASTA labels are sample IDs. Do not mix profiles |
| filtered | Review post-filter statistics and confirm retained loci. Select aligned nucleotide rows with `filter_state=selected_filters_complete` from L3-02 `statistics_inputs.tsv`, using the matching `sequence_map.tsv`. `pending` means no automatic upstream admission. Set `user_confirmed=true` only after explicit user acceptance |
| reviewed | External evaluated matrices require `evaluation_state=accepted` on every row and an explicit ID map |

The mapping table requires `locus record_id sample` and optionally `dataset_id`. Each locus record must match one mapping. `single` allows one sequence per sample and outputs sample labels. `family` uses globally unique gene IDs as tips, retaining multiple copies and a gene-to-sample table for separate downstream ASTRAL-Pro evaluation. Labels allow letters, digits, underscores, hyphens and dots, starting with a letter, digit or underscore. Require at least four distinct samples, definite ACGT in each sequence, equal lengths and variation.

## Example execution configuration

```json
{
  "schema_version": 1,
  "manifest": "selected/l3_inputs.tsv",
  "sequence_map": null,
  "input_kind": "windows",
  "copy_state": "single",
  "user_confirmed": true,
  "runtime_file": "runtime.json",
  "route": "traditional",
  "selector": "modelfinder",
  "engine": "iqtree3",
  "criterion": "BIC",
  "support": "ufboot",
  "ufboot_replicates": 1000,
  "starts": "auto",
  "seed": 2000,
  "threads_per_locus": 1,
  "max_concurrent": 2,
  "retries": 1,
  "resources": {"cpus":2,"memory_mb":8192,"disk_mb":1024,"timeout_seconds":1800},
  "tool_versions": {"iqtree3":"3.1.3"},
  "version_probes": {"iqtree3":{"args":["--version"],"exit_codes":[0]}}
}
```

The corresponding direct binding example follows.

```json
{
  "schema_version": 2,
  "runner": {"kind":"direct"},
  "tools": {"python":"/absolute/bin/python","iqtree3":"/absolute/bin/iqtree3"},
  "path_entries": ["/absolute/bin","/usr/bin","/bin"]
}
```

List only tools actually used in `tool_versions` and `version_probes`, using the same keys as runtime. Probe `caster-site` with `--help` and the other three with `--version`. Use locally verified return codes and versions. Total concurrent locus threads must fit the CPU allocation. Timeouts apply to each external invocation. The scheduler manages total job duration. Retry count is the maximum additional attempts after initial failure. Allocate seeds in manifest order with a locus stride equal to the greater of 7 and the largest explicit or matched start count in the batch.

All combinations require `iqtree3`. The default is `support=ufboot`, with `ufboot_replicates=1000` or a larger integer. For `support=alrt`, omit the replicate field. Both support methods preserve branches without threshold contraction.

Traditional routes default to `starts=auto`. CASTER defaults to `starts=match`, requiring `match_dir` to point to complete traditional RAxML-NG results for the same dataset. A summary tree alone is insufficient. Copy that entire directory during staging. Both RAxML-NG routes may instead use the same explicit positive `starts`, omitting `match_dir`. IQ-TREE 3 maintains its own candidate set. Its NNI candidate count cannot substitute for RAxML-NG search count.

## Results and failure handling

- `plan.json` records configuration, manifests, inputs, code and tool fingerprints. `status.tsv` records success, failure, model and final internal bipartition counts per locus. `loci/<locus>/` retains the original ML tree `best.nwk`, final `result.nwk`, `inference.json`, commands, logs, mappings and completion receipt.
- Any failure returns nonzero and prevents a new incomplete tree-set release. Retain failed temporary directories for diagnosis. `--resume` requires matching inputs, configuration, versions and code, validates output hashes per locus and reruns only missing results. Use a new directory for corrupt results or changed analysis plans.
- `published/trees/*.nwk` and `published/all_gene_trees.nwk` follow manifest order. `gene_trees.tsv` records status, and `tip_map.tsv` retains original IDs, tip labels and analysis units. `retained_splits=0` means no effective internal bipartition remains and requires review. It cannot be treated as a supported branch.
- `published/support.json` records method, scale, replicates and downstream advice. Per-locus `ml_searches`, `unique_start_topologies` and `iq_nni_candidates` separately record searches, CASTER starting topologies and initial IQ-TREE NNI candidates. Recommend wASTRAL for weakly supported single-copy trees, using `-S` for UFBoot and `-L` for aLRT without mixing scales. Hand the complete `published/` directory to [L3-05](pipeline-L3-05-gene-tree-evaluate.md) for statistics, optional TreeShrink and review. L4-01 runs species-tree inference separately.
