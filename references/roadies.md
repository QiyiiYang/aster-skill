# L3-01 species-tree inference by genome sampling

Within the [four genome-FASTA routes](../tool-selector/references/data-routes.md#genome-fasta), ROADIES independently infers species relationships by sampling assemblies. Recommend it as a production candidate when reliable annotation is absent and sampling is acceptable. For continuous coordinates, syntenic blocks, HAL, MAF, reference windows or CASTER input, select an alignment route that provides those products. ROADIES natively delivers an unrooted species tree.

## Principles and modes

The [official workflow](https://turakhia.ucsd.edu/ROADIES/) randomly samples DNA fragments from assemblies, searches cross-species homologous regions, allows multiple copies and summarizes local trees with ASTRAL-Pro tools. Fragments need not be annotated genes. GFF, a specified reference genome, prior single-copy screening and a Cactus guide tree are unnecessary.

| User choice | Native workflow | Intended use |
|---|---|---|
| `accurate` | LASTZ search and filtering → PASTA local alignment → RAxML-NG → ASTRAL-Pro | Accuracy-focused official default, recommended as a production candidate |
| `balanced` | LASTZ search and filtering → PASTA local alignment → FastTree → ASTRAL-Pro | Control computation while retaining local alignment |
| `fast` | MashTree estimates local trees before summarization | Exploration, without a guarantee of PASTA alignments |

Follow the selected version's native combinations and actual logs. Execute the native de novo workflow without adding L3-04 start counts or UFBoot, L3-02 TAPER or physical-window filters. Do not automatically reuse its tree as a Cactus guide. Reusing topology requires independent estimation of suitable nucleotide lengths and rooting.

## Single-pass and iterative execution

- `converge=false` maps to `--noconverge`, suitable for initial assessment of available fragments, species coverage, copy composition and resource use.
- With `converge=true`, each round samples a new fragment batch from the original assemblies, searches its homologs and estimates its local trees. Add those trees and copy maps to previous rounds and reestimate the species tree from accumulated evidence. The previous species tree does not constrain the next topology. Sampled fragments can overlap.
- The [native iteration](https://github.com/TurakhiaLab/ROADIES/blob/main/workflow/scripts/converge.py) checks stopping conditions using the proportion of highly supported internal branches. See the [iteration FAQ](../tool-selector/references/comparison-guide.md#roadies-iteration). Check the installed version and round logs, distinguishing the iteration limit from support-based stopping. ASTER independently audits round support, cumulative trees, sampled FASTA and copy maps, reporting sampling-to-tree ratios, support changes and unnormalized split symmetric difference. This review metric does not alter native stopping. Small taxon sets have coarse percentage resolution, and native stopping does not establish that every branch is stable.

## Confirm before execution

The [Python 3.11 specification](../pipeline-templates/env/aster_skill_3.11.yml) covers CPU balanced and accurate dependencies. Separately verify and bind `roadies_root`, containing matching `run_roadies.py`, `workflow/` and `config/` versions. Match Snakemake to the native driver. This specification alone does not enable MashTree, GPU or placement.

1. **EN** Do you accept random sampling for species-tree inference, and which assembly represents each species? Confirm assembly versions, haplotype/subgenome representatives, masking and aliases. At least four species are required. Labels start with a letter and contain letters, digits or underscores. The user selects among multiple assemblies. **中文** 是否接受随机抽样推断物种树？请确认每个物种的代表组装、版本、单倍型或亚基因组、屏蔽状态和别名。至少四个物种，多个同种组装由用户选择。
2. **EN** Which mode, single-pass or iterative execution, deep-divergence search and comparison tree should be used? Iteration requires a user-selected persistent checkpoint directory shared across candidate compute nodes, separate from node-local scratch. Comparison trees are diagnostic. This entry supports native uniform CPU de novo sampling. Explain [ROADIES_XP placement](https://turakhia.ucsd.edu/ROADIES/roadies_xp/) separately when requested. Placement is not executed here. **中文** 请选择模式、单轮或迭代、深分化搜索和比较树。迭代需要用户指定持久共享检查点目录，与节点本地临时目录分开。比较树仅供诊断，当前入口不执行 placement。
3. **EN** Confirm fragment length, initial count, masking, uppercase fraction, homolog thresholds, copy limit, filtering and stopping parameters from the [parameter guide](../parameter-advisor/wga.md#roadies). Defaults do not replace confirmation. Single-pass supports a small trial. Iteration can increase disk and runtime substantially. **中文** 请确认片段长度、初始数量、屏蔽、大写比例、同源命中阈值、最大拷贝数、过滤和停止参数。默认值不能代替确认，迭代可能显著增加磁盘和时间需求。
4. **EN** Confirm version, [installation directory](https://turakhia.ucsd.edu/ROADIES/install/), runtime environment, compute resources, work location and outputs. Native code calls Python, Snakemake, ASTRAL-Pro and mode dependencies through PATH. Some versions use Conda internally. Check dependencies and offline behavior before execution and obtain authorization for environment changes when needed. **中文** 请确认版本、安装目录、运行环境、资源、工作位置和输出。先核查所选版本的依赖及离线能力，环境变更需有相应授权。

### Check the sampler on compute resources

Check Linux precompiled-sampler dependencies for the actual build. Bioconda 0.2.0 build `py311pl5321h7654187_0` needs `libboost_program_options.so.1.85.0`. Driver help alone misses that dependency. Copying a shared-prefix executable to a private directory can break relative library lookup. Set a verified absolute library directory in the task's `env.LD_LIBRARY_PATH` when needed.

Check the private `workflow/scripts/sampling/build/sampling` in the same environment as the task. Inspect `ldd`, run `--help` and verify mode-specific executables. Accurate mode in 0.2.0 also requires `lastz_40`, `run_seqtools.py`, `raxml-ng` and `astral-pro3`. Bioconda PASTA 1.9.3 locates tools through `CONDA_PREFIX`. The template binds that variable from the selected absolute Python path and records it in preflight, without manual activation. An explicitly inconsistent configured prefix is rejected.

```json
{
  "prefix": "/absolute/environment",
  "env": {
    "LD_LIBRARY_PATH": "/absolute/environment/lib"
  }
}
```

Verify that allocated CPUs match preview `--cores`. Individual rules can use different thread counts.

## Template

Use L3-01 `wga_stage.sh` with `STEP=roadies` or `wga_pipeline.py --step roadies`. Follow the [runtime contract](wga-workflow.md), use one allocated node and avoid login-node computation. The template does not initiate nested scheduling or pass `--clean`. Select POSIX task paths containing only letters, digits, underscores, dots, slashes or hyphens. Reserve space for uncompressed assemblies and all intermediate products.

The example follows the [native configuration](https://github.com/TurakhiaLab/ROADIES/blob/main/config/config.yaml). Single-pass and resources are illustrative. Replace paths, observed version and confirmed parameters. Iteration requires `checkpoint_dir` to be the user's shared persistent location. `genomes.tsv` contains `sample` and `genome_fasta` and can reuse L3-01 soft-masking handoff. FASTA and gzip inputs become private `assemblies/<sample>.fa` files with case preserved.

```json
{
  "schema_version": 1, "dataset_id": "example",
  "resources": {"cpus": 16, "memory_mb": 32768, "disk_mb": 102400, "timeout_seconds": 86400},
  "runtime_file": "roadies-runtime.json",
  "tool_versions": {"python": "3.11.9"},
  "version_probes": {"python": {"args": ["--version"], "exit_codes": [0]}},
  "roadies_root": "/absolute/installation/ROADIES",
  "genomes": "genomes.tsv", "mask_status": "softmasked",
  "mode": "accurate", "converge": false, "deep": false,
  "reference_tree": null, "checkpoint_dir": null, "approval_sha256": null,
  "settings": {
    "LENGTH": 500, "GENE_COUNT": 250, "UPPER_CASE": 0.90,
    "COVERAGE": 85, "CONTINUITY": 85, "IDENTITY": 65, "IDENTITY_DEEP": 40,
    "MAX_DUP": 10, "STEPS": 1, "FILTERFRAGMENTS": 0.50, "MASKSITES": 0.02,
    "SUPPORT_THRESHOLD": 0.95, "NUM_INSTANCES": 4
  }
}
```

Bind an absolute runtime Python path. Python in `path_entries` must resolve to that interpreter. Preflight checks required executable paths and hashes. Source snapshots include run_roadies.py, workflow and config, plus HOXD55.q for deep divergence. Resolve table and environment paths relative to JSON, and assembly paths relative to TSV. Accepted mask states are `softmasked`, `unmasked`, `hardmasked` and `mixed`. They record provenance without remasking.

```bash
"$PYTHON_BIN" "$ASTER_SKILL_ROOT/pipeline-templates/L3-01-alignment/wga_pipeline.py" \
  --step roadies --config preview.json --output-dir preview
```

Preview checks inputs, configuration, absolute executable paths, hashes and sampler libraries, writes `roadies_review.json` and does not infer trees. Show species, masking, mode, parameters, native command and resources for user confirmation. After approval, replace only configuration `approval_sha256` with preview `complete.json` value `result.review_sha256` in a new configuration. Changed input paths or files require a new preview.

```bash
"$PYTHON_BIN" "$ASTER_SKILL_ROOT/pipeline-templates/L3-01-alignment/wga_pipeline.py" \
  --step roadies --config approved.json --output-dir result
```

Run the [native driver](https://github.com/TurakhiaLab/ROADIES/blob/main/run_roadies.py) from its own directory. The template creates a private copy with a fixed output subdirectory. Iteration can rewrite configuration inside that copy. Preserve original parameters in the review. `--resume` reuses only complete matching results. Verify dependencies, memory and temporary space against the selected installation and allocation.

Iteration saves lightweight completed-round checkpoints to `checkpoint_dir`. SHA-256 validation permits continuation in a new node's scratch. The user selects this persistent path, which must be visible to all candidate nodes and survive job completion. Single-pass requires `checkpoint_dir=null`. Existing configurations must add the field.

## Output checks

- [Native outputs](https://turakhia.ucsd.edu/ROADIES/usage/) are under `native/output_files`. Verify that `roadies.nwk` is one tree whose tips exactly match input labels, and retain `roadies_stats.nwk`. Review support, representatives and completeness before interpretation. There is no presumed outgroup.
- `roadies_outputs.tsv` records result-relative paths, hashes and pending evaluation. Single-pass uses `genetrees/gene_tree_merged.nwk` and `genes/mapping.txt`. Iteration uses [cumulative outputs](https://github.com/TurakhiaLab/ROADIES/blob/main/workflow/scripts/converge.py) `converge_files/master_gt.nwk` and `master_map.txt`, rather than only the final round. Check actual rounds, stopping reason, supported-branch proportion and sampling stability. Record count is not the number of independent eligible loci.
- When the current round contains `genes/*.fa.aln`, `current_alignments.tsv` lists them for review. This is neither a complete multi-round set nor an eligibility guarantee. Check copy-to-species mapping, filtering, coordinates and overlap before reuse. No `wga_inputs.tsv` is generated. Do not automatically concatenate current-round alignments into a genome-wide matrix.
