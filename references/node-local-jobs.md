# Generic cluster execution with capability profiles, staging and publication

Apply the [Skill-wide user-confirmation rule](analysis-confirmation.md) to every
concrete task: confirm required inputs/choices and the proposed settings before
using them. A recommendation, default or discovered file does not authorize a
choice. Reuse still-applicable explicit confirmations, and wait for unresolved
required information before dependent execution or changes.

Adapt to resource allocations and storage capabilities. The core executor does not assume login-node names,
compute-node names or a fixed scratch path. A profile describes site capabilities and a task spec
describes analysis. A scheduler wrapper requests resources and supplies a common execution context.

| Layer | Configuration |
|---|---|
| Scheduler backend | Resource requests, allocation ID, nodes, CPU, memory and early termination signals |
| Site capability profile | Explicit work path or environment variable, local-filesystem requirement, shared tools/Conda root and skill location |
| Analysis task spec | Inputs, references, JSON/TSV configuration, command, disk budget, persistent result directory and handoff manifests |
| Execution | Verified staging, configuration relocation, local rendering, execution, failure recovery and persistent handoff publication |

## Scheduler-neutral interface

The core accepts these variables from an allocated-resource wrapper.

```text
ASTER_ALLOCATION_ID       Allocation ID
ASTER_ALLOCATION_NODES    Node count (currently must be 1)
ASTER_CPUS_PER_TASK       Available CPU count
ASTER_MEMORY_MB           Available memory in MB (checked when explicitly provided)
ASTER_SCHEDULER           Backend name for provenance
ASTER_WORK_ROOT           Verified task work root (optional)
```

`execution_context.py` also retains Slurm-variable compatibility. RNA QC/assembly, BUSCO
and WASTER read the common interface without making scheduler names algorithmic conditions.
The current backend is `cluster/slurm_stage_run.sh`. Other scheduler wrappers can
map the same interface. Native PBS/LSF/Kubernetes allocation, signals and cleanup have not been accepted.
Production execution requires allocation. --allow-local is reserved for explicitly selected small tests.

## Workspace and profile

Look up scratch_root in the task/profile, or the environment variable named by scratch_env.
Otherwise read only ASTER_WORK_ROOT and TMPDIR. Stop if absent without guessing host paths.
By default, require a recognized local filesystem. A site can explicitly list
verified local_filesystems. Stop on unknown types. Non-NFS alone does not prove local storage.
A site intentionally using shared work storage can explicitly set
require_local_scratch=false. Isolated staging still occurs, without implying a copy-free optimization.
Filesystem detection currently uses Linux findmnt. Other platforms require adaptation and validation.

Example profile with placeholder paths requiring site verification follows.

```json
{
  "scratch_env": ["SITE_JOB_WORK", "TMPDIR"],
  "require_local_scratch": true,
  "skill_root": "/shared/skills/aster-skill",
  "env_bin_dir": "/shared/env/bin",
  "allow_shared_paths": ["/shared/env"]
}
```

Actual scratch_root and conda_base_path may also be specified. forbidden_hosts is an optional
site restriction with no default hostname list. Task fields override matching profile defaults.
Allocation context and site configuration express storage/login roles without guessing from names.

## RNA QC task-spec example

The following task uses the profile above. Original samples.tsv/qc.json follow L1-02,
and read/adapter references must match declared inputs. Set budgets using actual data scale.

```json
{
  "run_name": "rna_qc_A",
  "storage_dir": "/storage/project/qc_attempt01",
  "output_budget_bytes": 17179869184,
  "inputs": [
    {"source": "/storage/project/R1.fq.gz", "target": "inputs/R1.fq.gz"},
    {"source": "/storage/project/R2.fq.gz", "target": "inputs/R2.fq.gz"},
    {"source": "/storage/project/adapters.fa", "target": "inputs/adapters.fa"}
  ],
  "configs": [
    {"source": "/storage/project/samples.tsv", "target": "config/samples.tsv", "format": "tsv"},
    {"source": "/storage/project/qc.json", "target": "config/qc.json", "format": "json"}
  ],
  "command": [
    "/shared/env/bin/python", "{skill}/pipeline-templates/L1-02-rna-seq-qc/rna_qc.py",
    "--samples", "{work}/config/samples.tsv", "--config", "{work}/config/qc.json",
    "--output-dir", "{output}"
  ],
  "timeout_seconds": 172800,
  "exports": [
    {"source": "outputs/cleaned_reads.tsv", "target": "cleaned_reads.tsv", "format": "tsv"}
  ]
}
```

inputs accepts files and directories. configs accepts JSON and headered TSV. Declared absolute
and resolvable relative input paths become workspace paths. Undeclared shared configuration paths fail. List software
paths in allow_shared_paths without copying a full Conda environment. Declare large reads, references, lineages and probes as inputs.
Verify staged inputs and runtime code with per-file SHA-256. Copy lightweight skill runtime files and exclude research data.
File symlinks are copied by content. Directory symlinks require an explicit staging strategy.

`{work}`, `{output}`, `{tmp}` and `{skill}` denote task root, results, temporary files and runtime code.
ASTER_TASK_ROOT/ASTER_OUTPUT_ROOT/ASTER_SCRATCH_ROOT/ASTER_SKILL_ROOT
and TMPDIR expose those paths. Original data and source configuration remain unchanged.
output_budget_bytes estimates output and intermediate storage in addition to inputs. It is not an exclusive disk quota.

## Render shell modules after relocation

Copying an old shell script containing shared absolute paths does not automatically redirect I/O locally.
For modules such as L2-02, declare localized parameter JSON and add the following spec entry.

```json
{
  "render": [{
    "template": "pipeline-templates/L2-02-target-capture-assembly/captus.sh",
    "config": "config/captus.json",
    "target": "jobs/captus.sh",
    "runtime": "config/runtime-3.10.json"
  }],
  "command": ["bash", "{work}/jobs/captus.sh"]
}
```

captus.json read/probe paths map to inputs. OUTPUT_DIR can use `{output}`.
Stage runtime JSON through configs. List its environment prefix, optional manager,
executables and absolute path_entries, including system directories, in allow_shared_paths.
After relocation, the renderer binds absolute paths with --runtime-file. direct requires no environment manager or Conda metadata.
conda/mamba/micromamba use an explicitly selected execution entry and no longer
rely on automatic Conda-base discovery. Older render entries without runtime retain compatibility.
Use `{tmp}` for RNA assembly --scratch-root.
Stage BUSCO lineage as a directory. The complete task/profile invocation follows.

```bash
python /shared/skills/aster-skill/pipeline-templates/cluster/stage_run.py \
  --profile /storage/project/site.json --spec /storage/project/task.json
```

Run this command only within allocated resources. Slurm users render slurm_stage_run.sh,
setting PYTHON_BIN/STAGE_SCRIPT/SPEC_FILE/PROFILE_FILE and scheduler parameters. Leave PROFILE_FILE
empty when no profile is used. Create LOG_DIR on persistent storage in advance and fix nodes at 1.

## Publication and handoff

```text
storage_dir/
  submitted_spec.json, status.json
  artifacts/
    outputs/       Original production outputs and checkpoints, with bytes preserved
    config/        Effective execution configuration
    metadata/      Staging verification, provenance, node and exit status
    jobs/          Locally rendered module scripts, when present
    payload.log, payload.command.json, render_*...
  artifact_manifest.json
  exports/         Persistent manifests for the next stage
  complete.json    Published after execution, transfer and handoff verification all succeed
```

Downstream reads exports manifests such as cleaned_reads.tsv/protein_inputs.tsv, which point to
persistent artifacts/outputs files. Preserve original local paths in source manifests/logs as provenance.
Do not rewrite checkpoints and break hashes. Missing files or unpublished temporary paths block success publication.

Explicit exports that reference each other point to their corresponding persistent exports copies.
Ordinary products not declared as exports still point to artifacts/outputs. Verify and copy all declared manifests
before relocating their contents. Only published complete.json and COMPLETE status allow downstream handoff.
For example, declare BUSCO l3_inputs.tsv, dataset/sequence_map.tsv and dataset/busco_results.tsv
together to preserve locus paths and accessible native sequence provenance.

On nonzero exit, timeout or an early signal, stop the workload process group and attempt to transfer existing outputs/logs.
The Slurm wrapper provides early USR1 with configurable transfer time. Other schedulers need equivalent validation.
Hard kills, node failures and storage interruptions can prevent transfer. Do not publish success. Retain workspace and failure state.
status.json records node and workspace locations. Recovery follows site capabilities without guessing mount aliases.

storage_dir must identify a new attempt. Workspaces are not deleted automatically. Inputs, runtime code and tmp are not
copied back wholesale, while all outputs are transferred. Plan scope and capacity. Native --resume across new workspaces or nodes
is not automatic because signatures include absolute paths. A new attempt reruns without silently merging old results.
Sites that automatically remove temporary work disks must reserve transfer time and document recovery limitations.

The executor does not establish validation of every analysis method or implement any separately deferred RNA-to-OrthoFinder adapter.
