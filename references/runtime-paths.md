# Runtime paths and portable jobs

Apply the [Skill-wide user-confirmation rule](analysis-confirmation.md) to every
concrete task: confirm required inputs/choices and the proposed settings before
using them. A recommendation, default or discovered file does not authorize a
choice. Reuse still-applicable explicit confirmations, and wait for unresolved
required information before dependent execution or changes.

The Skill installation, analysis environment and research data are independent
locations. Do not copy a developer's workspace, username or tool paths into a
user's configuration. Establish paths on the machine that will execute the job.

For storage/compute clusters, follow [capability-based staging](node-local-jobs.md).
The site profile selects workspace/allowlisted tools; the scheduler wrapper
supplies allocation context; tasks declare their data and outputs. Root discovery
alone does not stage I/O, and no server name or fixed scratch path is assumed.

For new jobs, select the confirmed task IDs in the [setup wizard](../environment-setup-wizard/README.md#map-selected-stages-to-dependencies).
Export one scoped runtime per job context. The renderer also accepts repeated
`--task` with a broad runtime to restrict its executable and package checks.
An existing scoped runtime can only be narrowed. Direct Python entry points
that consume a runtime file should receive the scoped export itself.
Unscoped runtimes retain all original guards when used without task IDs.

| Location | Resolution |
|---|---|
| Bundled templates, Conda bootstrap and companion Python files | `ASTER_SKILL_ROOT`, the directory containing SKILL.md and pipeline-templates/ |
| Runner | Explicit direct/conda/mamba/micromamba choice; absolute manager executable only when a manager is used |
| Analysis environment | Optional direct-mode prefix, absolute Python/tools, context and optional package/build locks in `--runtime-file` |
| Reads, references, lineage, output, logs and scratch | Explicit project configuration on the execution host; resources/data are not bundled |

## Render locally on the execution host

Render using the scripts supplied by the installed Skill. The renderer discovers
its source installation and writes that absolute root into the job. The rendered
job may be saved in a separate analysis directory and executed from another cwd.
Do not edit the installed template in place.

```bash
skill_root=/opt/skills/aster-skill
python "$skill_root/scripts/render_template.py" \
  "$skill_root/pipeline-templates/L2-02-target-capture-assembly/captus.sh" \
  --config /work/project/captus.json --output /work/project/jobs/captus.sh \
  --runtime-file /work/site/runtime-3.10.json --task L2-02:captus
python "$skill_root/scripts/audit_templates.py" --rendered /work/project/jobs/captus.sh
```

The example paths are placeholders for verified local paths. Config still needs
the tool-specific fields reported by --list. Shell templates run in Linux/WSL or
another supported Bash environment; Windows drive paths are not execution paths
for a remote Linux job.

## Render for another machine or SLURM cluster

Install/copy the complete lightweight Skill package to a location readable on the
execution nodes. When rendering elsewhere, supply that destination root:

```bash
python /local/aster-skill/scripts/render_template.py \
  /local/aster-skill/pipeline-templates/L2-02-target-capture-assembly/captus.sh \
  --config /local/config/captus-server.json \
  --output /local/jobs/captus.sh --skill-root /shared/skills/aster-skill \
  --runtime-file /local/site/server-runtime-3.10.json --task L2-02:captus
```

All input/output/tool paths in captus-server.json must also refer to the server.
The renderer does not translate C:/... or /mnt/c/... to an SSH server path. The
target root need not exist on the rendering machine; the job validates it on
the execution host before analysis. Native Windows rendering needs an explicit
POSIX --skill-root for these templates. SLURM compute still belongs in sbatch.

## Moving the installation after rendering

An explicit runtime root overrides the recorded default:

```bash
export ASTER_SKILL_ROOT=/new/shared/skills/aster-skill
bash /work/project/jobs/captus.sh
```

Set these variables inside the SLURM wrapper, or rerender with the new target
root. The Skill package must be present and readable at that location. A script
copied by itself does not carry bundled helpers or install the analysis tools.
An invalid explicit Skill/Conda root fails with its path before analysis; it does
not silently select another installation.

Root resolution for templates using the shared bootstrap is: explicit runtime
ASTER_SKILL_ROOT → default recorded by render_template.py → the template's
position inside the intact source/package tree. Companion tools use this same
root, so moving a rendered job does not move its resource lookup.

## Newer explicit-path wrappers

RNA QC/assembly and the standalone BUSCO assessor use PYTHON_BIN, ENV_BIN_DIR and
QC_SCRIPT/PIPELINE_SCRIPT/ASSESS_SCRIPT explicitly. Set the driver path under the
verified execution-host Skill root; Python modules resolve their bundled imports
from their own installed file location. These wrappers do not use --skill-root
to fill their separate driver placeholders. If the installation moves, rerender
those placeholders. The same applies to explicit scripts/tools in WASTER jobs.

## Bind tools independently of the manager

The earlier runtime-root fix covered Skill resources. It did not freeze every
analysis environment. For new jobs, export paths from the confirmed execution
host, then pass that file when rendering. Example values below must be replaced
with verified site paths:

```bash
/opt/project/.venv/bin/python /opt/skills/aster-skill/scripts/export_runtime.py \
  --runner direct --prefix /opt/project/.venv \
  --tool mafft=/apps/mafft/bin/mafft --output /work/site/runtime.json
```

Alternatively, for a confirmed Conda environment:

```bash
/opt/envs/project/bin/python /opt/skills/aster-skill/scripts/export_runtime.py \
  --runner conda --manager-exe /opt/miniforge/bin/conda \
  --prefix /opt/envs/project --output /work/site/runtime.json
```

Use `--runner mamba` or `--runner micromamba` with its corresponding absolute
manager path when selected. The environment name does not select a backend.

Schema 2 has `runner`, `tools`, optional `prefix`, `path_entries`, `env`, `shell`
and optional `versions`, plus schema_version=2. For example:

```json
{
  "schema_version": 2,
  "runner": {"kind": "direct"},
  "prefix": "/opt/project/.venv",
  "tools": {
    "python": "/opt/project/.venv/bin/python",
    "mafft": "/apps/mafft/bin/mafft"
  }
}
```

All executable paths are absolute. New schema-2 tools may be explicitly located
outside a common prefix; no PATH scan guesses their identity. Without a prefix,
choose `--runner direct --python /absolute/python` and bind other tools explicitly.
The exporter reads existing Conda package/build records when present, but does
not require them for direct/venv tools or pretend they verify non-Conda installs.
Keep native version/interface checks in the selected analysis route. The exporter
does not install tools or choose versions, and refuses an existing output.

`--tool NAME` adds an executable from prefix/bin; `--tool NAME=/absolute/path`
declares another installed executable. `--path /absolute/directory` adds a confirmed
subprocess search directory; `--env NAME=value` records explicit context. A custom
Bash path can be given by --shell. These values are serialized and quoted, not
interpreted as shell code. If a tool needs activation hooks, select a managed
runner: an absolute filename alone does not recreate those hooks or library state.

`--runtime-file` fills CONDA_ENV, ENV_BIN_DIR and supported executable placeholders
from those bindings. Missing values or `@runtime` may be filled; a conflicting
explicit path is an error. Driver/data/reference paths remain explicit project
settings. Cross-host rendering uses the target host's runtime, without rewriting
developer or Windows paths into presumed server paths.

The rendered job uses the chosen direct or managed runner, removes the template's
legacy `conda activate`, isolates inherited PATH/Python settings, preserves managed
activation hooks, then applies explicitly recorded context. Conda metadata guards
apply only when such locks are present. Python/tool placeholders become absolute paths. Legacy
bare commands have exported Bash wrappers whose bodies call the recorded absolute
executables, including commands run by GNU parallel. Literal `command -v` checks
are bound to those paths too. Internal third-party subprocesses use the selected
recorded PATH directories and any selected manager's activation context, rather
than guessing a second analysis environment.

Moving the environment or manager requires exporting a new runtime and rerendering;
ASTER_SKILL_ROOT only relocates Skill resources. Old unbound templates retain
Conda-bootstrap compatibility for historical jobs. Use --runtime-file for new
deployments, irrespective of environment names. Existing schema-1 micromamba
files and the old exporter --micromamba option remain compatible; they do not
define a universal backend requirement.

## Verification boundary

Source audit checks bundled runtime files exist and rejects the old job-relative
bootstrap lookup. Rendered audit checks unresolved parameters and Bash syntax;
target-host file accessibility and software versions must still be checked before
submission. Path portability does not establish CAPTUS/HybPiper/GeneMiner2
parameter compatibility, sequence output correctness or biological validation.
