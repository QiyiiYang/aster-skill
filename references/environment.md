# Environment and tool runtimes

Start with the [Environment Setup Wizard](../environment-setup-wizard/README.md) for discovery, scope, confirmation and acceptance. This reference documents profiles and individual components. Use the confirmed task IDs in the [dependency catalog](../environment-setup-wizard/dependencies.json) to select only the required tools and locks.

For [L3-03](concatenation.md) and [L3-04](gene-trees.md), bind the actual executables by absolute path.
ModelFinder uses IQ-TREE 3 and MOOSE uses RAxML-NG 2. ModelTest-NG uses
`modeltest-ng`, MrBayes uses `mb` and PartitionFinder 2 uses `partitionfinder2`.
Check the chosen executable and its version on the execution node. The CASTER
multi-start route uses CASTER, ModelTest-NG, IQ-TREE and RAxML-NG.

Apply the [Skill-wide user-confirmation rule](analysis-confirmation.md) to every
concrete task: confirm required inputs/choices and the proposed settings before
using them. A recommendation, default or discovered file does not authorize a
choice. Reuse still-applicable explicit confirmations, and wait for unresolved
required information before dependent execution or changes.

Bind the paths and execution context on the user's actual execution host. The
Skill does not require a particular server, home directory, environment name or
package manager. Existing environment names and the provided Python profiles are
deployment examples; tool compatibility still needs checking on each target host.

## General runtime contract

Use `--runtime-file` with absolute tool paths and an explicit runner:

| Runner | Invocation | When appropriate |
|---|---|---|
| `direct` | The recorded absolute executable | venv, standalone/system/module-provided tools, or an environment whose required context is explicitly supplied and verified |
| `conda` | Absolute Conda `run --no-capture-output --prefix ...` | Conda activation hooks/environment setup are needed |
| `mamba` / `micromamba` | Absolute selected manager `run --prefix ...` | The corresponding manager supplies the required environment setup |

An absolute executable determines which program runs, but does not alone recreate
all activation hooks, library variables or subprocess search paths. Direct mode
is supported without a manager or Conda metadata; do not silently replace a
required managed initialization with direct execution. Managed execution preserves
its activation-hook settings. See [Conda activation](https://docs.conda.io/projects/conda/en/stable/user-guide/tasks/manage-environments.html#activating-an-environment).

Schema 2 supports explicit standalone executable paths outside a prefix, optional
prefix for direct tools, explicit PATH directories and environment variables.
No manager or environment is selected by guessing names. Record the chosen
context before a concrete run; do not mix different Python library trees. For a
tool requiring another Python environment, use its own confirmed subprocess
runner rather than assuming that adding its bin directory is sufficient.

## Provided profiles and invocation

Profile names identify tested combinations. Check the actual interpreter and dependencies before proposing a replacement environment.

| Profile | Profile Python | Role |
|---|---|---|
| `aster_skill_2.7` | 2.7.18 | Legacy PartitionFinder 2.1.1 runtime. QuIBL may reuse the interpreter with separate private dependencies. |
| `aster_skill_l5_py39` | 3.9.23 | Isolated L5 descriptive tools; PHLAG's declared Python 3.9 requirement and Twisst's legacy NumPy compatibility |
| `aster_skill_3.10` | 3.10.20 | QC/RNA/target recovery/mapping/alignment/tree tools and WGDI, including ModelTest-NG 0.1.7 and MrBayes 3.2.10 |
| `aster_skill_3.11` | 3.11.18 | [ROADIES CPU dependencies](../pipeline-templates/env/aster_skill_3.11.yml) for balanced and accurate. The [native driver](roadies.md), Boost 1.85 sampler library and PASTA prefix are runtime-preflighted |
| `aster_skill_3.12` | 3.12.15 | BUSCO 6.1.0 and OrthoFinder 3.2 with combined dependencies |

Use the confirmed runner and execution-host paths. Export the selected runtime with
[export_runtime.py](../scripts/export_runtime.py) and render using --runtime-file.
That binds Python/tools and optional Conda package/build guards; see [runtime paths](runtime-paths.md).
Never concatenate these environments' libraries or bin directories. The earlier
Skill-root repair remains necessary for companion scripts, but did not itself
freeze the environment.

## Optional PartitionFinder 2 runtime

Keep the L3-03 driver on the supported Python 3 profile. For PartitionFinder 2.1.1, use the isolated [Python 2.7 dependency profile](../pipeline-templates/env/aster_skill_2.7.yml).
Never activate it for the overall workflow. The legacy interpreter is end-of-life.
Use a trusted installation and trusted inputs, and avoid exposing this runtime as a service.

The profile installs dependencies. For the official [v2.1.1 archive](https://github.com/brettc/partitionfinder/releases/tag/v2.1.1),
the tested GitHub codeload tarball has SHA-256
`ccf3718996ee6ca496909b4b97d2b075028e0543eba3bc47a8c14b689c84e061`.
Preserve the bundled programs and source tree at `$prefix/opt/partitionfinder-2.1.1`.
Bind an executable `$prefix/bin/partitionfinder2` that reports the version with
`--version` and runs the entry with its own Python. Example for Linux x86-64:

```bash
#!/bin/bash
set -eu
d=$(cd -- "$(dirname -- "$0")/.." && pwd -P)
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export NUMEXPR_MAX_THREADS=1 NUMEXPR_NUM_THREADS=1
unset PYTHONHOME PYTHONPATH
export PATH="$d/bin:$PATH"
if [ "${1:-}" = "--version" ]; then
  grep '^__VERSION__' "$d/opt/partitionfinder-2.1.1/partfinder/main.py"
  exit 0
fi
exec "$d/bin/python" -s "$d/opt/partitionfinder-2.1.1/PartitionFinder.py" "$@"
```

Use a direct runtime binding for the wrapper. Check a small greedy and rcluster
example on a compute host before relying on either backend. Other sites can
supply a compatible isolated executable instead of this layout.

## Legacy bootstrap compatibility

Historical unbound templates can still source `pipeline-templates/env/conda_init.sh`.
The bound renderer removes that source/activation block. The following
discovery behavior applies only to those old, unbound jobs, not the new profiles.

The bundled file is located through the execution-host ASTER_SKILL_ROOT, recorded
by the renderer or explicitly overridden at runtime; it is independent of the
job's directory/cwd. See [runtime paths](runtime-paths.md). Skill and Conda roots
are separate. An invalid explicitly supplied Conda base stops before analysis.

Conda discovery order:

1. `CONDA_BASE_PATH` pointing to a Conda base installation;
2. the legacy `CONDA_ENV_PATH` alias;
3. common Anaconda/Miniconda base paths;
4. `conda shell.bash hook` when Conda is already on `PATH`.

After legacy initialization, templates activate their rendered CONDA_ENV. Do not
use this discovery mode for a new task in a versioned profile.

## Installation boundary

The main profile definitions are
[aster_skill_3.10.yml](../pipeline-templates/env/aster_skill_3.10.yml) and
[aster_skill_3.12.yml](../pipeline-templates/env/aster_skill_3.12.yml). They record
installed versions; per-site explicit exports retain exact dependency builds and
sources. A fresh solve on another platform/site still needs inspection and native
verification before publishing its runtime. The optional [3.11 profile](../pipeline-templates/env/aster_skill_3.11.yml) supplies ROADIES dependencies and [2.7](../pipeline-templates/env/aster_skill_2.7.yml) isolates PartitionFinder 2 dependencies. Neither includes the complete application. Follow the wizard for additional components.

`pipeline-templates/env/install.sh` uses an explicitly supplied absolute
ENV_MANAGER_EXE, explicit ENV_MANAGER_KIND (conda/mamba/micromamba), a complete
new prefix, and a reviewed absolute YAML path. The old MICROMAMBA_EXE-only call
remains compatible with that site's existing usage. It
refuses existing targets; it does not choose a Python version or update old envs.

## Route-level verification

### OrthoFinder version policy

Keep the project release pinned during analysis. Record the version, build and executable path. Stop on mismatch and review upgrades separately.

The update target checked on 2026-12-05 is
[OrthoFinder 3.2](https://github.com/OrthoFinder/OrthoFinder/releases/tag/v3.2).
It requires Python >=3.11, according to the
[official requirements](https://github.com/OrthoFinder/OrthoFinder#system-requirements).
Check the installed version on the execution host.

### Split rationale and verification boundary

The combined core/BUSCO solve failed on MUSCLE: BUSCO's SEPP/PASTA needs <4,
whereas CAPTUS needs >=5. Separate BUSCO instead of forcing incompatible tools
into one prefix. This conflict is with CAPTUS, not evidence that BUSCO and
OrthoFinder must be separate. A combined BUSCO/OrthoFinder Python 3.12 solve
succeeded, retaining MUSCLE 3.8.1551 for BUSCO/PASTA and FAMSA for OrthoFinder's
default alignment path. Do not claim this verifies OrthoFinder's optional
MUSCLE-5 command; selecting that method requires a compatible explicit executable
and separate validation. The existing Python 3.10 binary builds do not establish that
their tools universally require Python 3.10. OrthoFinder 3.2 does have a declared
Python >=3.11 minimum. Keep Cactus and unresolved specialist tools separate.

Verify the selected components on the actual execution host. Check access to BUSCO lineage resources separately.
Do not silently replace GeneMiner2 with TipSeek or infer its version from an env
name. For SOI **1.3.15**, verify lazy-property 0.0.1 and MCL 22.282. Read the
[WGDI/SOI contract](synteny-orthology.md) for the native OrthoFinder-format adapter
and resource-controlled MCL path; do not assume an old SOI directory reader can
read OrthoFinder 3.2 combined compressed ortholog files.

### SOI source provisioning and shared use

The core YAML includes the required lazy-property/MCL dependencies. After creating
that profile, install the pinned SOI source into its actual Python prefix:

```bash
/absolute/core-prefix/bin/python -m pip install --no-deps --no-build-isolation \
  'https://github.com/zhangrengang/SOI/archive/3cb9f3f723b1cd39f037c83c26b6899d090a2045.tar.gz'
/absolute/core-prefix/bin/soi --version
```

Source building imports SOI's existing Python dependencies, so the core dependency
environment must already exist and build isolation is disabled deliberately.
Record the wheel checksum and verify the dependencies in the chosen environment.
Only this source provision step uses pip; it does not resolve or upgrade packages.
The core YAML alone does not perform this post-install step.

`export_runtime.py` automatically discovers **soi and mcl** in the selected
prefix and exports absolute executable paths. Conda metadata locks cover MCL
and lazy-property; SOI's source/wheel identity is recorded in its deployment
receipt, and the pipeline checks its explicit expected version. These mechanisms
remain independent of a particular server, manager or account.

For a shared installation, use a prefix visible on the site's shared filesystem
and grant intended users directory traversal, module readability and executable
permissions. Node-local scratch is temporary build/test storage. Each user keeps
their own run outputs and caches; environment installation paths must not refer
to another user's private source checkout or temporary build directory.

Select a profile per module with `CONDA_ENV`/an explicit subprocess environment;
do not merge both Python environments' PATH/library trees. Existing templates
support explicit bindings; each concrete data workflow and any additional
cross-environment handoff still requires its route-level checks.

Check only the tools required by the selected workflow and record both executable path and version. Common tools include `fastp`, `falco`, `multiqc`, GNU `parallel`, CAPTUS, HybPiper, GeneMiner2, BUSCO, MAFFT, ClipKIT/trimAl, IQ-TREE, RAxML-NG, ASTRAL/wASTRAL, CASTER, WASTER, Dstar, Julia/TAPER, TransDecoder, CD-HIT, and OrthoFinder.

On configured remote environments, do not add Conda/Mamba channel flags unless the project policy changes.

The L3-02 missingness/TAPER runner binds an absolute Julia executable/version and
official `correction_multi.jl` script/SHA256. Julia's ArgParse package must be
available in an explicitly selected project or load path before running. Use an
isolated project/depot for provisioning when it is absent; a Python-versioned
profile name does not establish this Julia dependency. The wrapper preloads
ArgParse before including TAPER, so a missing package fails instead of invoking
upstream's runtime `Pkg.add` fallback. Record the Julia project/manifest and depot
context; do not upgrade an unrelated shared environment to satisfy this step.

### Isolated TAPER provisioning and trimAl

`aster_skill_3.10` supplies trimAl 1.5.1 and AMAS 1.0. Julia is a separate
language runtime, so the Conda YAML alone does not install Julia's ArgParse.
Use `pipeline-templates/env/setup_taper.py` to provision a **new** runtime
directory from an explicitly verified local official TAPER source, under the
selected absolute Julia executable. It requires exact Julia and ArgParse
versions plus the TAPER SHA256, pins ArgParse, and records the project/manifest
hashes. It refuses an existing target; failed provisioning retains its logs.
Provision on a compute allocation (or explicitly use `--allow-local` elsewhere).

```bash
/absolute/prefix/bin/python /absolute/skill/pipeline-templates/env/setup_taper.py \
  --julia /absolute/prefix/bin/julia --julia-version 1.10.4 \
  --taper-source /absolute/verified/correction_multi.jl --taper-sha256 VERIFIED_SHA256 \
  --argparse-version 1.2.0 --output-dir /absolute/prefix/share/aster-skill/taper-1.0.2
```

Use the resulting `runtime.json` receipt to bind `--julia-project` and
`--taper-script`/hash. Export its explicit `JULIA_PROJECT`, `JULIA_DEPOT_PATH`
and `JULIA_LOAD_PATH=@:@stdlib` through `export_runtime.py --env NAME=value`
when rendering a job, or set them **after** the selected manager's activation.
`JULIA_DEPOT_PATH` must be the sole runtime depot, without a trailing colon.
The runtime exporter records Julia, trimAl and AMAS package versions and absolute
Julia/trimAl/AMAS executables; no server prefix or manager type is inferred.
TAPER analysis only preloads dependencies and does not install them.

trimAl is selectable in L3-02 using `--cleaner trimal`, a pinned absolute tool
and an explicit user-selected method; it does not need Julia. Both alternatives
share the confirmed per-record missingness screen. See the module interface.

### WGA tool runtimes

The independent [WGA stages](wga-workflow.md) accept existing annotation/Cactus
installations through the same generic runtime file. The exporter discovers
BuildDatabase, RepeatModeler, RepeatMasker, cactus, cactus-hal2maf, hal2maf,
halValidate, halStats, taffy and maffilter when present in the explicitly selected locations.
Do not assume these are installed in either Python-version core environment or
merge their dependencies automatically. Export separate runtimes as needed,
with tool paths, PATH entries, manager/direct runner and per-stage version probes.
An explicitly selected isolated noDupes adapter uses the Cactus environment's
Python and pinned installed source, without editing the shared installation.
For AlnFilter2 bind the absolute Bio++ MafFilter 1.3.1 executable as
`maffilter` and bind `python` for the stage runner. Confirm the banner and
effective options. The UCSC mafFilter program and mafTools name selector
have different interfaces. An isolated binary with its own libraries can be
bound through a wrapper. Do not change the environment-wide library path.

## L4 site-based tools

Verify the selected CASTER executable independently. Site and pair releases can differ.
For PAUP*, check the [official distribution](https://phylosolutions.com/paup-test/),
license, platform and linked libraries. For a compatible Linux target and approved
prefix, the optional `pipeline-templates/env/install_paup.py --prefix /absolute/environment`
checks archive and binary SHA-256 values and refuses a different existing binary.
Verify the linked libraries on the intended execution node. Bind the confirmed
absolute `paup` path independently of the manager. The skill does not bundle PAUP*.

## L5 environment

Use the [setup wizard](../environment-setup-wizard/README.md) and select only confirmed task IDs. The L5 entries inventory dependencies for individual analyses. Keep the driver on Python 3.10 or later. A profile listed for a subprocess does not change the driver. Install into dedicated directories, verify upstream archives or commits and bind commands by absolute path with the direct runner. No particular environment manager, cluster path or scheduler is required.

| Task family | Runtime and checks |
|---|---|
| Dstar, Dstar-branch and CASTER | Check each ASTER executable separately. Test four samples with known pattern counts, branch output and fixed-tree scoring. WASTER uses the L5-02 entries directly. |
| IQ-TREE concordance and Quartet Sampling | Check gCF/gDF on a known split. Bind the Quartet Sampling Python entry point and pass a separate absolute RAxML-NG engine path. Check the number of sampled replicates and output scores. |
| Phytop, Twisst and PHLAG | Create the isolated [Python 3.9 profile](../pipeline-templates/env/aster_skill_3.9.yml). Pin a reviewed Twisst source and install PHLAG separately from its source with this interpreter. Check annotated-tree output, topology weights and a known ordered quartet example. |
| PhyParts and optional DensiTree | Bind separate Java jar wrappers. Check conflict counts. DensiTree needs a display for interactive use. |
| MSCquartets | Set an isolated R library in an Rscript wrapper. Check quartet counts on a known set of trees. |
| QuIBL | Use a dedicated wrapper for the legacy Python 2.7 interpreter and its private dependency directory. Do not mix legacy packages into the driver. Test on the upstream small example with bounded workers. |
| SNaQ and PhyloNetworks | Pin a Julia project and depot. Check the sparse solver ABI and a small fixed-seed optimization. Use a writable job-local cache before the shared depot when needed. |
| Dstar_BPP | Bind both Dstar and BPP. Test MSci model creation separately. Confirm screening, priors, controls, convergence and model comparisons before any analysis. |

For applications outside an environment prefix, add each wrapper with `--tool NAME=/absolute/path` to `export_runtime.py`. Record exact versions and checksums separately for tools without package metadata. Dsuite and HyDe are excluded from native execution. An environment receipt does not establish that the L5 analysis or its biological interpretation is validated.
