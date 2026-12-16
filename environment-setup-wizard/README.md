# Environment Setup Wizard

Use the [response language](../references/bilingual-interaction.md) for every reply. The English and Chinese examples are alternatives. Present only the selected version unless the user explicitly asks for both.

Use this guide from [SKILL.md](../SKILL.md) when a user asks an AI agent to prepare, reuse, inspect or repair a software environment. It works with a harness that can read files and run commands on the intended host. Installing the skill gives the agent instructions and templates. Software, reference databases and licenses have separate requirements.

For a question alone, explain the relevant choices. For an audit, stop after reporting the evidence and gaps. For installation, follow the seven steps below. Apply [confirmation](../references/analysis-confirmation.md) and [response language](../references/bilingual-interaction.md) throughout. Use explicit prior decisions while they still apply. An unanswered question leaves that decision open.

## 1. Identify the execution host

Determine where commands will actually run. Distinguish the chat host, login node, compute nodes and persistent storage. Check OS, CPU architecture, Bash, Python 3.10+, available managers, module system, scheduler, writable space, quotas, network policy and any required compiler. For Windows users choose an available WSL or remote POSIX execution host with their approval. Check platform-specific binary support before proposing a macOS or ARM installation.

**EN — Where should the tools run?** Choose this machine, WSL, a remote host or a cluster. Confirm the installation location and whether it is personal or shared.

**中文 — 工具将在哪里运行？** 请选择本机、WSL、远程主机或集群。请确认安装位置以及个人使用还是共享使用。

Use authorized host access. If the harness cannot reach the target, report that limit and provide a provisional plan. Never infer remote availability from local results. On a host without Python or Bash, use the available system inventory and agree on a bootstrap interpreter or module before invoking the helpers. Keep the skill directory intact. Store reports outside it. In the examples replace every path with an actual target-host path and use a new report directory per attempt.

## 2. Audit existing software

Start with a read-only inspection of software. The inventory helper writes a fresh report, looks up command names on PATH and does not execute candidates. It records the local host and interpreter. Also inspect user-specified prefixes, modules and standalone applications outside PATH. A missing PATH entry alone proves little.

```bash
SKILL=/absolute/path/to/aster-skill
PY=/absolute/path/to/python3
REPORT=/absolute/project/setup/attempt-001
"$PY" "$SKILL/scripts/check_environment.py" inventory \
  --find mafft --find trimal --output "$REPORT/inventory.json"
```

Treat this as an example for alignment and trimming. Change the requested tools to match the actual task. Check executable paths, versions, architecture, activation and subprocess requirements. Record which checks occurred on login and compute hosts. Keep credentials, complete shell environments and private channel tokens out of reports.

**EN — What is already usable?** On [host] I found [candidates]. I verified [checks]. [gaps] remain unresolved. No packages were changed.

**中文 — 哪些工具已可使用？** 在 [host] 上找到了 [candidates]，已核实 [checks]，仍需解决 [gaps]。本次没有修改软件包。

## 3. Select the scope

**EN — Which setup mode do you prefer? / 中文 — 请选择环境搭建方式。**

| Mode | English | 简体中文 |
|---|---|---|
| `on-demand` | Recommended for a known route. Reuse working tools and add only the missing dependencies for approved stages. | 已明确路线时推荐。复用可用工具，仅补齐已确认步骤缺少的依赖。 |
| `reuse` | Check and register existing installations only. Report missing components and wait before adding anything. | 只检查并登记已有安装。报告缺失组件，等待确认后再考虑补装。 |
| `full` | Plan all implemented routes, including separate optional runtimes. Identify unsupported, licensed or deferred components explicitly. | 规划所有已实现路线，包括独立的可选环境。明确列出不支持、需要许可或暂缓的组件。 |

For on-demand setup, ask only about unresolved route choices. A request to evaluate a prepared matrix does not require installing every upstream workflow. For full setup enumerate all implemented modules in the [layer map](../references/pipeline-execution.md), including specialized tools below. L5 environment checks are opt-in. Include them when full L5 setup is requested. They do not run an analysis. If any requested component remains blocked, describe full installation as partial.

**EN — Which stages and alternatives should I prepare?** Confirm [stages] and [tools]. The additional components [extras] would require [space, network or license conditions].

**中文 — 需要准备哪些步骤和备选工具？** 请确认 [stages] 和 [tools]。额外组件 [extras] 需要满足 [space, network or license conditions]。

### Map selected stages to dependencies

Use the [dependency catalog](dependencies.json) for direct tools, Python imports, version probe flags, package locks and manual checks. Match the confirmed module and options to task IDs. Include each selected stage and backend. Keep incompatible execution contexts separate. Ask about unresolved choices before using them. For a custom backend outside the catalog, review its module contract and use an explicit dedicated runtime. Never substitute a similar task.

For L5, inventory the requested task IDs from the catalog and follow the [L5 dependency layout](../references/environment.md#l5-environment). Keep the driver on Python 3.10 or newer. Record the absolute path of each wrapper, underlying release or commit, archive checksum, interpreter and test result. Report launch checks, synthetic output checks and analysis acceptance separately. See the [analysis contract](../references/l5-analysis.md) for execution and separate acceptance checks.

```bash
"$PY" "$SKILL/scripts/check_environment.py" tasks
"$PY" "$SKILL/scripts/check_environment.py" inventory \
  --task L3-01:mafft --task L3-02:trimal --output "$REPORT/selected.json"
```

In this example the Python drivers need Biopython (`Bio`), MAFFT and trimAl. The legacy shell wrapper `align_mafft.sh` uses `L3-01:mafft-shell` with GNU Parallel. Choose the ID for the actual entry point. Stage options such as AMAS or TAPER have separate IDs. A null probe flag requires a reviewed tool-specific check. Check manual resources and subprocesses in the relevant module contract.

Compare `python_min` with the real driver. The candidate profiles below provide tested package combinations. A compatible existing interpreter may work even if its minor version differs. For a minimal install, retain applicable compatibility pins and validate the new solve. A full profile may include unrelated tools.

| Scope | Candidate profile and extra checks |
|---|---|
| L1 read QC, WASTER and fixed-topology lengths | [3.10](../pipeline-templates/env/aster_skill_3.10.yml). Check the selected QC tools, BBTools/Java where applicable, WASTER and the chosen ML engine. |
| L2 RNA, target recovery and reference mapping | 3.10 for supported tools. Verify the selected assembler and associated programs separately. GeneMiner2 needs its own checked installation. |
| BUSCO or OrthoFinder | [3.12](../pipeline-templates/env/aster_skill_3.12.yml). Check the driver Python separately. BUSCO lineage data require a separate decision. Keep incompatible MUSCLE requirements isolated. |
| WGDI and SOI | 3.10 plus [pinned SOI source](../references/environment.md#soi-source-provisioning-and-shared-use) and MCL. |
| L3 alignment and evaluation | 3.10 for Python, Biopython, MAFFT, optional AMAS and trimAl. For TAPER use the [Julia project and depot procedure](../references/environment.md#isolated-taper-provisioning-and-trimal). |
| WGA and physical windows | [External WGA runtimes](../references/environment.md#wga-tool-runtimes). Verify selected masking tools, Cactus/HAL, MULTIZ dependencies or Bio++ MafFilter independently. A guide-tree template alone does not provision MULTIZ. |
| ROADIES | [3.11 CPU dependencies](../pipeline-templates/env/aster_skill_3.11.yml) plus the [native driver and preflight](../references/roadies.md). Check sampler libraries and PASTA prefix on the staged copy. |
| Concatenation, gene trees and review | 3.10 plus chosen selector, ML or Bayesian engine and optional TreeShrink. Only PartitionFinder 2 needs [legacy 2.7 dependencies](../pipeline-templates/env/aster_skill_2.7.yml) and its [separate launcher](../references/environment.md#optional-partitionfinder-2-runtime). Keep the main driver on Python 3. |
| L4 species trees | Check selected ASTER executables individually. Verify precision variants only when selected. PAUP for SVDquartets has a [separate installer](../pipeline-templates/env/install_paup.py) and requires license review. |
| L5-01 descriptive tools | 3.10 driver with ASTER, IQ-TREE, Java wrappers and a checked Quartet Sampling engine. Use isolated [3.9](../pipeline-templates/env/aster_skill_3.9.yml) for PHLAG, Phytop and Twisst. |
| L5-02 attribution tools | 3.10 driver with Dstar, Dstar-branch, separate BPP, isolated R and Julia environments and a legacy QuIBL wrapper. See [L5 setup](../references/environment.md#l5-environment). |

## 4. Present a plan and wait for confirmation

Prepare a concise table for the user with one row per component. Include current and required versions, evidence, action (reuse, create, add separately, defer or blocked), source and integrity check, absolute destination, runner and validation method. Include permissions, expected storage, resource allocation, connectivity, mirrors, cache and rollback. Mark unknown costs explicitly. Identify all changes to shared resources. Check whether the site permits network access before any solver operation that may download metadata.

**EN — Please confirm the installation plan.** On [host], use [mode] with [runner]. Reuse [existing], create [prefixes] and install [extras] from [sources]. Validation will use [resources]. [blocked] will remain unavailable. Approve this plan, revise it or stop after the audit?

**中文 — 请确认安装方案。** 在 [host] 上采用 [mode]，使用 [runner]。复用 [existing]，新建 [prefixes]，从 [sources] 安装 [extras]。验收将使用 [resources]。[blocked] 暂不可用。请选择同意方案、修改方案或仅保留检查结果。

Wait for approval of unresolved changes. For reuse skip provisioning. If a solve changes versions, channels, scope or location outside approval, explain the change and seek a revised decision. Never silently upgrade a shared environment, change mirrors, remove incompatible packages or substitute another tool.

## 5. Provision approved components

Choose a fresh absolute prefix for each incompatible dependency set. Use the selected manager's supported preview or dry run where available and inspect conflicts before creation. Use trusted local packages or approved mirrors on restricted hosts. The [installer](../pipeline-templates/env/install.sh) accepts Conda, Mamba or Micromamba. It refuses existing destinations. This example creates the entire reviewed 3.12 profile only if included in the approved plan.

```bash
PREFIX=/absolute/new/prefix
MANAGER=/absolute/path/to/micromamba
KIND=micromamba
SPEC="$SKILL/pipeline-templates/env/aster_skill_3.12.yml"
ENV_MANAGER_KIND="$KIND" ENV_MANAGER_EXE="$MANAGER" \
  bash "$SKILL/pipeline-templates/env/install.sh" "$PREFIX" "$SPEC"
```

Check every command's exit status before continuing. Existing venvs, modules and standalone binaries may use direct binding without a Conda-compatible installer. Keep the manager and prefix separate from the skill root. Preserve explicit package exports, source hashes and installation logs. For manual components follow [environment details](../references/environment.md), including any license or source verification. Avoid platform-specific assumptions copied from historical records.

On clusters use the site's actual scheduler and [storage and staging policy](../references/node-local-jobs.md). Lightweight administrative work may run on a login node where permitted. Use an allocation for substantial builds and compute validation. Keep shared installs and final reports on persistent storage. Use unique scratch for temporary work and verify copy-back. Never embed a site account or hostname in generic templates.

## 6. Validate in the execution context

Export a **candidate** runtime for each distinct execution context with [export_runtime.py](../scripts/export_runtime.py). Use only verified paths. These examples are alternatives. For managed tools use the approved values for PREFIX, KIND and MANAGER. For direct tools point PY at the chosen analysis interpreter.

```bash
"$PY" "$SKILL/scripts/export_runtime.py" --runner "$KIND" \
  --manager-exe "$MANAGER" --prefix "$PREFIX" --task L3-01:mafft --output "$REPORT/managed.json"
```

```bash
"$PY" "$SKILL/scripts/export_runtime.py" --runner direct --python "$PY" \
  --task L3-01:mafft --tool mafft=/absolute/path/to/mafft --output "$REPORT/direct.json"
```

Use the [runtime binding contract](../references/runtime-paths.md#bind-tools-independently-of-the-manager) for subprocess paths and activation hooks. On the actual target run approved, noninteractive probes. The example below expects the reviewed MAFFT version. Replace the executable and banner for a different plan.

```bash
"$PY" "$SKILL/scripts/check_environment.py" verify \
  --runtime "$REPORT/direct.json" --probe "python:--version:$REVIEWED_PYTHON_VERSION" \
  --probe 'mafft:--version:7.526' \
  --output "$REPORT/probes.json"
```

Use the confirmed full Python version for `REVIEWED_PYTHON_VERSION`. Repeat `--probe 'TOOL:FLAG:EXPECTED_BANNER'` once per selected tool. Supported flags are `--version`, `-version`, `-V`, `--help` and `-h`. The helper uses the renderer's runtime binding. It checks exit status and the specified literal in combined output, and records output and runtime hashes. A help-only match establishes launchability. For tools with nonstandard flags, nonzero help exits or unusual output use their documented checks separately.

Scoped verification also checks the bound Python minimum and declared imports. Exit 3 (`partial`) lists unprobed tools or manual checks. Record separate evidence for those items before acceptance. Exit 2 indicates blocked checks. Exit 1 indicates an invocation or report error. Preserve failures and use new report paths for retries. Export without `--task` retains broad legacy bindings. Use that only for a full inventory or separately reviewed custom runtime.

A passing probe report still says `functional_validation=pending`. Check the selected Python imports, dependency consistency, subprocesses and native libraries. Run a small approved synthetic smoke test in the intended execution context and validate its actual output. Check cluster access on a representative compute node. Record test scope, host, expected and observed results, exit status and evidence paths. If a test cannot run, report it as pending. Do not substitute research data or treat a version match as full acceptance.

## 7. Register and report

Keep each accepted runtime JSON at its persistent target-host path. Record its SHA-256, scope and supporting reports in the project handoff. Bind only the matching runtime with `--runtime-file` during rendering. Use `--skill-root` when rendering for another host. Recheck after relocation, changed tools or changed activation. Do not concatenate environment PATHs. Do not publish an unverified candidate as ready.

**EN — Setup result for [scope].** Reused [existing], installed [new], verified [tests]. Pending or blocked [gaps]. Runtime files [paths], evidence [reports]. No research analysis has started.

**中文 — [scope] 环境搭建结果。** 已复用 [existing]，新安装 [new]，已验证 [tests]。待核实或受阻的项目为 [gaps]。运行配置位于 [paths]，验收记录位于 [reports]。尚未启动研究数据分析。

If a step fails, keep logs and partial installations separate from accepted runtimes. Identify the failed dependency and propose a compatible isolated retry. Never remove a shared prefix or overwrite an existing receipt as a recovery shortcut.
