# ASTER Phylogenomics

**Route, prepare, validate, and explain reproducible phylogenomic analyses.**

`aster-skill` is a skill for AI harnesses that helps researchers plan and
execute workflows using the ASTER ecosystem and compatible upstream tools. It
combines decision guidance with reusable, auditable templates. It does not
install every scientific tool or run an entire analysis as a single command.

> **Version 0.1.0** · English project files · Responds in the user's language

![ASTER-SKILL workflow overview](figures/aster-skill-graphical-abstract.png)

## What it covers

The workflow is organized into five layers. The skill helps select a suitable
route, check required inputs, clarify biological and computational choices,
prepare a handoff, and review outputs and execution evidence.

```mermaid
flowchart LR
    L1["L1 · Read and sample QC\nWASTER · RNA · WGS / target capture"]
    L2["L2 · Sequence preparation\nRNA / target recovery · BUSCO · mapping · orthology"]
    L3["L3 · Alignments and trees\nWGA · alignment QC · concatenation · gene trees"]
    L4["L4 · Species trees\nTwo-step · site-based"]
    L5["L5 · Discordance\nDescribe · attribute causes"]
    L1 --> L2 --> L3 --> L4 --> L5
```

Available routes depend on the input. Examples include reference mapping,
BUSCO markers, user-specified target sets, OrthoFinder with optional synteny
refinement, coding loci, whole-genome alignment, and ROADIES. Species-tree
inference includes ASTRAL-family and CASTER / SVDquartets routes. L5 describes
discordance and supports attribution workflows for incomplete lineage sorting,
introgression, and gene-tree estimation error. Consult the route guide before
choosing a method. Tools have different data and taxon eligibility requirements.

## Use with an AI harness

1. Install or open this skill in the harness and begin with [`SKILL.md`](SKILL.md).
2. Ask for a workflow recommendation, an explanation, an environment audit, or
   help preparing a specific analysis stage.
3. Supply input metadata and resolve the outstanding questions before analysis
   preparation. Analysis-critical choices and proposed resources require user
   confirmation.
4. Review the selected module's input contract and rendered commands before
   running them. Preserve inputs and record software versions and outputs.

Example prompts:

- “I have chromosome-level FASTA and GFF files for six taxa. Compare suitable
  species-tree routes and list the information you need from me.”
- “Explain the difference between wASTRAL and CASTER for my reviewed trees and
  alignment, including their input assumptions.”
- “Audit this host for the tools required by L2-05, then show the setup plan
  before installing anything.”
- “Render and audit the template for a confirmed two-step species-tree run.”

The skill is designed to answer in the user's language, while maintained
project files are in English.

## Installation

Download the [v0.1.0 skill archive](release-assets/aster-skill-v0.1.0.zip)
and extract it. Point the AI harness to the resulting skill directory, the
directory containing `SKILL.md`. The [SHA-256 checksum](release-assets/aster-skill-v0.1.0.zip.sha256)
and [file manifest](release-assets/aster-skill-v0.1.0.manifest.json) are
available alongside the archive. See the
[environment setup wizard](environment-setup-wizard/README.md) for installing,
reusing, repairing, and auditing software environments. Installation is
intentionally separate from starting an analysis.

For development, clone the repository and build a clean distributable package:

```bash
python scripts/build_skill.py --output dist/aster-skill
python scripts/audit_templates.py --root dist/aster-skill
```

The builder uses an explicit file list and checks bundled Markdown links. The
package excludes research datasets and development-only material.

## Workflow map

| Layer | Scope | Entry point |
|---|---|---|
| L1 | Raw-read QC, WASTER, RNA-seq and WGS / target-capture QC | [`pipeline-templates/`](pipeline-templates/) |
| L2 | RNA assembly, target-region recovery, BUSCO, reference mapping, orthology | [`pipeline-templates/`](pipeline-templates/) |
| L3 | Locus and whole-genome alignment, sequence evaluation, concatenation, gene trees | [`pipeline-templates/`](pipeline-templates/) |
| L4 | Two-step species trees and site-based inference | [`pipeline-templates/`](pipeline-templates/) |
| L5 | Discordance description and attribution | [`references/pipeline-L5-01-discordance.md`](references/pipeline-L5-01-discordance.md), [`references/pipeline-L5-02-discordance-attribution.md`](references/pipeline-L5-02-discordance-attribution.md) |

Read [`tool-selector/tool-selector.md`](tool-selector/tool-selector.md) and its
[data-route guide](tool-selector/references/data-routes.md) to begin route
selection. Use the [execution contracts](references/pipeline-execution.md) and
the selected module's README to prepare an individual stage.

## Runtime and scope

The skill supports direct executable binding and Conda-family environment
managers, including Conda, Mamba, and micromamba. It uses absolute executable
paths in rendered commands and documents adaptation to shared storage, job
schedulers, and compute-node local scratch where those features are available.
Actual host capabilities and software versions must be checked before use.

Detailed de novo whole-genome assembly and annotation protocols and a unified
Snakemake orchestrator are outside this release. The skill can process supplied
genome FASTA/GFF products and supports documented RNA and target-region
preparation routes.

## Validation and limitations

Validation is stage-specific. The release includes unit and interface tests,
synthetic-data checks, template audits, and selected small-scale native-tool
checks. Passing these checks does not establish end-to-end acceptance on a
research cohort. Real-data, scaling, model-diagnostic, and convergence reviews
remain outstanding for some routes. See each module's README for the scope and
limits of its validation. Development-only status files are not included in
the release archive.

For Bayesian and other iterative analyses, a successful command or produced file
alone is not evidence of model adequacy or convergence. Review the selected
software's diagnostics and the module-specific validation notes.

## Version and citation

Release notes are in [`CHANGELOG.md`](CHANGELOG.md), and the package version is
recorded in [`VERSION`](VERSION). The skill helps orchestrate analyses with
independently published software. Cite each method and tool actually used in an
analysis. Consult [`references/citations.md`](references/citations.md) and the
relevant upstream documentation for citation details.

## Security and data handling

Templates do not grant access to a cluster, install tools, or upload research
data by themselves. Inspect configuration, paths, and rendered scripts before
execution. Treat data and credentials according to the policies of the host
and AI harness being used.
