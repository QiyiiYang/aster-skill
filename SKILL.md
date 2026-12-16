---
name: aster-skill
description: Select, prepare, validate and explain phylogenomic workflows using ASTER and supported upstream tools. Use for software installation, environment setup and audits, raw reads, genome FASTA/GFF, ROADIES or whole-genome alignments, orthology, sequence and gene-tree evaluation, concatenation, species-tree inference, tool runtimes and troubleshooting. Detailed whole-genome assembly and annotation protocols are outside scope.
---

# ASTER Phylogenomics

## Shared constraints

- Use English for maintained project documentation and code text. Use one language per reply by default. Answer Chinese requests in Chinese. Otherwise use English or translate from English into the user’s language. Follow [language selection](references/bilingual-interaction.md) for all questions, options, answers and summaries. Only provide parallel translations on explicit request. Keep literal interfaces unchanged.

- Distinguish supplied evidence, biological interpretation and proposed analysis. Never invent software behavior, benchmarks, metadata or completed validation.
- Apply [analysis confirmation](references/analysis-confirmation.md) to every concrete task. Ask for required unresolved inputs and choices, present proposed parameters/resources, and wait before dependent execution. Recommendations and defaults do not confirm choices. Reuse explicit applicable decisions.
- Answer standalone explanations directly. A provisional route may identify alternatives and unresolved conditions without starting an analysis or a generic intake questionnaire.
- Check taxon/ploidy eligibility when selecting a coalescent method using [taxonomy guidance](tool-selector/references/taxonomy-guide.md). Compare relevant routes and propose an independent check when it is useful and constructible.
- Preserve original inputs and historical outputs. Use scheduler allocations for cluster workloads. Adapt runtime and scratch staging to capabilities through [runtime paths](references/runtime-paths.md) and [node-local jobs](references/node-local-jobs.md).
- Detailed whole-genome assembly and annotation are outside scope. Recommend external preparation for long reads at a high level. High-coverage WGS assembly-first advice means target-region recovery in L2. Supplied FASTA/GFF extraction and RNA assembly remain supported.

## Find the relevant guidance

For a project overview and release history, see the [README](README.md) and
[changelog](CHANGELOG.md).

Load only references needed for the current request.

| Request | Read next |
|---|---|
| Select a route or method | [Tool selector](tool-selector/tool-selector.md), then the relevant section of [data routes](tool-selector/references/data-routes.md) |
| Explain differences or preprocessing | [Comparison Q&A](tool-selector/references/comparison-guide.md) |
| Explain WGA, HAL export or MAF filtering | [WGA Q&A](tool-selector/references/comparison-guide.md#wga-faq) and, for tuning, [WGA advisor](parameter-advisor/wga.md) |
| Prepare or execute a workflow | [Execution contracts and layer map](references/pipeline-execution.md), then the selected module README |
| Diagnose output or an error | [Diagnostics](references/diagnostics.md), then [Error Doctor](error-doctor/README.md) for the observed symptom |
| Choose parameters/resources | [Parameter Advisor](parameter-advisor/README.md) → selected module and [shared settings](references/parameters.md) |
| Set up, reuse, repair or audit an environment | [Environment Setup Wizard](environment-setup-wizard/README.md) → [runtime environment](references/environment.md) |
| Explain evidence, tool theory or resources | [Knowledge index](knowledge-base/INDEX.md) → the relevant source and scope |
| Draft methods/citations | [Writing](references/writing.md) and [citations](references/citations.md) |

Use [trigger phrases](references/trigger-phrases.md) only for ambiguous intent. Treat historical literature summaries as context, and verify current tool behavior against documentation and the installed version. Do not load the entire knowledge base.

For setup requests, start with the wizard. If a workflow lacks a verified dependency, return to the wizard for that dependency. Recommend on-demand setup, offer reuse and full installation, and honor existing decisions. Audit-only requests end with a report. Confirm changes before provisioning. Environment setup alone never starts an analysis.

## Route boundaries and scientific invariants

Apply the matching checks before recommending a route or preparing a handoff. Use [current routing](tool-selector/references/data-routes.md) for decisions. Historical examples and literature summaries supply context.

- [Inputs and orthology](references/route-checks.md#inputs-and-orthology) covers FASTA, annotations, RNA, CDS, copy states and user-selected targets. Follow [orthology scope](tool-selector/references/data-routes.md#orthology-recommendation-scope) and the [four genome routes](tool-selector/references/data-routes.md#genome-fasta) including ROADIES.
- [WASTER and mapping](references/route-checks.md#waster-and-mapping) covers reference and relationship questions, fixed-topology lengths, RAD, homozygous recovery and VCF evidence.
- [Alignment through species trees](references/route-checks.md#alignment-through-species-trees) covers L3-01 and L3-02, L3-03 concatenation, L3-04 → L3-05 → L4-01 trees and L4-02 site inference with CASTER or SVDquartets.

## Prepare and verify execution

Use [pipeline execution](references/pipeline-execution.md) and only the selected module's schema/commands. In the lightweight package, module READMEs are `references/pipeline-L*-*.md`.

1. Inspect the entry and input contracts. Discover the installed skill root on the execution host.
2. List placeholders with `python scripts/render_template.py TEMPLATE --list`, then render to a new file. Use `--skill-root` for a different host.
3. Bind absolute Python/tool paths using `--runtime-file` and `scripts/export_runtime.py`. Choose direct/conda/mamba/micromamba explicitly. Managers and environment names are installation choices. Use managed execution when activation hooks are required.
4. Audit rendered output with `python scripts/audit_templates.py --rendered OUTPUT`. Confirm required inputs, versions, resources, outputs and reuse behavior before execution.
5. Submit authorized cluster workloads through the scheduler. Record parameters, tool versions, inputs, outputs, logs, persistent handoffs and completion evidence.

Inspect receipts before reusing outputs. Existing scripts, mock tests, native tests and real-data validation are different evidence levels. Do not claim end-to-end acceptance from route documentation or one branch's test.

## Interpretation and maintenance

High support does not establish model adequacy. Report orthology, missingness, sampling, rooting, support definitions and discordance. Consider ILS, introgression, paralogy, alignment error and model misspecification without asserting causes the analysis cannot discriminate.

Use [L5 analysis](references/downstream.md#l5-analysis-modules) for discordance. L5-01 describes patterns. L5-02 tests explanations and preserves uncertainty. WASTER enters L5-02 directly. Exclude ROADIES, concatenation-inferred and OrthoFinder internal species trees. Confirm data, methods, hypotheses and resources before execution.

Keep module READMEs focused on inputs, outputs and execution. Exclude laboratory/individual names and personal source-account paths from READMEs. Preserve literature attribution in citations and provenance in development notes.

For development, run `python scripts/audit_templates.py`, relevant tests and the package link checks. When skill-creator is available, also run its `quick_validate.py`. It is an optional developer validator, with no runtime dependency on another installed skill. Build with `python scripts/build_skill.py --output DIR`, excluding research datasets, probes and project tracking files.
