# ASTER Tool Selector

Select methods from the scientific goal and actual input products. Use the
[confirmation policy](../references/analysis-confirmation.md) for concrete tasks.

## Choose the response depth

- For an explanation or comparison, answer directly from [Q&A](references/comparison-guide.md). Use the [knowledge index](../knowledge-base/INDEX.md) for evidence or historical context. Do not initiate an analysis questionnaire.
- For a proposed route, identify feasible alternatives, recommend a candidate with reasons, and mark unresolved conditions. Ask only for information that changes the current decision.
- For a runnable plan, confirm all required unresolved biological, input, parameter, resource and output choices. Reuse still-applicable explicit decisions. A discovered file or software default is not a choice.

Taxon, ploidy, crown age and data type are useful routing dimensions. Consult
[taxonomy guidance](references/taxonomy-guide.md) when coalescent eligibility
matters, and [data routes](references/data-routes.md) for the relevant input.
Crown age is needed when it changes suitability. It is not a prerequisite for
answering how an existing workflow works.

## Route by input and goal

| Input or goal | Next reference and decision |
|---|---|
| Short-read WGS, RNA-seq or target-capture reads | [Data routes](references/data-routes.md). Establish the usable products, coverage/reference information relevant to the proposed route, and marker type. |
| Long reads without assemblies | Advise external genome assembly and necessary annotation at a high level. Detailed whole-genome assembly/annotation protocols remain outside scope. |
| Unaligned genome FASTA | [Four genome routes](references/data-routes.md#genome-fasta) and [workflow details](../references/genome-phylogeny.md). WASTER for rapid/guide trees, Cactus/MULTIZ for coordinate WGA, ROADIES for sampled species-tree inference, or annotation-guided OrthoFinder with optional WGDI/SOI. |
| Unannotated assemblies, species tree goal | Consider [ROADIES](../references/roadies.md) when sampling is suitable. Explain cumulative iteration and confirm the selected strategy. No HAL/guide intake for this route. |
| FASTA+GFF3 or prepared protein/CDS sets | [OrthoFinder input contracts](../references/orthofinder-inputs.md), [annotation extraction](../references/genome-annotation.md) or [RNA handoff](../references/rna-orthofinder-handoff.md). Keep matched CDS for downstream trees. |
| HAL, MAF or mapped aligned FASTA | [WGA intake](references/data-routes.md#wga-intake), [WGA Q&A](references/comparison-guide.md#wga-faq), [parameter advisor](../parameter-advisor/wga.md). Start at the supplied stage. Existing MAF inspection needs no new guide. |
| RAD/ddRAD/GBS | [RAD contract](../references/rad-seq.md). QC → WASTER → fixed-topology IQ-TREE/RAxML-NG lengths. Confirm library compatibility and WASTER decisions. |
| Reference mapping | [Mapping intake](../references/mapping-intake.md). All-site homozygous recovery, per-sample heterozygous masking and independent copy evidence. No coverage-driven recovery-mode switch. |
| VCF or SNP matrix | [SNP routing](../references/snp-routing.md). Resolve invariant/polymorphic retention, copy evidence and heterozygous handling before conversion. |
| Reviewed L3-02 comparable single-copy alignments | [L3-03 concatenation](../references/concatenation.md) or [L3-04 gene trees](../references/gene-trees.md), according to the user's goal. |
| Gene/gene-family/window trees | [L3-05 review](../references/gene-tree-evaluation.md) for L3-04 publications, then [L4-01](../references/pipeline-execution.md). Review copy state, count, taxon mapping, branch lengths and support units. |
| Reviewed nucleotide matrix | [L4-02](../references/pipeline-execution.md) CASTER or SVDquartets. Confirm phasing/representation and method-specific options. |
| Discordance analysis | Check the [eligible species-tree sources](../references/downstream.md#discordance-species-tree-sources), then route overall discordance to L5-01 and cause assessment to L5-02. |

## Recommendation rules

Apply the [orthology recommendation scope](references/data-routes.md#orthology-recommendation-scope).
Prioritize BUSCO or established targets only for NGS-reads-only input. Preserve
an explicitly selected RNA-to-OrthoFinder route. Annotated genomes and prepared
RNA protein/CDS sets support formal OrthoFinder workflows. WGDI/SOI needs usable
coordinates and user selection. Mixed-source execution limitations are documented
in [composite routes](references/data-routes.md#composite-data-routes).

- Present alternatives relevant to the request and explain the preferred route. Suggest complementary evidence when it is useful and feasible. Do not imply that the user authorized multiple analyses.
- Target references must be specified by the user. Noncoding UCE uses GeneMiner2 uce mode. CAPTUS/HybPiper coding entries do not supply a noncoding UCE alternative.
- CAPTUS can be proposed for supported nuclear coding targets and compatible data. Recovery depends on data, references and parameters. Dataset-specific recovery figures belong in provenance-labeled historical validation records.
- For WASTER database design, obtain answers about reference genomes and prior relationships before choosing mode-2 inputs. Reuse applicable explicit answers, clarify unresolved items and never interpret unknown as no. Follow [database planning](references/data-routes.md#waster-database-planning) and the [reviewed workflow](../references/waster-workflow.md). Every tree route ends with [fixed-topology ML lengths](../references/waster-branch-lengths.md).
- Coding-gene alignment/tree inputs are matched CDS. Preserve distinct copies and IDs, and all internal/terminal stops. The current L2-01 RNA preparation is standard code 1 only. Read the RNA handoff before proposing nonstandard-code inputs.
- Summary and concatenation are parallel routes when their inputs are constructible. No universal 50/100-tree cutoff determines adequacy. Review informativeness, taxon coverage and locus independence, explain insufficiency and confirm any dataset-specific criterion. Do not merge unrelated sets to inflate counts.
- Match copy state to ASTRAL-IV/eligible wASTRAL or ASTRAL-Pro3. Keep weak splits and recommend wASTRAL when its single-copy weight requirements hold.
- For taxa outside the supported coalescent scope, explain the applicability limit and stop that route.

## Continue to execution

Read [execution contracts](../references/pipeline-execution.md), then only the
selected module's schema. General defaults remain proposals until the current
plan is confirmed. Existing mock, native and real-data validation cover distinct
scopes. Historical target-recovery benchmarks do not validate a refactored entry.

For model/tool comparisons use [gene-tree model Q&A](references/comparison-guide.md#gene-tree-models).
For numerical WGA proposals use the [WGA advisor](../parameter-advisor/wga.md).
