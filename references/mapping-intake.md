# L2-04-ref-mapping intake confirmation

Follow the [skill-wide user confirmation rules](analysis-confirmation.md). Required task information and proposed
parameters require user confirmation before use. Do not supply missing decisions or adopt defaults independently. Reuse explicit confirmations that
remain applicable. Present candidate values discovered in files with their sources for confirmation before selecting them for this task.

## Confirmed recovery rules

The user confirmed **bcftools all-site calling → credible homozygous GT recovery**.

- Retain callable invariant sites and triallelic/tetra-allelic sites across samples. Do not impose SNP-only, MAF or biallelic restrictions.
- Mask heterozygous GT as N only for that sample at that position, preserving other samples' homozygous calls. Mask missing/low-confidence calls as N too.
- Multicopy exclusion requires user-provided exclusion BED or single-copy allowed-region evidence. Document source, method, version and scope,
  and provide the exact reference SHA256. MAPQ, depth and heterozygosity alone do not establish single-copy status.
- The three legacy modes, ANGSD execution and random seeds are removed. Do not ask the former three-way question or switch representations by coverage.
  Remove representation/seeds and ANGSD tools from old configurations. Use new configurations and outputs, retaining historical results.

`copy_evidence` specifies kind (exclude_bed or single_copy_bed), bed path, reference_sha256
and description. Exclusion lists mask every listed coordinate. Allowed-region lists mask unlisted positions within the analysis scope.
BED validity and matching reference hashes do not establish biological completeness. The provider must confirm evidence scope.
See the [sequence recovery Q&A](../tool-selector/references/comparison-guide.md) for polymorphism versus multicopy status.

## Other required information

First collect existing manifests, QC reports, BAM provenance and session-confirmed choices.
Ask about necessary unresolved, missing or conflicting information without independently selecting discovered or inferred values.

| Information | Required details |
|---|---|
| Purpose and sampling | Interspecific or within-species question, included samples, outgroups, sample→individual→taxon mappings and treatment of multiple individuals per species |
| Biological state | Ploidy, pooling and possible mixed nuclear phases. Current scripts support unpooled diploid individuals only |
| Input data | FASTQ or BAM, WGS or target capture, paired-end layout, QC state, coverage summary, BAM reference and prior processing |
| Reference and regions | User-selected exact reference/version, contigs/BED and exclusions, separate treatment of sex chromosomes/organelles if needed. Do not infer these from names |
| Libraries and duplicates | Prior duplicate marking/removal, PCR-free or UMI status and required duplicate strategy. Data type alone does not decide this |
| Quality/contamination evidence | Existing reports, anomalous/suspected contaminated samples and user inclusion decisions. Alignment scores and depth do not establish contamination. Do not remove samples automatically |

## Short user-facing confirmation sequence

Collect information from the session, files and reports, then confirm required items below. Reuse only explicit
confirmations still applicable to the task. Use the [selected response language](bilingual-interaction.md) for each question and answer.

1. **What is the analysis goal and sample scope? / 本次分析目标和样本范围是什么？** Confirm sample/individual/species mappings, multiple individuals per species,
   inclusion/exclusion and existing outgroup plans. Recovery does not rewrite sequences based on outgroup status.
2. **Are all individuals unpooled diploids? / 是否都是未混池的二倍体个体？** Do not infer ploidy, pooling or nuclear phase from filenames.
   The current implementation cannot treat unprocessed polyploid/pooled data as diploid individuals.
3. **Which reference and regions should be used? / 使用哪份参考和哪些区域？** The user selects the reference/version and included contigs/BED,
   exclusions and separate sex-chromosome/organelle treatment. Do not select references or infer nuclear regions automatically.
4. **What are the inputs and upstream processing? / 输入数据及上游处理是什么？** Confirm FASTQ/BAM, WGS/target capture, paired-end layout, QC and effective coverage,
   original BAM reference, read groups and prior filtering/deduplication. Inspect accessible objective information first,
   without asking the user to transcribe readable reports.
5. **How should libraries and anomalous samples be handled? / 如何处理文库和异常样本？** Confirm PCR/UMI/duplicate information, contamination evidence and inclusion decisions.
   Do not select deduplication for unknown libraries or remove low-coverage/suspected contaminated samples automatically.
6. **Which copy-number evidence should be used? / 使用哪份拷贝数证据？** Confirm multicopy exclusion BED or single-copy allowed regions, exact reference hash,
   method/version and scope. Under the confirmed rule, credible heterozygotes are masked only in the affected sample. Do not ask for a recovery mode again.

The assistant first checks window width/step, masking thresholds and resources and prepares a reviewable configuration.
Use it after presenting the plan and receiving confirmation. Defaults alone do not authorize execution.
Reuse explicit applicable user plans. Window suitability for inference belongs in L3-02. Do not apply
length, occupancy or informative-site filters prematurely during intake.

## Prepare concrete technical recommendations

Check tool versions, reference/BAM consistency, threads, memory, scratch disk, persistent outputs and log paths.
Based on the data, propose explicit MAPQ/baseQ/GQ, depth bounds, indel-neighborhood, pairing
and window width/step settings, explaining their effects. Do not require the user to design all parameters from scratch.
Confirm all required information, processing choices, parameters and execution plans for this analysis first.
Confirmation applies before initial use as well as changes to existing plans.

L2-04 retains minimum callable-coverage checks per sample and evidence-based N masking. Window suitability,
within-window sample/column filters and thresholds belong in downstream L3-02. After review, use [SNP routing](snp-routing.md) to select concatenation, site-based or window-tree two-step inference.
Code requires copy_evidence and validates its format/reference binding. The skill confirmation workflow establishes whether it is selected for this task.
