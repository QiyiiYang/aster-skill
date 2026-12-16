# Pipeline execution

For every module, apply [analysis-confirmation.md](analysis-confirmation.md) first.
Ask for and receive confirmation of task-required inputs, biological choices and
the proposed parameter/resource/output plan before relying on them. A file found
on disk or a template's default is not a user choice. Reuse explicit confirmations
that still apply. Do not prepare or execute a dependent job with unconfirmed fields.

Use the L1-L5 modules as checkpointed templates. Do not run a template containing `{{PLACEHOLDER}}` tokens.
L1-02 handles RNA QC only; L2-01 executes RNA assembly, coding-sequence preparation
and screening, and documents the boundary for external genome assembly/annotation.
Long-read genome assembly and necessary annotation
are recommended external preparation; detailed software choices, parameters and
scripts are not provided. High-coverage WGS target-region assembly remains in
scope under L2 target recovery. Downstream genome analyses accept supplied products.

## Layer map

See [four genome routes](genome-phylogeny.md) for WASTER, coordinate alignment, ROADIES and coding loci. Coordinate and coding workflows include
L3-01 WGA→L3-02→L4-02 CASTER or SVDquartets (or L3-04 window trees→L3-05→L4-01), and existing FASTA+GFF3→longest
protein/CDS isoform→L2-05 HOG with user-selected optional WGDI/SOI→single-copy/family CDS→L3-01/
L3-02/L3-04/L3-05→the appropriate L4-01 estimator. The
[annotation extractor](genome-annotation.md) and [WGA stages through mapped
FASTA](wga-workflow.md) are implemented. The [physical-window stages](wga-windows.md)
stop at reviewed FASTA export. Tree analysis and CASTER acceptance remain separate.
Processing supplied annotation is not de novo annotation.

For a selected WGDI/SOI parameter run, maintain two independent downstream
datasets: copy-preserving SOG families → L3-01 length prefilter/CDS alignment → L3-02 evaluation →
L3-04 family trees → L3-05 → ASTRAL-Pro; strict single-copy SOGs → L3-01 length prefilter/CDS alignment →
L3-02 evaluation → L3-04 locus trees → L3-05 → ASTRAL-IV /
eligible wASTRAL. Preserve branch-specific IDs, gene-to-unit maps and decisions.
The [SOG handoff contract](synteny-orthology.md#confirmed-downstream-split) explains
the remaining evaluated CDS/L3 and species-map adapters; route confirmation is not
an executable end-to-end acceptance claim.
For these branches and RNA-derived OrthoFinder HOG/single-copy datasets,
the downstream sequence is **CDS**. Proteins serve upstream assessment/orthology
and internal protein-guided CDS alignment, including OrthoFinder's internal inference.
Use validated matching CDS
and source ID maps; unresolved CDS blocks continuation. Do not replace it with
peptides, whole transcripts or DNA invented from peptides. Projecting known CDS
codons through its protein guide is the confirmed coding alignment route. `export_sog_cds.py`
and OrthoFinder exports publish CDS-only pending evaluation inputs.

| Layer | Module | Output |
|---|---|---|
| L1 | `L1-01-waster` | Direct reads/genomes → WASTER → mandatory fixed-topology ML lengths |
| L1 | `L1-02-rna-seq-qc` | QC'd RNA reads, quality reports and cleaned_reads.tsv |
| L1 | `L1-03-wgs-target-capture-qc` | QC'd paired reads, reports and validated cleaned_reads.tsv |
| L2 | `L2-01-assembly` | RNA transcripts, CDS/proteins and screening; inputs for BUSCO assessment and the implemented OrthoFinder handoff; external genome preparation boundary |
| L2 | `L2-02-target-capture-assembly` | Unaligned per-mode loci, copy/sample/source maps, occupancy and l3_inputs.tsv |
| L2 | `L2-03-busco` | BUSCO assessment, validated single-copy marker loci, sample/source/missingness maps and typed L3 handoff |
| L2 | `L2-04-ref-mapping` | N-masked, unfiltered coordinate windows and evaluate_inputs.tsv for L3-02 |
| L2 | `L2-05-orthofinder` | FASTA+GFF3 coding extraction, matching OrthoFinder/WGDI inputs, representative/HOG/family and WGDI/SOI routes |
| L3 | `L3-01-alignment` | Locus/CDS alignment, Cactus WGA/HAL export, MULTIZ guide preparation, mapped conversion and independent [ROADIES](roadies.md) sampling-to-tree inference |
| L3 | `L3-02-sequence-evaluate` | Locus/window statistics and selected filters, WGA coordinate audits and native MafFilter. Review selected alignments before L3-03 or L3-04 |
| L3 | `L3-03-concatenation` | [Matrix and partitions → ModelFinder, MOOSE, ModelTest-NG or PartitionFinder 2 → ML or Bayesian inference](concatenation.md) from L3-02, independently of L3-04 |
| L3 | `L3-04-gene-trees` | [Traditional ML or CASTER multi-start](gene-trees.md). UFBoot 1,000 by default or parametric aLRT. Preserve all splits |
| L3 | `L3-05-gene-tree-evaluate` | [Tree evaluation](gene-tree-evaluation.md), optional TreeShrink and reviewed L4-01 release |
| L4 | `L4-01-two-step` | Reviewed gene, family or window trees → ASTRAL-IV, wASTRAL or ASTRAL-Pro3 |
| L4 | `L4-02-site-based` | Reviewed nucleotide matrix → implemented CASTER/SVDquartets adapter; native validation is branch-specific |
| L5 | `L5-01-discordance` | [Describe discordance](l5-analysis.md) across sites, trees and regions |
| L5 | `L5-02-discordance-attribution` | [Evaluate candidate explanations](l5-analysis.md) for conflict and report unresolved evidence |

[SNP preprocessing](snp-routing.md) feeds three alternatives. Use L3-03 matrix → models → ML/Bayes for concatenation, stop after matrix review for L4-02, or infer window trees in L3-04 and review them in L3-05 for L4-01. L4-01 reviews tree-set adequacy without a universal 50/100-tree cutoff. See [independent downstream analyses](downstream.md) for distance inputs and conflict analysis.

For the selected RNA workflow, use L1-02 → L2-01 → L2-03 quality assessment →
L2-05 OrthoFinder with the L2-01 protein sets. BUSCO reports accompany the inputs;
BUSCO-only hits do not replace the proteomes. The formal RNA entry shares representative, ID and CDS preparation with the genome entry. Read [RNA handoff contract](rna-orthofinder-handoff.md) before rendering. RNA assembly upstream currently supports only standard nuclear code 1. Confirm that code is applicable before using L2-01. Nonstandard or unresolved codes block this entry. L2-05 supports explicit codes but its RNA wrapper requires upstream source/assessment evidence. A general external nonstandard-code RNA adapter and mixed genome/RNA preparation in one wrapper remain unsupported.

The independent BUSCO-marker route now uses busco_markers.py (busco.sh /
rna_busco.sh / markers_slurm.sh wrappers) with an explicit expected-sample manifest,
user-specified local lineage and pinned BUSCO version. Existing results are collected
through merge_busco_orthologs.py --manifest, including old and assessment-native
layouts; no sample discovery by directory scan. Assessment publishes busco_results.tsv
for this optional marker branch without changing the full proteins sent to OrthoFinder.
The collector checks summary/full table/lineage/sequence consistency and publishes
l3_inputs.tsv only after the full cohort succeeds. Default nucleotide export requires
verified CDS. Protein-only results can be backmapped using original protein/CDS IDs;
otherwise retain protein outputs as diagnostic evidence and block the coding-gene
alignment/tree handoff until matching CDS is available. Never silently treat amino
acids as nucleotides or reverse-translate them to invent CDS.

L2-04 now executes explicit-reference mapping from L1-03 paired QC or declared BAMs.
Establish sample/individual/species identity and diploid, unpooled eligibility;
use the confirmed all-site homozygous-genotype recovery and require explicit
multi-copy exclusion BED or single-copy allowlist evidence, exact reference hash
and provenance. Heterozygous GT masks only that sample/position. The three former
modes, ANGSD recovery and random seeds are removed; see [mapping intake](mapping-intake.md).
Keep absent evidence as N,
retain invariant/multiallelic sites and export every window/sample/column with
report-only statistics to L3-02. evaluate_inputs.tsv marks evaluation_state=pending;
L2-04 produces no tree-ready l3_inputs.tsv. Window/sample/site occupancy, effective
length and information statistics are available in L3-02 `sequence_metrics.py`;
the confirmed `filter_sequences.py` route follows those statistics with per-record
gap+N/?/X >=50% exclusion, then one official multi-k/cutoff-3 TAPER run or an
explicitly user-selected trimAl method (`--cleaner trimal --trimal-method ...`).
trimAl uses protein-guide kept columns to select original complete CDS codons,
and regenerates reference-window BEDs from the native zero-based column map;
it does not require Julia or implicitly run TAPER. CDS with TAPER uses
protein-guide masks projected as NNN. Review post-filter statistics and confirm
the selected list before L3-03 or L3-04. TreeShrink is optional in L3-05. L3-03 concatenation branches directly from eligible L3-02 alignments. The statistics
runner accepts aligned L3-01 rows and L2-04 window
groups, reports all original records/columns without pass/fail or tree-ready
handoff, and keeps full-cohort sample denominators. Coordinate
windows keep requires_mafft=0 after that evaluation, before L3-04. ANGSD
likelihood/distance and random-base recovery are absent from this module.
See the module
README for configuration, explicit reference/contig/BED choices and compute staging.

## Required checkpoints

For target recovery, require the user's explicit reference-set choice before
preparing a concrete run. Offer candidates, but never automatically select,
substitute, expand or combine sets. Reuse an already specified set; clarify only
missing file/version/mapping details. Noncoding UCE uses GeneMiner2 uce mode;
the current CAPTUS -n entry accepts nuclear coding references (CDS/proteins).
Use L1-03 cleaned_reads.tsv plus the specified FASTA and a pinned tool version.
L2 target recovery performs no QC or alignment. CAPTUS supports CDS/supercontig
primary/family exports; HybPiper supports CDS, supercontig and CDS family; GeneMiner2
exports contig/contig_family with its pinned legacy interface. Reject unsupported
mode/tool combinations rather than relabeling outputs. A successful full cohort
publishes l3_inputs.tsv; family alignments require SEQUENCE_MAP so occupancy counts
samples, not copies. See the selected module README for schemas and resume limits.

Before rendering a runnable job, obtain the user's confirmation of:

- input format, sample naming, paired-read correspondence, and expected sample count;
- taxon/ploidy eligibility and route-specific assumptions;
- reference genome, probe set, BUSCO lineage, orthology source, or mapping file where applicable;
- exact tool/environment and version availability;
- CPU, memory, wall time, partition, and concurrency relationship;
- a new or explicitly reusable output directory and log location.

Before running L3/L4, additionally check taxon labels, empty files, alignment lengths, missingness, gene-tree count, support representation, Newick validity, and rooting strategy.

## Execution contract

1. Preserve raw inputs and existing results. Before retry or reuse, apply the [handoff and recovery checks](../parameter-advisor/recovery.md).
2. Render to a new file with `scripts/render_template.py`.
3. Audit the rendered file and inspect the command line.
   Shared-bootstrap templates record the installed root during rendering; use
   `--skill-root /target/installation/aster-skill` for another host. Runtime
   `ASTER_SKILL_ROOT` overrides that default. See [runtime paths](runtime-paths.md)
   for explicit-driver wrappers and Conda/data path configuration.
4. Use the approved execution host and its resource policy. On a workstation or
   standalone server, run directly within confirmed limits if the module permits.
   On a cluster, keep compute off login nodes and use the site's scheduler.
   For storage/compute architectures, use the [capability-based staging entry](node-local-jobs.md).
   Keep site/scheduler settings separate from task inputs, rebase JSON/TSV before
   rendering module shells, and use the persistent exported manifests downstream.
   Current native scheduler wrapper is Slurm; other wrappers must implement and
   validate the normalized allocation/signal contract.
5. Stop on missing tools, missing inputs, unresolved placeholders, malformed structured data, or an existing output target with unclear overwrite semantics.
6. Capture command, version, parameters, input/output paths, and logs for provenance.

In the development tree, source module READMEs contain tool-specific commands. In the lightweight package, read the matching `references/pipeline-L*-*.md` file. Load only the selected module.

## Validation scope

An implemented entry is not a claim of complete biological or large-scale acceptance.
Distinguish interface/mock checks, synthetic native runs, partial real-data runs
and full end-to-end validation. Development evidence is tracked per module in
the source project. Packaged module references document supported interfaces and
remaining limits. Do not promote historical validation to a changed entry.
