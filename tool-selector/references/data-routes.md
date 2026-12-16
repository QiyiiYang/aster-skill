# Data-Type Routes

Routing conditions and layer handoffs for ASTER method selection. Read only the relevant input section. Use the dimensions below when they affect the current decision. Explain options with unresolved conditions, and apply [analysis confirmation](../../references/analysis-confirmation.md) before finalizing or executing a concrete plan.

| Dimension | Source | Possible values |
|------|------|------|
| Taxon | Q1 | animals / plants / fungi |
| Ploidy | Q2 | diploid / autopolyploid / allopolyploid |
| Crown age | Q3 | <10 Mya / 10–100 Mya / 100–200 Mya / >200 Mya |
| Data type | Q4 | fastq:wgs / fastq:hifi / fastq:ont / fastq:target-capture / fastq:rna-seq / assembled-genomes / wga / gene-trees / snps |

## Find a section

- [Orthology recommendation scope](#orthology-recommendation-scope)
- [Composite data](#composite-data-routes)
- [Genome FASTA](#genome-fasta) and [WGA intake](#wga-intake)
- [WASTER database planning](#waster-database-planning)
- Reads by type — [WGS and target capture](#short-reads), [HiFi and ONT](#long-reads), [RNA-seq](#rna-reads)
- Recovery — [targets](#target-recovery), [BUSCO](#busco-markers), [mapping](#ref-mapping), [OrthoFinder](#orthofinder)
- Existing data — [assemblies and WGA](#existing-genomes), [gene trees](#gene-trees), [SNPs and VCF](#snp-data)
- Inference — [two-step](#two-step), [site-based](#site-based), [L5 status](#l5-analysis)
- Search the matching input heading for `fastq:wgs`, `fastq:rna-seq`, `gene-trees` or `snps`.

**For executable scripts**, see `pipeline-templates/`, organized by layer. L1-02
handles RNA QC, L2-01 executes RNA assembly/preparation and records the external
genome-assembly boundary, and L2-02 executes target-region assembly. This file
makes routing decisions; supported pipeline templates execute them.

**Scope boundary**: retain the high-level long-read recommendation to complete
genome assembly and necessary annotation externally, then return for phylogenomics.
Do not provide detailed whole-genome assembly/annotation software choices,
parameters or scripts. High-coverage WGS "assembly first" means target-region assembly, not a new whole-genome assembly. Target recovery remains in scope.
Accept supplied genomes, annotations and WGA for downstream analysis.

---

## Before Routing: Confirm Phylogenetic Scale

ASTER tools are designed for **inter-species and higher-level phylogenetics**. For within-species questions:

> ASTER tools target phylogenetic inference among species and higher taxa. For relationships among populations within species, population-genetic methods such as Structure, ADMIXTURE, TreeMix, fineRADstructure or ANGSD are often more appropriate. Two ASTER uses may still be explored.
> - **Raw resequencing reads** → WASTER accepts reads directly, but resolution may be insufficient for population structure.
> - **Mapped SNP datasets** → CASTER-site may be explored, recognizing its bifurcating species-tree assumption may not adequately model population reticulation.
> - If using ASTER, compare results with population-genetic methods.

Proceed only after confirmation of species-level scope.

---

## Critical Checkpoints (ask before executing any route)

The [Skill-wide confirmation rule](../../references/analysis-confirmation.md)
applies to every route and module, not only the checkpoints in the table. First
ask the user to confirm all required information/choices; present a concrete
parameter/default/resource proposal for confirmation. Unanswered fields and
discovered files do not authorize the assistant to decide. While required answers
are unresolved, do not finalize the dependent route or prepare/execute its job.
Still-applicable explicit user confirmations can be reused.

After collecting confirmed routing facts, propose the route and confirm these
layer-transition prerequisites and execution settings with the user before proceeding.

| Layer transition | Checkpoint | If not ready |
|------|------|------|
| → L1 (WGS/target-capture reads) | **Has L1-03 QC completed and published cleaned_reads.tsv?** The L2 entries consume this handoff without internal QC. | → `L1-03-wgs-target-capture-qc/`; no CAPTUS-only QC bypass in the current wrapper. |
| → L2-A (target capture) | **Has the user explicitly specified the reference set, and is it coding or noncoding UCE?** Confirm the file/version and locus map as needed. | → Ask for the missing choice; never automatically select a set from the inventory. Then read `L2-02-target-capture-assembly/README.md`. |
| → L2-B (BUSCO) | **Is there an assembled genome or transcriptome?** BUSCO requires assembly; WGS reads alone cannot directly enter BUSCO. Plants: CAPTUS protein mode gives partial coverage only. | → `L2-03-busco/README.md` |
| → L2-C (mapping) | **Has the user specified a suitable close reference and analysis regions? Are sample/individual/species labels and diploid, unpooled eligibility known?** Taxonomic rank alone does not prove mapping suitability. | → Reuse confirmed choices; clarify missing inputs and inspect mapping/coverage. Read L2-04 before execution. |
| → L2-D (OrthoFinder) | **Selected annotated-genome/HOG/WGDI-SOI route or RNA route? Are genome+GFF3 or matched prepared products available?** | → Confirm gene/transcript/CDS/code/coordinate mappings. Use the annotation extractor for FASTA+GFF3, or supply the shared prepared protein/CDS schema. |
| → L1 direct (WASTER) | **Crown age <100 Mya?** WASTER not reliable beyond this threshold. | → If ≥100 Mya: skip WASTER, enter Layer 2 |
| → L3 (gene trees) | **How many informative gene/gene-family trees are available?** | Report informative tree count, coverage and independence. No universal 50/100 cutoff. Confirm any dataset-specific adequacy criterion before release. |
| → L4 (ASTRAL) | **What support type, range and lengths are available?** Recommend wASTRAL for weak internal support on eligible single-copy trees. Check UFBoot (0–100) or aLRT (0–1). | → `L4-01-two-step/README.md` |
| → L3-01 (WGA) / L4-02 (CASTER) | **Are genomes/masks/guide ready for L3-01, and is exported WGA evaluated for L4-02?** | → WGA construction belongs to L3-01; confirm missing prerequisites and distinguish planned adapters from existing jobs. |
| All layers | **Are the execution-host Python/tools and required versions bound?** | → [Runtime contract](../../references/runtime-paths.md). Choose direct or an explicit environment runner. No fixed environment name or manager. |

## Orthology recommendation scope

Prioritize BUSCO or a taxon-appropriate established target set for routine
common-ortholog species-tree construction **only when the available input is NGS
reads alone**, such as short-read WGS, RNA-seq or target-capture reads, without
usable annotated genomes or prepared RNA protein/CDS sets. BUSCO marker recovery
requires suitable assembly first; raw reads cannot directly enter BUSCO. The
target reference set must be specified by the user. This condition describes
the current input products, independent of the technology used to generate a
supplied assembly. Long-read-only input follows the external-assembly boundary.

For annotated genomes or prepared RNA protein/CDS sets, offer OrthoFinder as a
formal coding-gene phylogenomics route. An explicitly selected RNA assembly →
OrthoFinder workflow remains available from reads. BUSCO assessment of its input
proteins is quality evidence and does not restrict OrthoFinder to BUSCO hits.
BUSCO markers and established target sets remain separate alternatives. Preserve
the user's route choice, including when multiple data types are present.

Select WGDI/SOI only with suitable coordinate evidence and the user's choice.
Plain HOG and single-copy OrthoFinder outputs can proceed without synteny.
Use matched CDS for downstream protein-guided alignment, filtering and gene
trees. Single-copy trees feed ASTRAL/eligible wASTRAL; copy-preserving family
trees feed ASTRAL-Pro. Confirm unresolved inputs and run settings before execution.

## Composite-data routes

For mixed RNA-seq, WGS and assembled genomes, check which products provide
comparable loci across the selected taxa. Offer eligible WASTER mixed input and
constructible coding-gene routes, including OrthoFinder from annotated genomes
or prepared RNA assemblies. Confirm the selected route and any required upstream
preparation. BUSCO or established target markers may provide a separate analysis.
The current executable entries select `genome` or `rna` for the whole run.
A mixed-source cohort needs an explicit per-sample evidence/handoff review;
the recommendation does not claim a validated mixed-source execution wrapper.
If both BUSCO and Angiosperms353 are used, build and compare separate marker-set
trees. The reads-only preference above does not extend to supplied assemblies
or override a selected annotated-genome or RNA-to-OrthoFinder workflow.

## Four-Layer Pipeline

```text
L1: reads QC / supplied genomes and supplied annotations
  ├→ WASTER + fixed-topology ML lengths (direct tree route)
  ├→ L2: target recovery / BUSCO / reference mapping
  ├→ L2-05: annotated genomes → longest protein/CDS isoform → OrthoFinder
  │          HOG + native orthology → WGDI/SOI → single-copy / family CDS
  └→ genomes for WGA ────────────────────────────────┐
                                                    │
L3-01: locus/CDS MAFFT alignment OR whole-genome Cactus alignment ←┘
L3-02: appropriate sequence/window/WGA evaluation and selected filtering
  ├→ L3-04: locus/family/window trees → L3-05: tree review → L4-01: ASTRAL-IV/wASTRAL or ASTRAL-Pro
  ├→ L3-03: eligible concatenation
  └→ reviewed site matrix (including WGA or SNP-derived) → L4-02: CASTER or SVDquartets
```


**Direct routes**. WASTER completes in L1. WGA passes L3-01 and L3-02. Path [C] enters L3-02 with reference-aligned windows. See [SNP preprocessing and three branches](../../references/snp-routing.md).

Every WASTER shortcut must finish with user-selected IQ-TREE/RAxML-NG
fixed-topology ML lengths on the final matched tree/panel, across all input
types. This is part of the common driver/shell completion contract, not only
RAD and not an unconstrained concatenation search. Confirm engine/model/SNP
treatment first; see [shared workflow](../../references/waster-branch-lengths.md).

---

## Layer 1: Quality Control & Data Preparation

Entry point for raw/composite FASTQ data. **Ploidy check**: if allopolyploid (Q2), separate subgenomes *before* Layer 1 processing. Each subgenome analyzed independently.

| Input (Q4) | WASTER (L1 direct) | QC pipeline | Downstream input boundary |
|------|:---:|------|------|
| `fastq:wgs` / `fastq:target-capture` | ✅ if <100 Mya (Q3). Propose subsampling above 5× and confirm first. | [fastp/Trimmomatic](../../references/pipeline-L1-03-wgs-target-capture-qc.md) (no organelle filter: CAPTUS/WASTER handle downstream) | High coverage: target-region assembly/recovery [A] → locus alignments/trees; not whole-genome assembly |
| `fastq:hifi` / `fastq:ont` | Check input suitability separately | Assess supplied data and existing reports | Recommend external genome assembly + necessary annotation, then route supplied products as `assembled-genomes`; no detailed technical protocol |
| `fastq:rna-seq` | ✅ | L1-02: BBDuk + before/after read metrics | L2-01 assembly/proteins/screening → L2-03 assessment → L2-05 OrthoFinder using the L2-01 protein sets; explicit mapping adapter implemented |
| `fastq:rad-seq` / ddRAD / GBS | ✅ when WASTER eligibility holds; no reference genome required | L1-01 WASTER QC/review and paired/single-end preparation | WASTER topology + matching SNP panel → IQ-TREE / RAxML-NG fixed-topology ML branch lengths; see [RAD workflow](../../references/rad-seq.md) |
| Composite (mixed types) | ✅ WASTER mixed | Each sample per above | Each sample per above |

> **RAD-seq / ddRAD / GBS**: the confirmed primary route is reads → WASTER →
> fixed-topology branch lengths. RAD is not inherently mixed data and does not
> require a close reference. Retain the WASTER questions about optional reference
> genomes and DB sampling priors. Path [C] is a separate explicitly requested
> mapping analysis, not the default RAD route. Do not impose whole-genome
> coverage/subsampling thresholds on reduced-representation reads.

**Crown age at Layer 1**: WASTER requires <100 Mya. ≥100 Mya → skip WASTER, proceed directly to Layer 2.

---

## Layer 2: Orthology Inference

From QC'd data or assemblies in Layer 1 to orthologous gene sets. Four paths — a single dataset can use multiple paths in parallel.

<a id="target-recovery"></a>
### [A] Target Capture Locus Assembly

**Marker/reference contract (user decision):** The user must explicitly specify
the target/reference set. Offer candidate sets and explain their scope, then wait
for a choice before preparing a concrete run. An existing explicit choice remains
valid; do not ask again or silently substitute, expand or combine sets. Resolve
the exact file/version from confirmed context, and clarify only missing details.
The inventory is not an automatic-selection database. Automatic reference-set
selection is prohibited, not a planned feature.

**Route by marker type:** noncoding UCE → GeneMiner2 with assembly_mode=uce and
user-specified DNA references; UCE rescue is optional and version-dependent.
Nuclear coding targets → applicable CAPTUS/HybPiper/GeneMiner2 coding-target route;
the current CAPTUS -n wrapper consumes CDS/protein references. It does not expose
the separate miscellaneous-DNA entry. Do not send noncoding UCE FASTA to -n.

| Target type | Current route | Input | Output | Organellar |
|------|------|------|------|:---:|
| Nuclear coding targets | CAPTUS / HybPiper; GeneMiner2 original mode for DNA contig recovery | QC'd reads + user-specified coding reference set | Per-locus CDS/supercontigs or explicitly labeled contigs | Separate analysis |
| Noncoding UCE, any eligible taxon | GeneMiner2 uce mode | QC'd reads + user-specified UCE reference set | Per-locus contig/contig_family | Separate analysis |

> **CAPTUS cover optimization**: `{{COVERAGE}}=low` → CAPSKIM preset (10 k-mer). `high` → WGS preset (9 k-mer) + `--srt 50M` subsample. Both produce equivalent results (<0.3% difference in recovered loci); WGS is ~20% faster at assembly stage.
>
> **Noncoding UCE execution**: use GeneMiner2 uce mode after the user specifies the UCE set. Enable rescue only when requested/configured and supported by the pinned version. Animal coding-marker datasets may instead use a compatible coding entry, including CAPTUS -n with coding references; this does not make -n a UCE entry. Plant coding-marker benchmarks cannot establish UCE recovery or speed advantages. Run WASTER as an independent cross-check when its prerequisites hold.
>
> **Plastid & mitochondrial co-extraction** (CAPTUS only): CAPTUS has built-in plant organellar protein reference sets (`-p SeedPlantsPTD` for plastid, `-m SeedPlantsMIT` for mitochondria). These are extracted from **off-target co-captured reads** — no additional data needed. Organellar genes are concatenated at L3 (IQ-TREE/BA/MP) rather than run through coalescent methods: organellar genomes are inherited as single linkage blocks, individual genes are not independent recombination units. Interpret the resulting organellar tree as a supplementary organellar history, not as a coequal input that can change a nuclear genome species-tree backbone.
>
> #### Tool Performance on Shallow WGS (Empirical comparison, 4-sample Dalbergia, Angiosperms353, ~3-5x coverage)
>
> **Note**: This comparison is for **plants with Angiosperms353 probes only**. Animal UCE performance with GeneMiner2/CAPTUS has not been empirically benchmarked on this dataset. GeneMiner2 is expected to perform significantly better in UCE mode (`--assembly-mode uce`) than in the original mode tested here.
>
> | Metric | CAPTUS (CAPSKIM) | HybPiper (cds) | GeneMiner2 |
> |--------|:---:|:---:|:---:|
> | Loci recovered (/353) | **353 (100%)** | 250 (70.8%) | 229 (64.9%) |
> | Mean seq length (shared 189 loci) | 816 bp | 444 bp (54%) | 350 bp (43%) |
> | Loci with 4/4 samples | 353 | 20 | 198 |
> | Total bp | 243k | 100k | 74k |
> | Organellar extraction | ✅ PTD + MIT | ❌ | ❌ |
> | Supercontig mean (shared) | 738 bp | **1146 bp** | 351 bp |
>
> **Key findings**:
> - **CAPTUS is the clear best choice for shallow WGS.** De novo MEGAHIT assembly + BLAT/Scipio extraction recovers all 353 Angiosperms353 targets with full 4/4 sample coverage and longest CDS sequences.
> - **HybPiper ranks second** (71% recovery). BWA probe mapping + per-locus SPAdes is intermediate. Supercontig mode produces the longest sequences (1146 bp with full introns+flanks) for loci it recovers.
> - **GeneMiner2 ranks third** (65% recovery). k-mer matching is most affected by low probe-targeted read depth in WGS data. Best suited for enriched target capture. 198 loci with 4/4 coverage (better than HybPiper's 20), suggesting more consistent recovery when it works.
> - **All 3 overlap**: HybPiper and GeneMiner2 loci are subsets of CAPTUS (0 unique loci each). Running all three offers no complementary signal for Angiosperms353 WGS.
> - **CAPSKIM vs WGS preset**: Nearly identical results (1 locus difference, ~3 bp mean length difference). Both presets are reliable.

<a id="busco-markers"></a>
### [B] BUSCO Ortholog Extraction

Use the user's explicitly specified local lineage from [L2-03-busco](../../references/pipeline-L2-03-busco.md), with its release and expected marker IDs recorded. No automatic lineage selection. **Input must be an existing genome, transcriptome or protein FASTA; raw reads are not accepted.**

| Input type | Tool | Mode |
|------|------|------|
| Assembled genome/scaffolds | BUSCO standalone | `-m genome` |
| RNA-seq assembly | BUSCO standalone | `-m transcriptome` |
| Prepared proteins | BUSCO proteins mode | Full protein sets for assessment; target-limited sets have target-limited coverage |

Run the unified manifest-driven marker entry, or collect existing results using
sample/busco_dir rows. All expected samples remain in the cohort; a missing result
or a sample with zero complete single-copy markers stops publication. Export only
validated Complete single-copy sequences and report D/F/M per sample/locus.
Protein assessment's busco_results.tsv can feed the independent marker collector;
it does not replace the full proteins selected for OrthoFinder. For nucleotide L3,
require native CDS or exact-ID, translation-verified protein/CDS backmapping.
Protein-only exports use 100-aa filtering and remain blocked from the current
nucleotide L3-04 entry; nucleotide exports use 300-nt filtering. See l3_inputs.tsv
for sequence_type, expected_taxa, source maps and the explicit CDS requirement.

> **Plant WGS caution**: BUSCO genome mode requires an existing assembly. Without one, skip BUSCO genome mode and consider target capture [A] with Angiosperms353 probes + CAPTUS where applicable; do not propose assembling the genome. CAPTUS protein mode output can run through BUSCO protein mode for QC, but will show inflated "missing" rates due to probe set limitations, not genome quality.

<a id="ref-mapping"></a>
### [C] Reference Mapping and Callable Windows

Use [L2-04](../../references/pipeline-L2-04-ref-mapping.md) with a user-specified close
reference and explicit analysis contigs/BED; no automatic reference/chromosome
selection. Establish sample→individual→species identity, ploidy and pooling in
plain terms. Ordinary paired reads from one diploid individual produce one tip.
Initial scripts accept unpooled diploids only; the homozygous-only output does
not establish phasing or subgenome separation.

The user confirmed all-site homozygous-genotype recovery, with sample-specific
heterozygote masking and user-supplied multi-copy exclusion/single-copy allowlist
evidence. Three recovery modes, ANGSD and random seeds are removed. Confirm the
exact evidence BED/reference/provenance and other inputs before execution; see
[mapping intake](../../references/mapping-intake.md) and the
[sequence-recovery FAQ](comparison-guide.md). Do not ask the obsolete three-way question.

```
L1-03 completed paired QC / supplied BAM + explicit reference and regions
  → mapping validation → duplicate/quality filters → callable depth masks
  → reference-bound copy-evidence mask → per-individual all-site homozygous GT recovery
  → N-masked coordinate sequences → physical windows + occupancy/information reports
  → evaluate_inputs.tsv (all windows/individuals/columns; evaluation pending)
  → L3-02 (skip MAFFT) → L3-03 concatenation / L4-02 site matrix / L3-04 → L3-05 → L4-01
```

Retain callable invariant sites and multiallelic SNPs. Missing evidence means N;
do not substitute REF or apply generic MAF/biallelic filters to the main matrix.
Mask heterozygous GTs for that individual only; three-/four-state variation
across homozygous individuals is retained. Preserve masks and column-to-genome maps. Review low-callability samples
explicitly; scripts do not silently shrink the cohort. Compare suitable reference,
window-scale and missingness settings to assess bias and linkage.

Send unfiltered windows to [L3-02](../../references/pipeline-L3-02-sequence-evaluate.md) without realignment. L2-04 recovery statistics alone do not authorize tree inference. ANGSD likelihood and distance exports were removed.

### SNP and all-site preprocessing

For a supplied VCF, complete the [four intake checks](../../references/snp-routing.md#vcf-intake) before choosing a route. Establish retention of callable invariant sites and polymorphic sites (including multiallelic SNPs), multi-copy exclusion and heterozygous genotype handling separately. Inspect evidence first. Ask about unknown or conflicting items and wait before dependent conversion or inference. Verify ascertainment, coordinate blocks and taxon mapping. Never fill absent records with reference bases. See the [FAQ](comparison-guide.md#snp-faq).

| Reviewed product | Next step |
|---|---|
| Concatenated matrix with partitions | L3-03 → model review → ML or Bayesian inference |
| Site matrix, including L3-03 matrix-only output | L4-02 → CASTER or SVDquartets without gene trees or L3-03 model selection |
| Informative physical windows | L3-04 → L3-05 → L4-01 two-step inference |

Avoid counting overlapping windows twice. Check physical-block support for CASTER-site and linkage for SVDquartets. Pseudo-haploids do not establish phasing for CASTER-pair.

<a id="orthofinder"></a>
### [D] OrthoFinder: annotated-genome and selected RNA routes

For the explicitly selected RNA workflow, use L2-01 protein preparation and
screening → L2-03 BUSCO quality assessment → OrthoFinder on those same protein
sets. Read [the RNA handoff contract](../../references/rna-orthofinder-handoff.md);
the confirmed representative rule is the longest protein/CDS isoform per gene with matched
protein/CDS and explicit mappings, preserving distinct gene copies.
Both entries implement this mapping contract; read the
[dual-entry schema](../../references/orthofinder-inputs.md). For genome inputs,
explicitly offer the FASTA+GFF3 → longest protein/CDS isoform → HOG → WGDI/SOI → single-copy/family CDS chain. This is a formal selected annotated-genome route, not restricted to supplementary WGD analysis. Read [genome routes](../../references/genome-phylogeny.md) and the implemented [annotation extractor](../../references/genome-annotation.md) for matching OrthoFinder/WGDI inputs and ID maps.

```
Supplied annotation / prepared RNA proteins + matched CDS and gene/transcript map
  → longest protein/CDS isoform per gene (confirmed default; shared adapter implemented)
    → OrthoFinder (provided environment's frozen version; full run for HOG inference)
      ├─ HOG dataset → matched CDS → L3-01 family alignment → L3-02 evaluation → L3-04 family trees → L3-05 → ASTRAL-Pro
      └─ single-copy dataset → matched CDS → L3-01 locus alignment → L3-02 evaluation → L3-04 locus trees → L3-05 → ASTRAL/wASTRAL
         too few suitable genes: explain unsuitability and pause this branch
```

Both datasets may continue separately after their required suitability assessment;
the confirmed default species-tree source within OrthoFinder is its own inference.
WASTER can be recommended as a user-selected external rooted tree after confirming
rooting, file and matching analysis-unit labels; never substitute it automatically.
See the [species-tree contract](../../references/rna-orthofinder-handoff.md#species-tree-used-within-orthofinder).
L2-05 exports typed pending datasets; L3-02 evaluation remains pending. Confirm the HOG node/taxa,
single-copy/missing-data definition and dataset-specific insufficiency criterion.
Do not silently force HOGs to single-copy or relax filters. Read the
[OrthoFinder FAQ](comparison-guide.md#orthofinder-sets) explains this choice.

Applies to existing annotated genomes or prepared RNA transcript products.
Accept existing genomic protein/CDS annotations or the implemented [FASTA+GFF3 extraction route](../../references/genome-annotation.md). Extraction from supplied annotation is in scope; creating a new genome annotation remains outside scope.

**BUSCO lineages**: see [L2-03-busco](../../references/pipeline-L2-03-busco.md) — full reference table by taxon.

### Layer 2: Path Selection Decision Tree

```
Layer 1 output ── available input
│
├─ Reads + probe set ────→ [A] Target capture locus assembly
├─ Assembled contigs ────→ [B] BUSCO → complete single-copy loci → L3 → L4
├─ Reads/BAM + explicit close reference → [C] callable windows → L3-02 → [C] three branches
├─ Prepared RNA protein sets → L2-03 BUSCO assessment → [D] OrthoFinder on the same selected protein sets
├─ Genome FASTA + GFF3 → [D] longest protein/CDS isoform → OrthoFinder HOG → WGDI/SOI → single-copy/family CDS
├─ Prepared genome proteins/CDS/maps → [D]; selected synteny refinement also needs matching chromosome coordinates
├─ Assembled genome (no annotation) → [B] BUSCO → L3/L4; [D] requires existing protein/CDS inputs and an explicit rationale
│
[A] [B] [D] → per-locus FASTA → Layer 3
[C]         → coordinate windows (skip realignment) → L3-02 → L3-03 | L4-02 | (L3-04 → L3-05 → L4-01)
[E]         → L3-01 WGA → L3-02 → L4-02 (CASTER or SVDquartets) | (windows → L3-04 → L3-05 → L4-01)
```

---

## Layer 3: Alignment, evaluation and tree building

From per-locus sequences or coordinate alignments to trees. Unaligned loci enter
L3-01 sample-by-locus length prefilter and alignment, then L3-02 evaluation.
Already coordinate-aligned mapping windows skip realignment. From reviewed L3-02 outputs,
offer L3-03 concatenation, L4-02 site-based inference, and L3-04 gene trees → L3-05 review → L4-01 independently when eligible.

**For unaligned loci only, run the first length prefilter**: ask the user to choose 200 bp (more permissive) or 300 bp
(stricter), then filter sample-by-locus sequences before recounting distinct
samples; fewer than four excludes the whole locus. No automatic 300-bp/80%
whole-locus default. Length definition, postalignment evaluation and additional sample-count
criteria still require confirmation; see the [length-filter FAQ](comparison-guide.md).

| Step | Pipeline | Method |
|------|------|------|
| Prefilter/align | [L3-01-alignment](../../references/pipeline-L3-01-alignment.md) | Unaligned NT loci: explicit length prefilter → alignment → confirmed masking/trimming; coordinate windows skip realignment |
| Evaluate/filter | [L3-02-sequence-evaluate](../../references/pipeline-L3-02-sequence-evaluate.md) | Locus statistics and selected masking/trimming, or WGA coordinate audit, optional MafFilter and confirmed physical-window selection |
| Concatenation | [L3-03-concatenation](../../references/pipeline-L3-03-concatenation.md) | Reviewed L3-02 loci → matrix and partitions → model selection → ML (IQ-TREE 3 / RAxML-NG 2) or Bayesian (MrBayes) |
| Gene/gene-family trees | [L3-04-gene-trees](../../references/pipeline-L3-04-gene-trees.md) | Reviewed NT windows or alignments, verified CDS for coding genes/RNA/SOG. Choose traditional ML or CASTER multi-start |
| Gene-tree evaluation | [L3-05-gene-tree-evaluate](../../references/pipeline-L3-05-gene-tree-evaluate.md) | Branch lengths, internal support, species coverage, optional TreeShrink and reviewed L4-01 handoff |

**L3-03 entry.** After L3-02 review, offer [concatenation](../../references/concatenation.md). Confirm one comparable sequence per species per locus, dataset, ordered locus scope, missing-species treatment, partitioning and resources. Do not arbitrarily select family copies or duplicate overlapping windows. Generate the matrix and show lengths, species coverage and initial partitions. Ask about target engine, merging, candidate models, criterion and selector. Fixed partitions support ModelFinder or ModelTest-NG, plus native MOOSE for RAxML-NG. Merging supports ModelFinder or PartitionFinder 2. Run selection separately and show final partition membership. Review models before choosing ML or Bayesian inference and confirming engine settings/resources. Both require selection results matching the matrix. Review MrBayes convergence. Concatenation trees bypass gene-tree evaluation.

**L3-04 entry.** Confirm filtered loci and sample/copy maps. Offer traditional per-locus ML or CASTER multiple starts. Traditional combinations are ModelFinder → IQ-TREE 3, MOOSE → RAxML-NG 2, or ModelTest-NG → either engine. Confirm BIC, AIC or AICc. Multiple starts use ModelTest-NG BIC and default to matching same-locus traditional RAxML-NG search counts, with an explicit common count optional. All routes default to 1,000 UFBoot replicates, with parametric aLRT optional. Preserve weak internal branches and recommend weighted wASTRAL for single-copy trees. Explain costs and support differences, then confirm seeds, versions, concurrency and resources. See [model-selection Q&A](comparison-guide.md#gene-tree-models) and [parameters/handoffs](../../references/gene-trees.md).

**L3-05 entry.** Hand complete L3-04 releases to [tree evaluation](../../references/gene-tree-evaluation.md). Confirm weak-support threshold or none, TreeShrink use/settings, outgroups for DVMC, reference trees for RF, original alignments for saturation and filter profiles to compare. Report species coverage, copies, tree/branch lengths, tip distances, Treeness, rate proxy, original-scale supports and four-species bipartitions. RF and support are diagnostic only. Prefer wASTRAL for weak single-copy trees, preserving original branches.

- For candidate anomalous tips, show locus, copy, sample and evidence and obtain individual retain/remove decisions. If all are retained, proceed to locus review. For removal, verify original alignments and L3-04 settings, remove only specified records from copies, rebuild affected trees and reassess the full set. Do not remove samples across loci or use pruned trees directly.
- Show retained, excluded and pending counts for each profile. Confirm the final per-locus manifest before L4-01 handoff under the eligibility report. L3-03 independently receives qualified L3-02 alignments.

**Parallel routes at Layer 3**: two-step summary inference and concatenation are both valid species-tree strategies; neither is a universal default or fallback. Build each route when its input can be defined from the orthology result. At deep divergences, additionally assess saturation, compositional heterogeneity, alignment reliability, and model fit before interpreting either tree.

---

### [E] Existing genomes → choose by research goal

#### Genome FASTA

For unaligned genome FASTA, introduce four routes according to the research goal. When the goal is known, recommend a matching route with reasons. Otherwise ask “Do you mainly need a rapid preliminary tree, coordinate-based local topology analysis, species-tree inference directly from assemblies, or coding-gene orthology?” / “主要需要快速初步树、基于坐标的局部拓扑、从组装直接推断物种树，还是编码基因同源关系分析？” Multiple routes may be selected for independent comparison, with separate results.

| Route | Homology inference | Tree method | Main purpose |
|---|---|---|---|
| 1. [WASTER](../../references/waster-workflow.md) | k-mers and SNP patterns | WASTER with fixed-topology IQ-TREE or RAxML-NG branch estimation | Rapid phylogenies and guide trees |
| 2. [Cactus / MULTIZ](#wga-intake) | Whole-genome alignment | Site-based or window-tree two-step inference | Genome-wide phylogenetics and local topology |
| 3. [ROADIES](../../references/roadies.md) | Random sampling and local homology searches | Local multicopy trees → ASTRAL-Pro | Annotation-free, copy-aware, scalable species-tree inference |
| 4. [OrthoFinder + WGDI + SOI](../../references/genome-phylogeny.md) | Gene families and synteny | ASTRAL/wASTRAL for single-copy sets, ASTRAL-Pro for multicopy sets | Coding genes and high-confidence orthology |

- Rapid preliminary or candidate guide trees enter L1-01. Confirm database representatives, references and prior knowledge under WASTER rules, then estimate fixed-topology lengths. Review rooting and scale before guiding alignment.
- Coordinate, physical-window or CASTER-input needs enter [coordinate alignment](#wga-intake). Cactus and MULTIZ are implementations within that route.
- **For assemblies without reliable annotation, a species-tree goal and acceptance of sampling, recommend ROADIES as a primary analysis candidate.** Explain sampling's value for many species, uncertain guide trees, limited single-copy markers or independent validation. For deep divergences, evaluate homolog hits and species coverage first. Confirm subgenome representation for allopolyploids. Copy-aware support does not establish subgenome assignments.
- With FASTA + GFF3, explicitly offer annotation route [D]. Prioritize it for coding-gene, orthology or synteny questions. Select representative transcripts by longest protein/CDS for homology inference and use matched CDS downstream. Missing annotation does not block the first three routes.

**Ask separately after ROADIES selection.** Confirm assemblies per species, masking and acceptance of sampling. Choose accurate, balanced or fast, and confirm fragment length/count, hit/copy limits, deep-divergence setting, single-pass/iterative mode, comparison trees, runtime and resources. Await confirmation after preview. Skip the guide-tree, HAL, MafFilter and physical-window questions below.
Each iteration samples new fragments and builds new local trees, then combines them with earlier local trees to reestimate the species tree. Explain [native convergence and limits](comparison-guide.md#roadies-iteration). After confirmation, enter L3-01 `--step roadies`.

#### WGA intake

Use the table below only for coordinate alignment or existing alignments. New alignments may use Progressive Cactus. MULTIZ/ROAST is an alternative for existing pairwise alignments to one reference. The skill prepares binary guide trees, while pairwise alignment and merging run externally.

For principles, read the [Q&A](comparison-guide.md#wga-faq) directly. For parameters, read the [advisor](../../parameter-advisor/wga.md).
Reuse confirmed choices in concrete analysis. Ask only about unresolved requirements for the selected entry and downstream stages, waiting for confirmation before execution.

| Existing data | Entry stage | Confirm first |
|---|---|---|
| Assembled genome FASTA | L3-01. Skip masking if already softmasked. Prepare a guide tree, then Progressive Cactus. Otherwise confirm repeat library and masking first | Samples, assembly versions, ploidy and haplotype/subgenome representation, existing masks, low-complexity handling, rooted guide tree, root, length provenance/units, scaling and Cactus configuration |
| Guide tree only for Cactus or MULTIZ/ROAST | L3-01 [guide-tree](../../references/wga-guide-tree.md), one or both outputs. MULTIZ receives only a ROAST tree | Tree provenance, sample mappings, outgroups, known clades, target format, applicable branch-length information and final tree |
| HAL | Export through L3-01 after verifying HAL and species-tree leaf names. Reuse the existing alignment | Reference species, targets, reference chromosomes/scaffolds, ancestors, paralogy/copy handling, export interface, chunk concurrency, indexes and coverage reports |
| Existing single MAF | Direct L3-02 audit/filter, without rerunning Cactus | Reference row, full sample table, export provenance and coordinate scope. Inspect multicopy/ancestral rows or additional records, or reexport. Do not silently delete rows |
| Existing aligned FASTA | Verify matrix, samples and coordinate maps, then evaluate using available evidence | Retained original blocks, reference coordinates and orientation. FASTA column numbers cannot recover lost coordinates. MAF filtering requires MAF input |

**Confirm guide trees before new Cactus or MULTIZ alignments.** Existing HAL, MAF or aligned matrices skip this step.

1. Is a credible tree available? Otherwise recommend WASTER topology and IQ-TREE 3 or RAxML-NG fixed-topology branch estimation. Existing BUSCO/single-copy markers can support concatenated ML, or the user may supply a topology.
2. Which assemblies enter alignment? Confirm leaf mapping, subsets, retained root or outgroup and required clades. The export reference is not automatically an outgroup.
3. For Cactus, verify length provenance, units, scaling and outgroup-edge division when rerooting. ROAST alone can use binary topology directly. Without confirmation, do not split edges equally or resolve polytomies independently.
4. Show the [execution preview](../../references/wga-guide-tree.md) and publish after confirmation. A previously reviewed external Cactus tree may use the existing entry.

```text
Softmasked genomes + confirmed guide tree → Progressive Cactus → HAL
  → cactus-hal2maf (hal2maf per chunk) → norm and single, using single downstream
  → Global coordinate audit → Audit report only or selected MafFilter AlnFilter2 with validation
  → FASTA + original genome coordinate map → Statistics and quality review
     ├→ L4-02 site-based methods, selecting CASTER or SVDquartets under input requirements
     └→ L3-01 reference physical windows → L3-02 profile comparison → User selection → Separate FASTA directory
```

**Confirm the plan in three stages.** Present each question, option and answer in the selected language under the [interaction rules](../../references/bilingual-interaction.md).

1. **Export scope** when starting from HAL or earlier. Explain that the reference defines projection scope and ask the user to select it.
   Explain `no_dupes`, `only_orthologs` and fixed `no_ancestors=true` combinations and consequences.
   If native parameters are unavailable, explain isolated adaptation or reselection without silent fallback.
2. **Quality control.** Ask “Audit coordinates and coverage only, or also screen gap-dense regions with MafFilter?” / “先只审计坐标与覆盖，还是同时用 MafFilter 筛查缺口密集区？”
   Both routes check reference/query coordinate reuse across blocks and stop handoff on reuse.
   For AlnFilter2, explain window columns, step, allowed gaps per column and allowed events per window.
   Confirm absent species are not padded as gaps and short blocks pass unchanged. Present pilot scope, settings and resources before confirmation.
   Do not automatically introduce wLCS, length, entropy, repeat or species-coverage thresholds.
3. **Results and downstream use.** Report input, inspected, short-block pass-through, deleted and retained columns,
   effective bases per sample, coordinate reuse and supported coverage metrics. Offer parameter comparisons if needed, with the user selecting the next plan.
   CASTER-site prioritizes reliable genome-wide information. For a pair comparison, check phase, distance and model.
   For window trees, confirm physical width/step, per-sample length/missingness, species counts and information.
   Handle unqualified samples within their own windows first. Recount before applying the four-species minimum.

Also confirm runtime, versions, scheduler resources, scratch storage and output directories before execution.
[Stage and handoff contracts](../../references/wga-workflow.md) cover processing through mapped FASTA and statistics.
For [physical windows](../../references/wga-windows.md), first confirm one sample per species, reference sequences,
fixed/interval/sliding/region-selection design, widths/steps, search scope, terminal windows and insertion-column assignment.
Then confirm sample length/missingness, column occupancy and whole-window thresholds, explaining denominators and disabled options.
Report empty windows, pass rates, effective columns, species coverage and PI per profile. Export only after user selection.
Sliding windows share sites and require explicit overlapping-export confirmation. Do not mix candidates from different parameter sets.
This branch ends at FASTA before inference. `pending` does not establish filter acceptance.
Also see [two genome routes](../../references/genome-phylogeny.md).

Path [D] uses existing annotation → representative genes/HOGs → WGDI/SOI, whereas
[E] aligns whole genomes. They are independently selectable/parallel analyses.
Neither requires a new assembly/annotation protocol inside the Skill.


## Layer 4: Species Tree

Choose by inference input. A reviewed tree set enters the two-step family. A reviewed nucleotide matrix enters the site-based family. Concatenation inference stays in L3-03.

<a id="two-step"></a>
### L4-01 Two-step inference · ASTRAL, wASTRAL, ASTRAL-Pro

For L3-04 outputs, use the confirmed L3-05 release. Externally supplied gene trees still require independent input review.

> **Pipeline**: [L4-01-two-step](../../references/pipeline-L4-01-two-step.md)

**ASTRAL variant depends on gene tree properties, not crown age:**

| Gene tree property | Method | When |
|------|------|------|
| Single-copy, with branch lengths + support required by wASTRAL | **ASTRAL-IV + wASTRAL** | Run both summary estimators |
| Single-copy, without valid wASTRAL weights | **ASTRAL-IV** | Do not fabricate weights |
| Multi-copy gene families | **ASTRAL-Pro3** | Use the gene-family trees directly; no extra paralog-removal gate |
| Multi-copy with justified legacy compatibility needs | **ASTRAL-Pro2** | Separate legacy option, outside the current Pro3 template |
| Informative tree count | Dataset-specific assessment | Review information, coverage and independence. Confirm any minimum with the user. Counts alone do not establish adequacy. |

<a id="site-based"></a>
### L4-02 Site-based inference · CASTER and SVDquartets

> **Pipeline**: [L4-02-site-based](../../references/pipeline-L4-02-site-based.md)

Return to [WGA intake](#wga-intake) for inputs and prerequisites. The table
describes downstream choices after evaluation. Use crown age (Q3) as a heuristic.

| Relationship scale | CASTER method |
|:---|------|
| LCA <<100 Mya | CASTER-site, with an optional physical-window tree comparison |
| More distant | CASTER-site + CASTER-pair when pair prerequisites (including phased data) are satisfied. Offer a physical-window tree comparison separately. Pair supplements rather than replaces site. For deep divergences, assess saturation, compositional heterogeneity, and alignment reliability. |

For SVDquartets (PAUP*), confirm taxon groups, linkage, quartet sampling and support strategy. Matrices from [SNP preprocessing](../../references/snp-routing.md) can enter this family after review. The implemented infer_site_tree.py accepts integrity-checked L3-03 matrix releases, with explicit site evidence, sample-to-species mapping and confirmed method options. Tree counts concern the two-step input review and do not set matrix-method eligibility.

## L5 analysis

After upstream tree inference and review, [L5-01](../../references/pipeline-L5-01-discordance.md) describes overall discordance. [L5-02](../../references/pipeline-L5-02-discordance-attribution.md) evaluates ILS, introgression and gene-tree estimation error. Apply the [species-tree source policy](../../references/downstream.md#discordance-species-tree-sources). Exclude concatenation-inferred trees and the internal OrthoFinder species tree. Use the [L5 analysis contract](../../references/l5-analysis.md). The [environment catalog](../../references/environment.md#l5-environment) supports dependency checks. Real-data acceptance remains open. Do not automatically execute them.

**Site-pattern branch:** For global sequence/site-pattern evidence without physical coordinates, use Dstar in L5-01 to summarize user-reviewed quartet asymmetry and, when justified, its block-based contrast Z-score. Dstar-branch supplies the branch-level functional counterpart to f-branch for branch-focused screening. The skill does not execute Dsuite or HyDe natively. Dstar-branch reports D* and site-pattern counts. It does not calculate f4/f-branch statistics. The f-branch values are aggregates of f4-ratio results. Dstar_BPP then supports reviewed candidate model testing with BPP/MSCi. This Dstar-screen adaptation of D-BPP does not estimate HyDe hybrid proportions.

**WASTER exception:** WASTER does not provide physical-coordinate sliding-window visualization for L5-01. Its topology and matching SNP/site-pattern FASTA go directly to the L5-02 Dstar or Dstar-branch assessment. This route avoids orthology assignment and per-locus gene-tree estimation, while still requiring review of sample quality, SNP ascertainment, linkage, taxon sampling and model assumptions. Dstar evidence is not a definitive cause assignment. See [WASTER L5 handoff](../../references/downstream.md#waster-direct-route-to-l5-02).

## Independent routes outside L4

### WASTER — Direct from Layer 1

WASTER bypasses Layers 2–3 entirely. Accepts all FASTQ types + assembled FASTA, including mixed input.

```
Layer 1 QC'd reads / assemblies → waster → species tree with fixed-topology ML lengths
```

For the short-read WGS route, apply the recorded screening criteria of coverage ≥1× and crown age <100 Mya. These are workflow criteria. Apply the [input-specific rules](#short-reads) for capture and the separate [RAD contract](../../references/rad-seq.md) for reduced representation. Do not apply read depth to assembled FASTA. Above 5×, propose subsampling to ~5× with `seqtk sample` and wait for confirmation. The historical example does not establish a universally sufficient depth.

#### WASTER database planning

After recommending WASTER, **ask the user both questions and wait for their
answers before choosing mode-2 inputs or generating its execution plan**:

1. Does the study group have usable reference genomes that can join database building? / 研究类群是否有可用于建库的参考基因组？
2. Does the user have prior knowledge of sample relationships, such as known
   lineages, relative relatedness, or substantial morphological differences? / 是否已有样本亲缘关系的先验信息，例如已知谱系、亲缘远近或明显的形态差异？

The user explicitly requires this question step. If earlier context contains
likely answers, ask the user to confirm them. Unknown or unanswered is not “no”.
Do not proceed with dependent mode-2 selection until both answers arrive.

| Reference genomes | Relationship prior | Database input selection after user answers |
|---|---|---|
| Yes | Yes | Recommend eligible reference genomes plus representatives spread across the prior groups, avoiding concentration in one close lineage |
| Yes | No | Recommend eligible reference genomes; use a recorded random species selection for additional study representatives as needed by the sampling budget |
| No | Yes | Select representatives approximately evenly across the user's groups or diversity categories |
| No | No | Randomly sample distinct eligible species without replacement for mode 2, recording the seed and selected records |

Reference assemblies participate in WASTER pattern/consensus discovery as
ordinary uncompressed FASTA inputs; annotation is not required. Confirm taxon
identity, assembly quality and biological representation before using them.
Reads used alongside them must meet the same prepared-input contract. Reference
availability is recommended input enrichment, not a prerequisite for WASTER.

Use morphology as a proxy for selecting diverse representatives and record its
source and uncertainty. It does not supply measured genetic distances or
automatically become a guide/constraint topology. With a prior, aim for balanced
coverage of major groups, then add within-group representatives as the input and
resource budget permit; report groups lacking eligible data. Select by species
first, choosing a suitable individual/assembly for each, so densely sampled
species do not dominate solely because they have more files. If both answers
are no, use uniform random selection at this species level rather than uniform
sampling of filenames. The representative count must be stated with the
resource budget, not silently fixed at a cohort-specific value.

The supplied `waster.cpp` samples at most `--sampled` input **files**, default 16,
independently in its frequency and consensus stages. Merely adding a reference
or representative to a long list does not ensure it is sampled. Make an explicit
two-column database list containing M selected inputs and set `--sampled M`
(or a larger documented value) so both stages visit all selected inputs. Record
the selection seed, WASTER `--seed`, list/order, reference sources, group labels,
selection reasons, software version and parameters. This ensures participation
in the discovery stages, not that every group necessarily contributes retained
patterns or guarantees a particular topology.

Execution sequence after the design questions and sample choices:

```text
candidate FASTQ -> fastp QC + read EXISTING contamination reports
  -> propose high_q / query / omit; user must review decisions
selected high_q representatives + eligible reference FASTA
  -> mode 2: patterns.db, with --sampled M
approved high_q inputs + --continue patterns.db
  -> mode 3: high_q.snp.fa -> mode 4: high_q.nw
FOR EACH deferred query, extract SNPs separately:
  mode 3 single_query.fq.tsv + --continue patterns.db -> SAMPLE/query.snp.fa
AFTER ALL query SNPs succeed:
  cat ORIGINAL high_q.snp.fa Q1/query.snp.fa Q2/query.snp.fa ... -> all.snp.fa
  mode 4 all.snp.fa -C -c ORIGINAL high_q.nw -> ONE all.nw with ALL samples
```

The user chose existing contamination reports, not an added classifier. Q30 and
retention measure read quality and are not taxonomic contamination diagnoses.
Recommend severe/suspected samples be deferred from first-round reconstruction;
retain the data and require the user's reviewed decision. Missing reports mean
unknown, not contamination-free. Flagged inputs may only enter high_q after an
explicit override reason is recorded.

The mode-2 and high_q lists are distinct. Unselected high_q taxa still enter mode 3.
Reference assemblies used for discovery also enter high_q mode 3/4 and become
backbone tips. Query/omit samples never enter the shared DB. `query` defers a
sample to later placement; `omit` requires an explicit user decision to exclude
it from this analysis, preserving its original data. Query SNP calling uses the
same original DB; concatenate all query rows with the original high_q matrix
before one final constrained placement. Validate equal SNP widths, the complete
high_q-plus-all-queries tip set and unchanged induced
backbone splits; preserve each sample's contamination evidence when interpreting
its placement. Mode 2 produces an index, not a reference tree.

The implementation and input schemas are in
[waster-workflow.md](../../references/waster-workflow.md). The orchestration and
small real mode-4 checks are distinct from a full real-data mode-2/3 validation.

---

## Detailed Routes — Per Data Type

<a id="short-reads"></a>
### `fastq:wgs` / `fastq:target-capture`

> QC: [L1-03-wgs-target-capture-qc](../../references/pipeline-L1-03-wgs-target-capture-qc.md). WASTER: [L1-01-waster](../../references/pipeline-L1-01-waster.md).

| Depth | Crown age | Route |
|------|:---:|------|
| <1× | any | **NOT ASTER for nuclear** → organellar. Nuclear: CAPTUS/HybPiper/GeneMiner2 at <1×. |
| ≥1× | <100 Mya | **WASTER** (propose subsampling above 5× for confirmation) + [A] Locus extraction (taxon-matched probe set). <br> Plants: [A] only — BUSCO needs assembly; skip [B]. <br> Animals: [A] + [B] if assemblies available. |
| ≥1× | ≥100 Mya | **NOT WASTER** → [A] Locus extraction. Plants: skip [B] (no assembly). Animals: [A] + [B] if assemblies available. |

**Locus assembly by marker type**: the user explicitly specifies the set. Nuclear coding targets → compatible CAPTUS/HybPiper/GeneMiner2 original-mode entry; noncoding UCE → GeneMiner2 uce mode, independent of taxon. Do not automatically choose a plant/animal set or substitute coding references for UCE.
**CAPTUS coverage optimization**: `low` → CAPSKIM preset; `high` (>5×) → WGS preset + `--srt 50M`. Equivalent recovery (<0.3% difference), ~20% faster assembly.
**Plastid & mitochondrial co-extraction** (CAPTUS only): `-p SeedPlantsPTD -m SeedPlantsMIT` from built-in references. Organellar genes → concatenation at L3 only, interpreted as a supplementary organellar history rather than merged with the nuclear species tree.
**Higher coverage: assemble target regions first.** After QC, use [A] with a
taxon-matched target set (CAPTUS/GeneMiner2/HybPiper as applicable), then align
the recovered loci and infer gene/species trees. This means target-region
assembly, not a new whole-genome assembly. Eligible WASTER and reference-mapping
routes remain available alongside it.
**Composite with reference genome**. Eligible [C] mapping → L3-02 → [reviewed matrix or window routes](../../references/snp-routing.md). Keep [A] and [B] as independent comparisons.

**Fungal fruiting-body shallow WGS**: establish coverage, crown age, reference availability, and the possibility of a dikaryotic state before choosing a nuclear route. At <1×, do not infer a nuclear ASTRAL/BUSCO species tree; a mitochondrial or rDNA concatenated ML tree is preliminary evidence only. At >=1× and LCA <100 Mya, QC'd reads can enter WASTER; use reference mapping → window trees → L3-05 → ASTRAL as an additional route when a close reference exists. At approximately 100 Mya or deeper, do not make WASTER the primary result: use a close-reference window route when mapping quality is acceptable, or obtain deeper/targeted data. If an existing assembly meets BUSCO genome-mode prerequisites, complete single-copy BUSCO loci can provide an independent L3/L4 route. Do not propose a new genome assembly/annotation or treat fragmented sequence as sufficient evidence for reliable orthology.

<a id="long-reads"></a>
### `fastq:hifi` / `fastq:ont`

> Scope boundary: [L2-01-assembly](../../references/pipeline-L2-01-assembly.md).
> Ask whether assembled genomes already exist. Retain the high-level advice:
> long reads → external genome assembly → necessary annotation → downstream
> phylogenomics. Do not expand this into software selection, parameters or jobs.

If assemblies exist, reclassify them as `assembled-genomes` and use the entry
below. Check existing annotation and whether samples consistently represent
haploid, homokaryotic, dikaryotic or phased genomes before downstream comparison.
If those products are unavailable, explain which external assembly/annotation
stage and resulting files are needed; detailed execution remains outside scope.

<a id="rna-reads"></a>
### `fastq:rna-seq`

> Selected handoff: [L1-02 QC](../../references/pipeline-L1-02-rna-seq-qc.md) → [L2-01 assembly](../../references/pipeline-L2-01-assembly.md) → [L2-03 BUSCO assessment](../../references/pipeline-L2-03-busco.md) → [L2-05 OrthoFinder](../../references/pipeline-L2-05-orthofinder.md). Both OrthoFinder entries are implemented; supply the explicit gene/transcript mapping.

`L1-02-rna-seq-qc/rna_qc.py` covers read validation and BBDuk QC, publishing
`cleaned_reads.tsv`. [L2-01-assembly](../../references/pipeline-L2-01-assembly.md)
uses `rna_pipeline.py` for Trinity, TransDecoder, CD-HIT-EST CDS deduplication,
matched CDS/protein preparation and BLASTP screening, publishing `protein_inputs.tsv`.
BUSCO proteins-mode
assessment is performed separately by `L2-03-busco/assess_proteins.py`, which owns
lineage selection/configuration, execution and quality reports. Then hand the
selected complete L2-01 protein sets to OrthoFinder with those reports attached
by sample label. Do not reduce the input to BUSCO-only hits. Preserve matched
CDS, sample/taxon identities, screening policy and sequence-ID/cluster mappings.
Do not automatically apply completeness cutoffs or repeat prediction/deduplication.

This explicit RNA direction supersedes the earlier restriction to supplementary
OrthoFinder use for this workflow. The [handoff contract](../../references/rna-orthofinder-handoff.md)
defines the implemented adapter, confirmed longest-protein/CDS rule, remaining sampling
decisions, HOG/single-copy branches and downstream CDS/tree
boundary. QC'd RNA reads may also enter WASTER under its own prerequisites;
independent BUSCO/Angiosperms353 marker trees remain separate analyses.

<a id="existing-genomes"></a>
### `wga` / `assembled-genomes`

For unaligned assemblies compare the four [genome routes](#genome-fasta). For existing HAL, MAF or aligned FASTA use [WGA intake](#wga-intake) directly. ROADIES is a standalone sampling-to-species-tree branch. Apply the CASTER table only to eligible coordinate alignments.

> WGA belongs to [L3-01](../../references/pipeline-L3-01-alignment.md) → L3-02 → [L4-02 CASTER or SVDquartets](../../references/pipeline-L4-02-site-based.md). For FASTA+GFF3 explicitly offer [D]: longest protein/CDS isoform → HOG → WGDI/SOI → single-copy/family CDS → alignment/filtering/trees. See [genome routes](../../references/genome-phylogeny.md). BUSCO/target-marker sets remain independent selectable alternatives.

With no existing annotation, use applicable BUSCO/target-marker recovery;
genome-wide annotation is not a required skill step. The OrthoFinder inference shell requires prepared protein/CDS products; the implemented FASTA+GFF3 extractor generates them and matching WGDI inputs. Reliable, alignment-ready genomes can
also enter [E] as an independent WGA cross-check when its prerequisites hold.

See [site-based inference](#l4-02-site-based-inference--caster-and-svdquartets) for method selection. For the two-step alternative, infer trees from reviewed windows and pass them through L3-05 before L4-01.

WASTER also accepts assembled FASTA.

**Selected annotation/synteny route**: FASTA+GFF3 → longest protein/CDS isoform per gene → matched CDS/protein → OrthoFinder HOG/native orthology + WGDI blocks → SOI/SOG → separate single-copy/family CDS branches. It is not restricted to a supplementary WGD question. With fragmented assemblies, absent synteny is not evidence of orthology; confirm suitability. HOG and SOG remain different products, not renamed copies of one table.

Read [WGDI/SOI contracts](../../references/synteny-orthology.md) for the combined
route: WGDI blocks + actual OrthoFinder ortholog pairs → OI filter → MCL SOGs.
SOGs can be multi-copy; strict single-copy extraction is separate. Confirm
coordinates, comparisons, settings and insufficiency criteria. The new adapter
handles native OrthoFinder 3.2 compressed output rather than assuming old filenames.
For real data, follow the reference's parameter-gradient workflow and obtain the
user's final candidate selection before downstream continuation. For the
explanation and recommendation criteria, read
[WGDI/SOI parameter Q&A](comparison-guide.md#wgdi-soi-parameters).
The confirmed split is **copy-preserving SOG families → ASTRAL-Pro** and
**strict single-copy SOGs → ASTRAL-IV / eligible wASTRAL**. Both first require
matched **CDS** → L3-01 CDS alignment → L3-02 evaluation → L3-04 gene/gene-family trees. The RNA HOG/
single-copy route uses CDS downstream as well; protein remains orthology input.
Keep the branches and tip maps separate;
see the [handoff and implementation limits](../../references/synteny-orthology.md#confirmed-downstream-split).

<a id="gene-trees"></a>
### `gene-trees`

> ASTRAL: [L4-01-two-step](../../references/pipeline-L4-01-two-step.md). Concatenation: [L3-03-concatenation](../../references/pipeline-L3-03-concatenation.md).

| Copy state | Available tree evidence | Method |
|---|---|---|
| Single-copy | Valid branch lengths and support weights | ASTRAL-IV and eligible wASTRAL |
| Single-copy | Valid weights absent | ASTRAL-IV |
| Multi-copy | Gene-to-species mapping | ASTRAL-Pro3 |

Review informative tree count, taxon coverage and locus independence. Explain
insufficient information and confirm any dataset-specific minimum, without a
universal 50/100-tree cutoff. Single-copy and family sets remain separate.
Concatenation is a parallel option only when comparable sequences are available.
Use [L3-05 review](../../references/gene-tree-evaluation.md) for published L3-04 trees.

<a id="snp-data"></a>
### `snps` (VCF or SNP matrix)

> [SNP preprocessing](../../references/snp-routing.md) · [SNP FAQ](comparison-guide.md#snp-faq)

For VCF, resolve the [four intake checks](../../references/snp-routing.md#vcf-intake) before conversion or route selection. Confirm L3-03 concatenation, L4-02 site-based inference (CASTER or SVDquartets), or L3-04 window trees → L3-05 → L4-01.

---

## Quick Reference: Tool Compatibility

| Input | Preparation or direct analysis | Eligible inference after review |
|---|---|---|
| WGS or target capture reads | Consider WASTER at ≥1× and <100 Mya. Otherwise check the relevant mapping or marker route | Evaluate recovered matrices or loci separately |
| RAD-seq / ddRAD / GBS reads | WASTER → fixed-topology ML branch lengths | L3/L4 only with a separate justified matrix or locus set |
| RNA-seq or assemblies | Apply the RNA or genome intake rules, including WASTER eligibility | Use aligned markers, WGA or reviewed trees as applicable |
| Genome skimming <1× | Check low-coverage limitations | No automatic nuclear species-tree route |
| Raw HAL, MAF or VCF | Validate and convert before analysis | See [WGA intake](#wga-intake) or [SNP routing](../../references/snp-routing.md) |
| Reviewed matrix | Reuse an eligible matrix or prepare it in L3-03 | L3-03 concatenation or L4-02 CASTER / SVDquartets |
| Reviewed loci or coordinate windows | L3-04 gene or window trees → L3-05 | L4-01 ASTRAL-IV or eligible wASTRAL for single-copy data |
| Reviewed gene, family or window trees | Check copy state, mapping, weights and number of trees | L4-01 ASTRAL-IV / wASTRAL / ASTRAL-Pro |

> WASTER can process **mixed data types together** — WGS + RNA + target capture + assembled FASTA in one input list.

---

## Taxon-Specific Caveats

| Taxon | Notes |
|------|------|
| **Animals** | User-specified noncoding UCE set → GeneMiner2 with `--assembly-mode uce`. User-specified nuclear coding sets use a compatible coding entry; current CAPTUS -n is coding-only. BUSCO with a suitable lineage if assemblies are available; WASTER when its prerequisites hold. Never automatically choose the reference set. |
| **Plants (diploid/autopolyploid)** | Gene duplications common → prefer Pro3; Illumina-only assembly infeasible → WASTER. For a user-selected nuclear coding target set, consider CAPTUS where its input requirements hold. Recovery depends on data and references. |
| **Plants (allopolyploid)** | Haplotype-resolved subgenomes *before* Layer 1; each analyzed independently |
| **Fungi** | Multi-copy families → Pro3; HGT/parasexuality → interpret discordance cautiously. Fruiting-body shallow WGS requires coverage/reference/nuclear-state gating before a nuclear species-tree route. |
