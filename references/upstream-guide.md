# Upstream tools guide

Apply the [Skill-wide user-confirmation rule](analysis-confirmation.md) to every
concrete task: confirm required inputs/choices and the proposed settings before
using them. A recommendation, default or discovered file does not authorize a
choice. Reuse still-applicable explicit confirmations, and wait for unresolved
required information before dependent execution or changes.

## Cactus (Progressive Cactus) for whole-genome multiple alignment

A core tool for preparing whole-genome alignments for CASTER.

### Prerequisites
- **Existing suitable genome assemblies**. Confirm required soft-masking status, provenance and method. Record missing prerequisites. Whole-genome assembly and annotation tool selection and batch execution are outside this skill's scope.
- Confirm **guide-tree** provenance, rooting and scale through [L3-01 guide preparation](wga-guide-tree.md).
- Plan substantial memory and suitable high-memory compute resources.

### Recommended workflow

1. Review samples and lengths in an existing trusted tree. Otherwise recommend WASTER followed by fixed-topology ML, or reuse a reviewed single-copy marker tree.
2. Preview and confirm through `guide-tree`, then write the tree as the first seqFile line in `align`, followed by samples and paths. Run Cactus under the [execution contract](wga-workflow.md).
3. Export HAL, audit coordinates, apply confirmed filtering and convert. Continue to eligible CASTER or physical-window analysis.

### Alternative LASTZ route for small datasets
- Pairwise alignments relative to a shared reference.
- Combine eligible homologous reference regions using a coordinate-aware workflow.
- This offers a different alignment strategy whose suitability requires dataset-specific review.
- Convert eligible MAF to supported FASTA before CASTER.

### Alignment sensitivity
Cactus and LASTZ alignment choices can affect the final tree. A confirmed comparison can assess robustness, with agreement providing complementary evidence.

---

## OrthoFinder for orthology inference

A core tool for preparing orthology evidence and gene families for ASTRAL/ASTRAL-Pro3.

### Basic use
```bash
orthofinder -f protein_sequences/ -t 32
```
- Input consists of one protein FASTA per species.
- Outputs include orthogroups, gene trees and its internally inferred species tree.
- Review the internal tree for its orthology role and independently evaluate downstream species-tree inference.

### Filtering recommendations
- Single-copy genes use matched CDS, MAFFT protein-guided alignment, evaluation, IQ-TREE or another confirmed engine, then ASTRAL-IV/wASTRAL.
- Multicopy families can enter ASTRAL-Pro3 with the required map.
- Evaluate length and missingness at the record and locus levels using the confirmed L3-02 rules.
- Occupancy criteria require dataset-specific confirmation. A universal 50% contribution threshold is not enforced.

### Alternative tools
- **FastOMA** provides an alternative orthology-inference approach.
- **Paragone** provides supplementary paralog filtering for selected multicopy-to-single-copy analyses.

---

## MAFFT for multiple sequence alignment

A core tool for preparing locus alignments for gene-tree and species-tree analysis.

### Basic use
```bash
mafft --localpair --maxiterate 1000 --thread 8 input.fa > output_aln.fa
```
- `--auto` lets MAFFT select its algorithm. The confirmed skill default is L-INS-i, with alternatives explicitly selectable.
- Batch scripts support large locus collections.

### Post-alignment processing
- trimAl is a user-selected alternative for column trimming, for example `trimal -in aln.fa -out trimmed.fa -automated1`.
- TAPER masks suspicious sequence. Follow L3-02 per-record filtering and the confirmed method rather than automatically chaining tools.

---

## Gene-tree inference

Nucleotide gene trees have [traditional ML and CASTER multiple-start](gene-trees.md) routes. Select a substitution model per locus using supported ModelFinder, MOOSE or ModelTest-NG combinations. After confirming selection/search compatibility, run `gene_trees.sh` in [L3-04-gene-trees](../pipeline-templates/L3-04-gene-trees/). Scripts ship in the package and bind execution-host absolute tool paths.

This contract applies to nucleotide alignments. Protein MSA must not silently fall back to `iqtree -m MFP -B`. A separate protein gene-tree protocol requires implementation and validation first.

### Fixed-topology branch-length estimation

All WASTER routes, including WGS, RNA, target, RAD, genome and mixed inputs, estimate lengths on the final WASTER
topology through the common Python and shell entries. See the [shared workflow](waster-branch-lengths.md)
and `estimate_branch_lengths.py`. Confirm model, SNP ascertainment treatment and resources, then verify unchanged topology.
The following complete-alignment example cannot be applied to a WASTER-selected SNP matrix without review.
```bash
iqtree -s aln.fa -te fixed_tree.nw -m GTR+G --keep-ident -T AUTO  # require IQ-TREE >=3
```
- Outputs are substitution lengths conditional on the topology. Divergence times require a separate clock and calibration analysis.
- **Caveat**. IQ-TREE `-te` does not model ILS. CASTLES-II has a distinct estimation objective and requires an eligibility review.

### Key parameters
- Historical advice about sequences below 1,000 bp is a caution about information content. Apply the confirmed 200/300 bp per-record policy and dataset-specific assessment instead of a universal 1,000 bp exclusion.
- Composite aBayes labels such as `/1` and `/0.994` can trigger wASTRAL `stod` errors. Parse and validate the intended support component under the current weight contract before conversion.

---

## Review existing repeat masking

For supplied soft-masked genomes, record provenance, repeat library/method and consistency across samples,
then verify the chosen WGA input requirements. Record unmet prerequisites when products are absent.
Do not design or execute a new whole-genome assembly or annotation workflow here.

---

## Other common tools

| Tool | Purpose | Command or interface |
|------|------|------|
| trimAl | Alignment trimming | `trimal -in aln.fa -out trimmed.fa -automated1` |
| Gblocks | Alternative alignment trimming | Graphical interface available |
| SeqKit | Sequence manipulation | `seqkit sort -l input.fa` |
| CD-HIT | Similarity-based redundancy reduction | `cd-hit -i input.fa -o output.fa -c 0.95` |
| BUSCO | Genome completeness | `busco -i genome.fa -l lineage_odb10 -m genome` |
| Dstar / Dstar-branch | Quartet/site-pattern or branch-directed screening | See [Dstar interface and workflow](../knowledge-base/ASTER-doc-Dstar.md) |
| PhyloNet | Phylogenetic networks | Hybridization, introgression and gene flow |
| PhyloSuite | Integrated phylogenetic workflow | Graphical interface with ASTER integration |
