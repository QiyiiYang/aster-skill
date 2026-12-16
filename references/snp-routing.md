# Preprocessing and routing SNP and reference-coordinate data

SNP describes an input type. Confirm sample/species relationships, provenance, reference version, invariant-site retention, callable regions, heterozygote handling, filtering history and coordinates before asking the user to choose a feasible route. The same reviewed data may support method comparisons.

<a id="vcf-intake"></a>
## Four required VCF intake checks

Inspect the user-selected VCF header, sample genotypes, calling/filtering records, statistics and region evidence first. For each item record **observations in the current file, upstream processing, evidence sources and scope**. Spot checks describe only the inspected scope. Summarize user-supplied or sufficiently evidenced facts directly. Ask only about unknown or conflicting history, pausing dependent conversion and inference until resolved. Confirm new analysis choices under the [analysis confirmation rules](analysis-confirmation.md).

| Check | Contents and evidence |
|---|---|
| Invariant sites | Determine whether callable invariant sites are retained. Distinguish sitewise records, gVCF reference blocks and variant-only records. Use callable regions and output settings to establish coverage. A homozygous-reference genotype in one sample does not establish invariance across samples. |
| Polymorphic sites | Check retention of biallelic, triallelic and tetra-allelic SNPs, biallelic-only selection, splitting of multiallelic records and frequency filtering. Use original records, sample GT and logs to distinguish splitting from deletion. |
| Multicopy sites | Determine whether retained, excluded or merely flagged. Check reference version, multicopy exclusion BED or single-copy allowed regions and actual application records. Multiple alleles, depth and heterozygosity alone cannot establish copy number. Before single-copy analysis, verify region evidence under [L2-04](mapping-intake.md) and exclude multicopy regions. |
| Heterozygous genotypes | Inspect GT by sample and ploidy. Distinguish unchanged retention, sample-specific masking, whole-site deletion and forced homozygosity. Diploid `0/1`, `0|1` and `1/2` are heterozygous. Count missing and partially missing calls separately. Absent GT or no observed heterozygotes does not establish upstream filtering. |

Under the homozygous-recovery rule, set only the heterozygous sample at that position to N, preserving other samples' credible homozygous bases. If upstream processing deleted columns or rewrote GT, record information loss and request pre-processing data when recovery is necessary. Do not infer original genotypes from current missing values.

See the [VCF specification](https://samtools.github.io/hts-specs/VCFv4.5.pdf) for genotype encoding and [bcftools norm](https://samtools.github.io/bcftools/bcftools.html#norm) for multiallelic splitting.

## Three routes

| Analysis goal | Starting from reviewed data | Species-tree inference |
|---|---|---|
| Concatenation | Generate a supermatrix and initial partitions with L3-03 `matrix` | Continue L3-03 `models`, review and choose ML or Bayesian inference |
| Site-based | Reuse `matrix/supermatrix.fasta` or an existing qualified matrix, preserving sample, locus and block mappings | Enter L4-02 CASTER or SVDquartets. Skip concatenation model selection and gene trees |
| Two-step | With physical positions, define and evaluate windows. Reuse existing qualified windows | L3-04 window trees → L3-05 assessment and review → L4-01 ASTRAL-IV or wASTRAL with compatible weights |

Multicopy gene-family trees separately enter L4-01 ASTRAL-Pro. Multiallelic SNPs and multiple samples per species alone do not establish multicopy gene families.

## Input checks

- **Reference-mapped all-site data.** Follow [L2-04 rules](mapping-intake.md), retaining credible invariant and multiallelic sites. Read `evaluate_inputs.tsv` and coordinate, sample and sequence maps. Windows are already aligned and enter L3-02 statistics, filtering and review directly, skipping MAFFT. Prevent overlapping windows from counting a coordinate twice in concatenation.
- **External VCF or SNP matrices.** Confirm variant-only selection, removal of sites with three or more alleles and minor-allele-frequency filtering. Do not replace absent records with reference bases. For SNP-only input, assess each method's ascertainment and linkage assumptions. Do not use all-site models until correction and tool support are confirmed. L2-04 has no generic VCF importer. Raw VCF cannot enter tree-inference programs directly.
- **Missing position or block information.** Do not invent physical windows from SNP row numbers. Pause analyses requiring original coordinate mappings. Preserve coordinate relationships across column filtering and concatenation. Check missingness, coverage, linkage and window informativeness.
- **WASTER SNP panels.** Keep them paired with the fixed-topology branch-estimation workflow. Independently verify suitability before supplementary comparisons.

[Execution entry points and implementation scope](pipeline-execution.md) · [Concatenation](concatenation.md) · [Per-locus inference](gene-trees.md) · [Tree evaluation](gene-tree-evaluation.md)
