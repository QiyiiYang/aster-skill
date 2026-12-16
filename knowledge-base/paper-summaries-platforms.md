# Phylogenomic Data Platforms: Two Key Papers

Summaries of two papers describing major phylogenomic platforms relevant to the ASTER ecosystem.

---

## 1. GeneMiner2: Accurate and Automated Recovery of Genes From Genome Skimming Data

**Authors:** Xinyi Yu, Zizhen Tang, Zhen Zhang, Yongxiu Song, Hao He, Yi Shi, Jiaqing Hou, Yan Yu (corresponding author, Sichuan University)
**Journal/Year:** Molecular Ecology Resources, 2026
**DOI:** 10.1111/1755-0998.70111

**Summary:**

This paper presents GeneMiner2, a major upgrade to the GeneMiner tool for recovering target genes from low-coverage genome skimming (genome skimming) data. The tool addresses a key bottleneck in phylogenomics: existing tools like Read2Tree and HybPiper struggle when working with low-coverage data from taxa lacking a closely related reference genome.

GeneMiner2 introduces three core algorithmic improvements over its predecessor. First, a two-level hash table accelerates k-mer filtering by up to 960× compared to the original GeneMiner. The Level 1 table maps each k-mer to a pointer, and the Level 2 table uses quotient hash tables with compact hashing via bucketing and partial-key cuckoo hashing for memory-efficient de-duplication. Second, fine-grained read filtering uses three statistical tests to detect and handle complex heterozygous regions: the Wald-Wolfowitz runs test for k-mer direction reversals, the longest run test (Flajolet-Sedgewick estimate with Gumbel distribution), and a k-mer identity test comparing match proportions in both directions via z-test. Third, adaptive k-mer selection chooses an optimal k-mer size per gene, balancing anchor k-mer count against read length to maximize assembly accuracy.

The tool was validated on both simulated and empirical data. In simulations spanning 10 species × 1,000 single-copy genes, with coverage from 1× to 10× and reference divergence from 0.05 to 0.2, GeneMiner2 recovered complete target sequences in all conditions, with >80% rated as high quality (L1–L2). Compared to the conventional MEGAHIT + BLAST pipeline, correct assemblies were 3–96× higher. On empirical Apioideae (Apiaceae) genome skimming data, assembly time was reduced by 90.2% vs Read2Tree and 85.8% vs HybPiper. The species tree inferred from GeneMiner2-recovered sequences was topologically concordant with transcriptome-based results, while Read2Tree and HybPiper trees showed topological inconsistencies.

GeneMiner2 integrates the full workflow from raw reads to time-calibrated species tree, including MAFFT alignment, trimAL trimming, FastTree/IQ-TREE/ASTRAL-III phylogeny, and MCMCTree dating. It provides a cross-platform GUI and can detect paralogy via OrthoFinder.

**Relevance to ASTER:** GeneMiner2 is a critical upstream tool for the two-step (gene tree summary) route of the ASTER pipeline. It efficiently produces gene trees from low-coverage data for input into ASTRAL/wASTRAL, particularly for non-model plant taxa where genome assembly is infeasible. Its integration of ASTRAL-III as the default species tree method makes it a natural companion to the ASTER ecosystem.

---

## 2. A Comprehensive Phylogenomic Platform for Exploring the Angiosperm Tree of Life

**Authors:** William J. Baker, Paul Bailey, Vanessa Barber, et al. (PAFTOL consortium, Royal Botanic Gardens, Kew)
**Journal/Year:** Systematic Biology, Volume 71, Issue 2, Pages 301–319, 2022
**DOI:** 10.1093/sysbio/syab035

**Summary:**

This landmark paper describes the Plant and Fungal Trees of Life (PAFTOL) project at the Royal Botanic Gardens, Kew — the most ambitious angiosperm phylogenomics initiative to date. Its long-term goal is to build a complete species-level tree of life for all ~330,000 flowering plant species, with an intermediate target of sampling at least one species from all 13,862 angiosperm genera.

The platform is built around the Angiosperms353 probe set — 353 low-copy, protein-coding nuclear orthologs designed from the 1KP (One Thousand Plant Transcriptomes) project, targeting approximately 260 kbp of sequence from any flowering plant. The workflow proceeds in three stages: (1) Sample processing — DNA extraction from herbarium specimens, silica-dried tissue, and living collections, followed by library preparation (NEBNext Ultra II) and hybridization enrichment with Angiosperms353 probes at 65°C for 24 hours, sequenced on Illumina MiSeq (2×300 bp) or HiSeq (2×150 bp). (2) Data analysis — sequence assembly using a custom pipeline (recoverSeqs) combining Trimmomatic trimming, TBLASTN alignment, OverlapSerial assembly, and exonerate protein-to-genome alignment. Public data (1KP transcriptomes, annotated genomes) are mined to supplement the target capture data. Each sample passes dual validation: DNA barcode verification and phylogenetic placement testing. (3) Phylogenetic inference — multiple sequence alignment with UPP 4.3.12, gene tree inference with IQ-TREE 2.0.5 (GTR+F+R, ultrafast bootstrap), TreeShrink for outlier branch removal, and species tree inference with **ASTRAL-III**. Low-support branches (bootstrap <30%) are collapsed before species tree inference.

Data Release 1.0 comprised 3,099 validated samples covering all 64 angiosperm orders (100%), 404 families (96%), and 2,333 genera (17%). The total dataset contained 824,878 sequences, 489,086,049 base pairs, and 532,260 alignment columns (96% variable, 89% parsimony-informative). Median gene recovery per sample was 284 genes; median per-gene sample count was 2,421. The ASTRAL normalized quartet score was 0.82, with 76.8% of nodes well-supported (local posterior probability ≥95%). While 96% of testable families were monophyletic, only 58% of APG IV inter-ordinal relationships were supported, reflecting nuclear-plastid phylogenetic conflict, particularly in eudicots.

All data are openly accessible through the Kew Tree of Life Explorer (https://treeoflife.kew.org) under a CC BY 4.0 license.

**Relevance to ASTER:** This is one of the largest real-world deployments of ASTRAL-III in plant phylogenomics. It demonstrates the scalability of summary methods to datasets with thousands of samples and hundreds of genes. The nuclear-plastid conflict findings also highlight the importance of the ASTER ecosystem's cross-validation philosophy — running multiple methods (CASTER site-based + ASTRAL gene-tree-based) to surface genuine phylogenetic conflict rather than analytical artifact.

---

*Compiled on 2026-07-10. Summaries based on full-text content extracted from journal websites. Readers should consult the original publications for complete details.*
