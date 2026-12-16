# lcWGS vs Target Capture — Davis Lab (NEE 2025)

**Reference**: de Medeiros BAS, Cai L, Flynn PJ, Yan Y, Duan X, Marinho LC, Anderson C, Davis CC. 2025. A composite universal DNA signature for the tree of life. *Nature Ecology & Evolution* 9: 1426–1440. DOI: 10.1038/s41559-025-02752-1

**Corresponding author**: Charles C. Davis, Curator of Vascular Plants, Harvard University Herbaria.

---

## What the paper does

Develops **varKoding** — a method for species identification using ultra-low-coverage genome skimming data (<10 Mbp, i.e. <<1×) converted to 2D k-mer images and classified by neural networks. While the primary innovation is ML-based species ID, the paper demonstrates the fundamental power of genome skimming over traditional barcoding and, by extension, target capture approaches.

## Key insight for phylogenomics

The paper's broader context — and the Davis lab's broader research program — establishes that **genome skimming provides far more information than targeted approaches**:

1. **Data volume**: WGS captures the entire genome; target capture captures only the probe-targeted loci (e.g. 353 genes for Angiosperms353). This is orders of magnitude more signal.
2. **Robustness**: The varKoding paper shows reliable species identification from herbarium specimens using <<1× coverage — far less than typical lcWGS (1–5×) or target capture sequencing depth.
3. **Universal applicability**: Unlike probe sets that are taxon-specific (HymV2 for Hymenoptera, Angiosperms353 for plants), genome skimming works across all taxa with no probe design.

## Relevance to ASTER

For within-family phylogenetics (**<100 Mya crown age**):

- Both **WGS + WASTER** and **target capture → ASTRAL** should be presented as valid routes
- WASTER benefits from orders of magnitude more genomic signal (entire genome vs. hundreds of preselected loci), making it potentially more reliable
- Target capture provides independent gene tree-based cross-validation
- The two routes are complementary, not mutually exclusive — recommend running both and comparing

Target capture remains valuable for: (a) integrating with legacy probe-enriched data, (b) extremely large genomes where WGS at sufficient coverage is cost-prohibitive, (c) probe set validation studies.

## Related reading

- Branstetter et al. 2026 (bioRxiv): lcWGS outperforms UCE enrichment in bees — see `knowledge-base/lcWGS-vs-UCE-Branstetter2026.md`
- Davis CC. 2023. The herbarium of the future. *Trends in Ecology & Evolution* 38(5): 412–423 — argues for genome skimming as the future of herbarium genomics
