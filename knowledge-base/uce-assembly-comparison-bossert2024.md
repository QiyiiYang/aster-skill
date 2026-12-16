# UCE Assembly Methods Comparison — Bossert et al. 2024

**Reference:** Bossert S, Pauly A, Danforth BN, Orr MC, Murray EA. 2024. Lessons from assembling UCEs: A comparison of common methods and the case of *Clavinomia* (Halictidae). *Molecular Ecology Resources* 24: e13925. DOI: 10.1111/1755-0998.13925

---

## What this paper does

Systematic comparison of five DNA assembly methods for UCE (Ultraconserved Elements) data: **ABySS**, **HybPiper**, **SPAdes**, **Trinity**, **Velvet**. Tested on 63 UCE-only halictid bee samples (Hymenoptera, HymV2 bait set), plus 12 additional samples (genomes + UCE v1 assemblies) for a 75-taxon phylogenetic analysis. Validated with simulation (2,500 loci, 96 taxa, GTR model, 5-20× coverage).

---

## Key results: assembler ranking

### Locus recovery (quantity)

| Rank | Method | 90% completeness loci | Notes |
|:---:|--------|:---:|------|
| 1 | **SPAdes** | ~1,200 | Best taxon representation across all thresholds |
| 2 | ABySS | ~600 | |
| 3 | Velvet | ~600 | |
| 4 | HybPiper | ~80 | Guided assembly; fewer loci but higher quality |
| 5 | Trinity | ~16 | **Near-total failure at 90%**; also excluded most loci due to multi-contig matches |

For 57/63 samples (90.5%), SPAdes recovered more loci than any other method.

### Alignment quality (per-locus properties)

| Rank | Method | Alignment length | % missing | Parsimony-informative sites |
|:---:|--------|:---:|:---:|:---:|
| 1 | **HybPiper** | Longest | Lowest | Highest |
| 2 | SPAdes | Good | Good | Good |
| 3 | ABySS | Medium | Medium | Medium |
| 4 | Velvet | Short | High | Low |
| 5 | Trinity | Short | High | Low |

### Phylogenetic accuracy (RF distance to species tree)

| Rank | Method | Gene tree accuracy |
|:---:|--------|:---:|
| 1 | **HybPiper** | Best — gene trees most congruent with species tree |
| 2 | Trinity | Good |
| 3 | SPAdes | Good |
| 4 | ABySS | Worse |
| 5 | Velvet | Worst |

### Clock-likeness

Trinity > ABySS ≈ HybPiper ≈ SPAdes > Velvet (differences small).

---

## Verdict & recommendations

1. **Maximum information**: SPAdes — most loci, best taxon representation, good alignment statistics. Recommended for most UCE phylogenomic studies.

2. **Subsampled/curated analyses** (e.g., BEAST divergence time, subset of best loci): HybPiper — fewer but highest-quality loci, most accurate gene trees.

3. **Avoid**: Trinity (recovers almost nothing at strict completeness) and Velvet (lowest quality and accuracy).

4. **Hybrid strategy** (Nguyen et al. 2021 approach): run multiple assemblers, retain the longest loci — combines strengths of SPAdes (quantity) and HybPiper (quality).

---

## Simulation validation

Simulated 2,500 loci under realistic UCE parameters (500 bp, ~20% missing, 5-20× coverage on NovaSeq + HiSeq). Results largely congruent with empirical findings — SPAdes performed best, Trinity and Velvet trailed.

---

## Relevance to ASTER / CAPTUS

- **CAPTUS** uses MEGAHIT as its sole assembler, which was not tested in this study. MEGAHIT is a different class of assembler (compressed de Bruijn graph) than the five tested here.
- **Phyluce** default for recent versions (1.7.1) = SPAdes with `--careful` + `--sc` — this paper validates that choice as optimal among tested options.
- For ASTER two-step pipeline: better assemblies → better gene trees → better ASTRAL species tree. This paper shows assembly method significantly affects species tree topology (4 different topologies from 5 methods).
- If processing UCE data with CAPTUS: `captus assemble --preset CAPSKIM` uses MEGAHIT with tuned k-mer parameters. No direct comparison to SPAdes exists, but MEGAHIT's performance on low-coverage data (CAPTUS paper on *Cucurbitales*) suggests it is competitive.
