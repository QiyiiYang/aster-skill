# General guide to the ASTER software suite

> **ASTER: A Package for Large-scale Phylogenomic Reconstructions**
> Author of ASTER, Chao Zhang, Peking University. This file preserves historical source notes. Current routing and confirmed analysis choices take precedence over historical recommendations and thresholds.
> Paper by Zhang, Nielsen and Mirarab. MBE 2025. https://doi.org/10.1093/molbev/msaf172

---

## 1. Tool overview

| Software | Input | Features reported in the source notes |
|------|------|------|
| **ASTRAL-IV** | Unrooted gene-tree topologies | Integrates CASTLES-II for branch lengths in substitutions |
| **Weighted ASTRAL (wASTRAL)** | Gene trees with branch lengths and supports | Weighting can improve accuracy. Gene flow can violate its assumptions |
| **ASTRAL-Pro3** | Unrooted multicopy gene-family trees | Accounts for paralogy, with plant and fungal applications |
| **CASTER-site** | Whole-genome alignments | Site-pattern method, reported to be 1-2 orders of magnitude faster than ML in comparisons |
| **CASTER-pair** | Same broad input class as CASTER-site | Slower complementary method. Confirm phasing and input requirements |
| **WASTER** | Raw reads or assembled genomes | Alignment-free inference, with examples at 1.5X coverage |
| **TAPER** | Multiple sequence alignments | Corrects alignment segments using two-dimensional outlier detection |
| **D* statistic** | Species tree and gene trees | Hybridization and ancient-introgression testing |

## 2. Historical tool-selection outline attributed to Chao Zhang

```
Input data type
├─ Raw reads -> WASTER (the source example used 1.5X) -> Cactus -> CASTER
├─ Whole-genome alignment or SNP matrix
│   ├─ Fast inference -> CASTER-site
│   └─ Complementary analysis -> CASTER-pair, with phasing requirements checked
├─ Single-copy gene trees
│   ├─ Branch lengths and supports available, with appropriate gene-flow assumptions -> Weighted ASTRAL
│   ├─ wASTRAL assumptions unmet -> ASTRAL-IV
│   └─ Fewer than 50 loci -> IQ-TREE/RAxML concatenation was a historical suggestion, not a current universal cutoff
├─ Multicopy gene-family trees, including plants -> ASTRAL-Pro3
└─ Hybridization/introgression hypotheses -> user-confirmed Dstar quartets/branches, followed by Dstar_BPP for explicit BPP/MSCi model comparisons when appropriate
```

### Additional notes
- ASTRAL-IV integrates CASTLES-II and can directly estimate branch lengths in substitutions without an IQ-TREE re-estimation step.
- CASTER/WASTER topologies can receive branch lengths through fixed-topology IQ-TREE `-te` analysis.
- IQ-TREE `-te` does not model ILS in the same way as CASTLES.
- The source recommends comparing CASTER-site and CASTER-pair where their input requirements are met.
- WASTER -> Progressive Cactus -> CASTER is one suggested workflow.

## 3. Names
- **WASTER and wASTRAL are distinct**. WASTER accepts reads, while wASTRAL accepts gene trees.
- **ASTRAL-hybrid and wASTRAL** refer to the same method. The former is an older name.
- **ASTRAL-Pro** refers to paralogs and orthologs.
- **ASTER** names the suite. ASTRAL, CASTER and WASTER name individual tools.

## 4. Installation
- **Windows/macOS/Linux** Download and extract the appropriate archive.
- **conda** `conda install aster` or `mamba install aster`.
- **Compilation** Use `make` on Linux, macOS or WSL, and MinGW with `make.bat` on Windows.
- **Windows GUI** Download the Windows branch archive and run `exe/aster-gui.exe`.
- **CASTER compilation** Requires g++ >=7 with C++17. `g++ -std=gnu++17 -march=native -Ofast -pthread src/caster-site.cpp -o bin/caster-site`.

## 5. General workflows

### Gene trees to a species tree with ASTRAL
1. Identify homologous genes using OrthoFinder or OrthoMCL.
2. Extract single-copy loci, or multicopy families for Pro.
3. Align using MAFFT or MUSCLE.
4. Infer unrooted gene trees with IQ-TREE or RAxML.
5. Infer the species tree using ASTRAL(-IV), ASTRAL-Pro or wASTRAL.
6. Optionally use bootstrap `-b` and `--gene-only` where supported.

### Whole genomes to a species tree with CASTER
1. Mask repeats in assembled genomes using RepeatMasker.
2. The historical outline concatenates scaffolds into one sequence per species. Follow current alignment input contracts and preserve coordinate mappings.
3. Align genomes using Progressive Cactus or lastz.
4. Infer with CASTER-site and compare with CASTER-pair when appropriate.

### Raw reads to a species tree with WASTER
1. Subsample reads. Historical examples used roughly 5G or 10X.
2. Infer an initial tree with WASTER.
3. Optionally align genomes with Cactus and infer with CASTER.

## 6. CASTLES branch-length methods

| Method | Application | Model distinction |
|------|------|--------|
| **CASTLES-2** | Integrated into ASTRAL-IV | Accounts for ILS |
| **CASTLES-Pro** | Integrated into ASTRAL-Pro3 | Accounts for ILS and GDL |
| **caster-site_branchlength** | CASTER topology | Does not account for ILS in these notes |
| **waster_branchlength** | WASTER topology | Does not account for ILS in these notes |
| **IQ-TREE -te** | Fixed topology | Conventional substitution-model estimation, without explicit ILS |

> ASTRAL-IV and ASTRAL-Pro3 integrate branch-length estimation.

## 7. Historical benchmark examples

| Tool | Data size | Time | Hardware |
|------|---------|------|------|
| ASTRAL-IV | 363 species and 63,430 gene trees | 2 hours | 32 cores |
| ASTRAL4 (C++) | 8,000 gene trees | 10 minutes | Standard hardware in the source example |
| Java ASTRAL 5.7.8 | Same example | 4 days | Same hardware |
| CASTER-site | 241 mammals, >700 GB | 30 hours | 64 cores and 512 GB |
| CASTER versus two-step methods | — | Reported 800-fold speedup | — |
| WASTER | SR201 simulated data | Reported 5.1-fold speedup over RAxML-NG | — |
| CASTLES-Pro | 100 species and 10,000 genes | <1 minute | — |
| ASTRAL-Pro | 100 species and 1,000 families | Approximately 20 seconds | 28 cores |

## 8. Historical ASTER timeline

| Date | Event recorded in the source notes |
|------|------|
| 2018 | ASTRAL-III publication in BMC Bioinformatics |
| 2020 | ASTRAL-Pro publication in MBE |
| 2021 | TAPER publication in Methods in Ecology and Evolution |
| 2022 | wASTRAL publication in MBE and establishment of the ASTER discussion group |
| 2023 | CASTLES publication in Bioinformatics and CASTER bioRxiv preprint |
| 2024-02 | ASTRAL-IV internal testing first discussed |
| 2025-03 | WASTER accepted by MBE |
| 2025-05 | General ASTER paper published in MBE |
| 2025-09 | Chao Zhang joined Peking University as an assistant professor |
| 2025-11 | CASTER paper published in Science |
| 2026-03 | WASTER formally online in MBE |
| 2026 Q2 | CASTLES-Pro publication in GBE |
| Future in the source notes | ASTER2, including `-j` constraints and combined CASTLE site/pair methods |

## 9. Historical community guidance
- Include the taxonomic group, preferably genus or family, when asking a biological question.
- For the discussion group, check the [project repository](https://github.com/chaoszhang/ASTER).
- The source author notes that time-zone differences can delay replies.
- Zhang's comments emphasize helping within his expertise and respecting specialist knowledge.
