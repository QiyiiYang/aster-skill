# CAPTUS — Assembly of Phylogenomic Datasets from HTS Data

**Reference:** Ortiz EM, Höwener A, Shigita G, Raza M, Maurin O, Zuntini A, Forest F, Baker WJ, Schaefer H. 2026. A novel phylogenomics pipeline reveals extensive topological conflict in the evolution of the angiosperm order Cucurbitales. *Systematic Biology*, syag046. DOI: 10.1093/sysbio/syag046

**GitHub:** https://github.com/edgardomortiz/Captus

**Documentation:** https://edgardomortiz.github.io/captus.docs

**Bioconda:** `conda create -n captus -c bioconda -c conda-forge captus`

**Current version:** 1.x (Python 3, MIT license)

---

## What it does

CAPTUS is a Python pipeline for building phylogenomic datasets from mixed high-throughput sequencing data types. It handles four input categories in a single workflow:

- **Target capture / Hyb-Seq** (Angiosperms353, custom probes)
- **Genome skimming** (ultra-low coverage WGS)
- **RNA-seq** (transcriptome)
- **High-depth WGS** (whole genome sequencing)

Core design principle: emulate ipyrad's usability (simple, parallel, reproducible, well-reported) in the Hyb-Seq and mixed-data space, replacing the manual multi-tool stitching required by HybPiper/SECAPR.

---

## Four-module workflow

```
captus_assembly clean    → Trimming (bbduk) + QC (FastQC/Falco)
captus_assembly assemble → De novo assembly (MEGAHIT) + depth estimation (Salmon) + GC filtering
captus_assembly extract  → Marker search (Scipio for proteins, BLAT for DNA) + novel marker discovery (MMseqs2 clustering)
captus_assembly align    → MAFFT/MUSCLE5 alignment + 2 paralog filters (naive + informed) + trimming (ClipKIT)
```

**Assembly presets:**
| Preset | Optimized for | K-mer range | MEGAHIT settings |
|--------|:---:|---|---|
| `CAPSKIM` (default) | Target capture + genome skimming | 21–121 | --min-count 2, --kmin-1pass |
| `RNA` | RNA-seq data | 21–91 | --min-count 2 |
| `WGS` | High-depth WGS | 21–141 | --min-count 3 |

---

## Five marker types extracted simultaneously

| Type | Code | Tool | Reference targets bundled |
|------|:---:|------|------|
| Nuclear proteins | NUC | Scipio | Angiosperms353 (curated), Mega353 (curated) |
| Plastid proteins | PTD | Scipio | SeedPlantsPTD (83 proteins, 2,194 seqs) |
| Mitochondrial proteins | MIT | Scipio | SeedPlantsMIT (45 proteins, 167 seqs) |
| Miscellaneous DNA | DNA | BLAT | User-provided (e.g., plastome segments, introns, RAD loci) |
| Clustering-derived markers | CLR | MMseqs2 | De novo discovery from unused contigs |

Four output formats per protein extraction: amino acid (AA), coding sequence (NT), full gene with introns (genes), flanked gene (genes_flanked). Alignments provided as unfiltered, paralog-filtered (naive + informed), untrimmed, and trimmed.

---

## Benchmark: CAPTUS vs HybPiper

Tested on 452 Cucurbitales samples spanning all four data types, with Angiosperms353 reference targets. All runs on identical hardware (2.7 GHz Xeon E5, 24 threads, 64 GB RAM, 6 threads/sample, 4 samples concurrently).

| Metric | CAPTUS | HybPiper-BLASTX | HybPiper-DIAMOND |
|--------|:---:|:---:|:---:|
| **Running time** | Medium | Slowest | **Fastest** |
| **Loci recovered** | **Most** (all data types) | Fewer | Fewer |
| **CDS length recovered** | **Longest** (all data types) | Shorter | Shorter |
| **Genome skimming recovery** | **87 loci, 23.9 kb CDS** | <10 loci | <10 loci |
| **Low-depth sensitivity** | **Highest** | Lower | Lower |
| **Paralog detection** | **More paralogs** | Fewer | Fewer |
| **Species tree accuracy** | All genera/tribes/families monophyletic | 1 tribe polyphyletic | 2 tribes polyphyletic |
| **Low-support nodes (LPP <0.9)** | **Fewer** | More | More |

Key insight: CAPTUS is slightly slower than HybPiper-DIAMOND but recovers substantially more data across all data types. The advantage is most dramatic for low-depth and genome skimming samples, where HybPiper recovers almost nothing. The extra loci CAPTUS recovers are not spurious — species trees from CAPTUS data have better monophyly and higher support.

---

## Empirical results: Cucurbitales

Dataset: 342 samples total — 115 target capture + 7 high-depth WGS + 240 RNA-seq (from NCBI SRA) + 48 genome skimming. All 110 currently accepted genera of Cucurbitales represented.

**Nuclear species trees** (ASTRAL-PRO on ~353 nuclear genes + 5,435 RNA-derived clusters):
- All families monophyletic, all Cucurbitaceae tribes monophyletic
- Holoparasitic Apodanthaceae placed in Malpighiales (not Cucurbitales) — nuclear consensus
- Extensive ILS and hybridization detected: quartet frequency analyses reveal that conflicting topologies among major clades are consistent with ILS-generated gene tree discordance
- Concatenation and coalescent trees: same families/tribes, some topological differences at conflicting nodes

**Mitochondrial results:**
- 16 mitochondrial genes support Apodanthaceae in Malpighiales; 6 support Cucurbitales
- Evidence of ancient host-parasite relationship: "host DNA" signals in Apodanthaceae link to Malpighiales and Fabales
- Suggests prior Cucurbitales placement might reflect ancestral host-parasite association, not phylogenetic position

---

## Paralog filtering

Two strategies, both sequence-similarity based (faster than phylogeny-based methods like OrthoFinder):

1. **Naive**: keep only best hit (_00) per sample
2. **Informed** (recommended): leverages multi-sequence reference targets (e.g., Angiosperms353). Detects when a minority of samples have a paralog matching a different reference sequence than the majority, re-ranks paralogs for consistency, and removes outliers (>4.0 SD below mean pairwise identity).

CAPTUS also outputs unfiltered alignments with all paralogs for use with ASTRAL-PRO, which can handle multi-copy genes directly without paralog pruning.

---

## Novel marker discovery

Unused contigs (those with no hit to reference targets) are clustered across samples with MMseqs2. Clusters meeting user-defined thresholds (minimum length, minimum samples, maximum copies) become new reference targets for extraction. This recovers phylogenomic signal from data that would otherwise be discarded.

---

## Contamination handling

- GC content filter: default max 60% removes bacterial contamination from eukaryotic assemblies
- Custom reference-based decontamination: demonstrated with Lemurosicyos variegata, where a Cucurbitaceae-specific reference removed contaminant sequences from another plant family

---

## ASTRAL integration

CAPTUS directly produces:
- Gene alignments ready for IQ-TREE
- ASTRAL-PRO mapping file (`captus_assembly_align.astral-pro.tsv`) for paralog-to-sample name resolution
- Both single-copy (filtered) and multi-copy (unfiltered) alignments

The Cucurbitales study used ASTRAL-PRO v1.15.1.3 with 16 placement/subsampling rounds and 75% taxon subsampling proportion.

---

## Relevance to ASTER

CAPTUS is the most comprehensive upstream pipeline for mixed phylogenomic data types feeding into ASTRAL. Its strengths:

1. **Mixed data types**: target capture + genome skimming + RNA-seq + WGS in one analysis
2. **ASTRAL-PRO native**: produces mapping file, handles multi-copy genes
3. **Genome skimming recovery**: dramatically better than HybPiper — enables nuclear gene recovery from ultra-low coverage data
4. **BUSCO integration**: any BUSCO lineage dataset usable as reference targets
5. **Novel marker discovery**: finds new phylogenomic markers beyond known reference sets
