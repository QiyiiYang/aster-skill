# Target Gene Probe Sets for Phylogenomics

Compiled inventory of target capture probe sets used in Hyb-Seq phylogenomics, grouped by taxonomic scope. Each entry includes the probe set name, target count, taxonomic scope, and key reference.

Selection policy: these are candidates for discussion. The user must explicitly
specify the set for a concrete analysis; never automatically select, substitute,
expand or combine sets. Noncoding UCE uses the GeneMiner2 uce route described in
tool-selector/references/data-routes.md, rather than the current CAPTUS -n coding entry.

---

## Plants

### Universal

| Probe Set | Targets | Scope | Reference |
|-----------|---------|-------|-----------|
| **Angiosperms353** | 353 nuclear genes | All flowering plants | Johnson et al. 2019, *Syst Biol* |
| **MSC (mostly single-copy)** | Variable | MarkerMiner pipeline: identifies low-copy orthologs from transcriptomes | De Smet et al. 2013; Chamala et al. 2015 |

### Family / Clade-Specific

| Probe Set | Targets | Scope | Key Feature | Reference |
|-----------|---------|-------|-------------|-----------|
| **Urticaceae542** | 542 loci | Urticaceae family | Combines Angiosperms353 + lineage-specific (Urti-MarkerMiner). Better shallow resolution from custom loci, better deep resolution from Angiosperms353 | Chien & Tseng 2026, *Sci Rep* |
| **Clusioids626** | 626 orthologs | Clusioid clade (Malpighiales, ~2.2K spp) | Angiosperms353 + 273 clusioid-specific. ~600 recovered per sample. 50.4% reads on-target | Villa-Machío et al. 2026, *openRxiv* |
| **Erica target set** | ~300 genes | Erica (Ericaceae), rapid radiation | Optimized for informativeness in shallow nodes. QIRP positively correlated with intron content. Better intron recovery when introns included in targets | Musker et al. 2025, *PhytoKeys* |
| **Compositae probe set** | — | Compositae (Asteraceae) | One of the earliest lineage-specific plant probe sets | — |
| **Annonaceae probe set** | — | Annonaceae | Early adopter of Hyb-Seq in plants | — |

### Pipeline Tools

| Tool | Purpose | Reference |
|------|---------|-----------|
| **MarkerMiner** | Identify low-copy orthologous nuclear loci from transcriptomes for probe design | Chamala et al. 2015 |
| **LoCoLotive** | Custom probe set design from genomic/transcriptomic resources | — |
| **TargetVet** | Evaluate and optimize target sets for informativeness | Musker et al. 2025 |
| **GeneMiner2** | Recover target genes from genome skimming data, no reference needed | Yu et al. 2026, *Mol Ecol Resour* |
| **HybPiper** | Assemble target capture data | Johnson et al. 2016 |
| **Read2Tree** | Reference-free gene recovery from raw reads | — |

---

## Vertebrates

### Ultraconserved Elements (UCEs) — ultraconserved.org / Arbor Biosciences

| Probe Set | Targets | Scope | Reference |
|-----------|---------|-------|-----------|
| **Tetrapods 2.5Kv1** | 2,500 UCEs | All tetrapods (amphibians, reptiles, birds, mammals) | Faircloth 2017, *MEE* |
| **Tetrapods 5Kv1** | 5,000 UCEs | Expanded tetrapod set | ultraconserved.org |
| **Ray-finned Fish 0.5Kv1** | 500 UCEs | Actinopterygians. Enriches 300–400 loci | Faircloth et al. 2013, *PLoS ONE* |
| **Universal Metazoan UCE** | — | All metazoans. Designed to "democratize" UCE phylogenomics across animal phyla | PMC12571155, 2024 |

### Anchored Hybrid Enrichment (AHE)

| Probe Set | Targets | Scope | Reference |
|-----------|---------|-------|-----------|
| **Vertebrate AHE** | 512 loci | All vertebrates (5 lineages: human, squamate, bird, amphibian, teleost). Targets coding regions flanked by less conserved regions | Lemmon et al. 2012 |
| **Amphibian AHE** | 366 orthologs (subset of 512) | All extant amphibians. Probes from representatives of all 3 orders | Hime et al. 2021, *Syst Biol* |

### Class-Specific

| Probe Set | Targets | Scope | Reference |
|-----------|---------|-------|-----------|
| **FrogCap** | — | Pelophylax water frogs. Identifies polyploidy and ancestral contribution | bioRxiv 2025 |

---

## Invertebrates

### UCEs — ultraconserved.org / Arbor Biosciences

| Probe Set | Baits | Targets | Scope | Reference |
|-----------|-------|---------|-------|-----------|
| **Arachnida 1.1Kv1** | 14,799 | 1,120 UCEs | Spiders, mites, scorpions, harvestmen | Faircloth 2017; Starrett et al. 2017 |
| **Spider 2Kv1** | 15,015 | >2,000 UCEs | Spiders (Araneae) | Kulkarni et al. 2020, *Mol Ecol Resour* |
| **Coleoptera 1.1Kv1** | 13,674 | 1,172 UCEs | Beetles | Faircloth 2017; Baca et al. 2017 |
| **Diptera 2.7Kv1** | 31,328 | 2,711 UCEs | True flies | Faircloth 2017 |
| **Hemiptera 2.7Kv1** | 40,207 | 2,731 UCEs | True bugs | Faircloth 2017; Kieran et al. 2018 |
| **Hymenoptera 1.5Kv1** | 2,749 | 1,510 UCEs | Ants, bees, wasps (original) | Faircloth et al. 2015 |
| **Hymenoptera 2.5Kv2** | 31,829 | 2,590 UCEs | Ants, bees, wasps (expanded) | Branstetter et al. 2017 |
| **Orthoptera-UCEbaitset-v1** | 15,651 × 120 bp | 1,361 UCEs | Grasshoppers, crickets. First Orthoptera-specific UCE set | 2025, *Mol Phylogenet Evol* |
| **Acari UCE** | — | — | Mites | Van Dam et al. 2019, *Mol Ecol Resour* |
| **Onychophora UCE** | — | — | Velvet worms | Sato et al. 2024, *Mol Phylogenet Evol* |

### Non-Arthropod Invertebrates

| Probe Set | Targets | Scope | Reference |
|-----------|---------|-------|-----------|
| **Anthozoa 1.7Kv1** | 720 UCEs + 1,071 exons | Corals (Anthozoa) | Quattrini et al. 2017 |

### Lepidoptera / Butterflies

| Probe Set | Targets | Scope | Reference |
|-----------|---------|-------|-----------|
| **BUTTERFLY2.0** | 13 loci, up to 10,898 bp | All butterflies (Papilionoidea). Anchored hybrid enrichment. Works on decades-old museum specimens | Kawahara et al. 2018, *Mol Phylogenet Evol* |

---

## Fungi

| Probe Set | Targets | Scope | Reference |
|-----------|---------|-------|-----------|
| **UnfATE** | — | Filamentous Ascomycetes (Pezizomycotina). Phylogeny + multilocus barcoding | Ametrano et al. 2025 |

---

## Design Principles

1. **Universal vs lineage-specific trade-off**: Universal probes (Angiosperms353, UCEs) enable cross-study data integration but may lack resolution at shallow scales. Lineage-specific probes (Urticaceae542, Clusioids626) recover more informative sites for recent divergences.

2. **Hybrid strategy (recommended)**: Combine universal probes (backbone) + lineage-specific probes (shallow resolution). Demonstrated by Urticaceae542 and Clusioids626.

3. **Target selection criteria**: Low copy number, orthology status, phylogenetic informativeness (measured by QIRP or parsimony-informative sites), intron content (higher = more informative).

4. **Bioinformatics pipelines**: phyluce (UCEs), HybPiper (plants), recoverSeqs (PAFTOL/Kew), GeneMiner2 (genome skimming, reference-free).

---

## Relevance to ASTER

All target capture data ultimately feed into the two-step (gene tree summary) route of the ASTER pipeline:
- Align captured loci (MAFFT)
- Infer gene trees (IQ-TREE/RAxML)
- Summarize with ASTRAL-IV/wASTRAL/ASTRAL-Pro3
- Multi-copy gene families (common in plants) → ASTRAL-Pro3

The choice of probe set determines data quality and informativeness but does not affect the downstream ASTER workflow — any gene tree set can be fed into ASTRAL.

---

*Compiled 2026-07-10 from published literature and online resources.*
