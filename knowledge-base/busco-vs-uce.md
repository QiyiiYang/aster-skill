# BUSCO vs UCE: Methods and Taxonomic Coverage

Comparison of two widely used approaches for obtaining orthologous gene sets in phylogenomics.

---

## BUSCO (Benchmarking Universal Single-Copy Orthologs)

### What it is

BUSCO is a **software tool + curated gene database** for assessing genome, transcriptome, or gene set completeness. It searches input sequences against lineage-specific sets of near-universal single-copy orthologs from OrthoDB, classifying each gene as complete (single-copy or duplicated), fragmented, or missing.

**Current version:** BUSCO v6 (ODB12 datasets, 2025). Three analysis modes: `genome`, `protein`, `transcriptome`.

**Key reference:** Tegenfeldt et al. 2025, *Nucleic Acids Research*; Manni et al. 2021, *MBE*.

### Taxonomic coverage (ODB10 eukaryote datasets)

BUSCO provides a hierarchical lineage system — choose the most specific clade for your organism:

| Level | Dataset | # BUSCOs | Examples of deeper datasets |
|-------|---------|:---:|------|
| **Domain** | eukaryota_odb10 | 255 | All eukaryotes |
| **Kingdom** | metazoa_odb10 | 954 | All animals |
| | fungi_odb10 | 758 | All fungi |
| | viridiplantae_odb10 | 425 | Green plants |
| **Phylum** | arthropoda_odb10 | 1,013 | Arthropods |
| | nematoda_odb10 | 3,131 | Nematodes |
| | mollusca_odb10 | 5,295 | Mollusks |
| | chordata (via vertebrata) | — | Chordates |
| **Subphylum/Class** | vertebrata_odb10 | 3,354 | All vertebrates |
| | insecta_odb10 | 1,367 | All insects |
| | arachnida_odb10 | 2,934 | Spiders, mites, scorpions |
| | embryophyta_odb10 | 1,614 | Land plants |
| | ascomycota_odb10 | 1,706 | Sac fungi |
| | basidiomycota_odb10 | 1,764 | Club fungi |
| **Order** | lepidoptera_odb10 | 5,286 | Butterflies/moths |
| | hymenoptera_odb10 | 5,991 | Ants, bees, wasps |
| | diptera_odb10 | 3,285 | True flies |
| | hemiptera_odb10 | 2,510 | True bugs |
| | aves_odb10 | 8,338 | Birds |
| | mammalia_odb10 | 9,226 | Mammals |
| | carnivora_odb10 | 14,502 | Carnivores |
| | cetartiodactyla_odb10 | 13,335 | Even-toed ungulates + whales |
| | liliopsida_odb10 | 3,236 | Monocots |
| | eudicots_odb10 | 2,326 | Eudicots |
| **Family-level** | fabales_odb10 | 5,366 | Legumes |
| | brassicales_odb10 | 4,596 | Mustards, cabbages |
| | passeriformes_odb10 | — | Perching birds |
| | primates_odb10 | — | Primates |
| | mucorales_odb10 | 2,449 | Pin molds |

ODB12 update (2025): eukaryote datasets expanded from 67→109, with more balanced sampling (≤5 species/genus, ≤100/family).

### Groups that use BUSCO most

1. **Vertebrates** — richest dataset coverage (aves: 8,338 markers; mammalia: 9,226). Most genome papers in vertebrates report BUSCO.
2. **Arthropods** — insects have deep hierarchical coverage from arthropoda→insecta→order-level. arachnida: 2,934.
3. **Plants** — embryophyta→eudicots/liliopsida→order-level. Standard in plant genome papers.
4. **Fungi** — fungi→ascomycota/basidiomycota→order-level. Increasingly standard.
5. **Nematodes** — large dataset (3,131) reflecting C. elegans research tradition.
6. **Bacteria/Archaea** — ODB12 expanded to 334 bacterial + 36 archaeal datasets. Growing rapidly.

### Primary use cases

| Use Case | Mode | Description |
|----------|------|-------------|
| Genome assembly QC | `genome` | Standard: % complete single-copy, duplicated, fragmented, missing |
| Gene annotation QC | `protein` | Validate predicted gene sets |
| Transcriptome QC | `transcriptome` | Assess assembly completeness |
| **Phylogenomic marker mining** | `genome` | Extract BUSCO genes as ortholog set → MAFFT → IQ-TREE → ASTRAL |
| Gene predictor training | `genome` | BUSCO completeness guides Augustus training |

### Phylogenomics with BUSCO

Newer workflow (Tegenfeldt et al. 2025, BMC Biology): BUSCO genes can be directly used for species tree inference. A 2025 study on 11,098 genomes (plants, fungi, animals) found BUSCO concatenated and coalescent trees have comparable accuracy, with high-rate sites producing best results.

---

## UCEs (Ultraconserved Elements)

### What they are

UCEs are genomic loci with **exceptionally high sequence identity** across divergent taxa (≥97% identity over ≥100 bp across placental mammal orders). Originally discovered in 2004 by comparing human-mouse-rat genomes. The **core** UCE region (100–150 bp) is nearly invariant; **flanking** regions (400–1,200 bp) accumulate variation usable for phylogenomic inference.

**Key references:** Faircloth et al. 2012 (*Syst Biol*), Bejerano et al. 2004 (*Science*).

### How they work

1. Probes/baits designed against core UCE regions
2. Target capture (Hyb-Seq): probes hybridize to core, capture flanking regions
3. Illumina sequencing → phyluce pipeline for assembly
4. MAFFT alignment → IQ-TREE gene trees → ASTRAL species tree

### Groups that use UCEs most

| Taxon | # UCE datasets | Dominant probe sets | Key references |
|-------|:---:|------|------|
| **Birds** | ★★★★★ | Tetrapods 2.5K/5K, Vertebrate | McCormack et al. 2012; Smith et al. 2014 |
| **Ray-finned fish** | ★★★★★ | Fish 0.5K, Tetrapods | Faircloth et al. 2013; Alfaro et al. 2018 |
| **Mammals** | ★★★★ | Tetrapods, Mammal-specific | Esselstyn et al. 2017 |
| **Reptiles/Squamates** | ★★★★ | Tetrapods, Vertebrate | Ruane & Austin 2017 |
| **Amphibians** | ★★★ | Tetrapods, AHE (alternative) | Hime et al. 2021 |
| **Hymenoptera** (ants, bees, wasps) | ★★★★★ | Hym 1.5Kv1, 2.5Kv2 | Branstetter et al. 2017; Faircloth et al. 2015 |
| **Coleoptera** (beetles) | ★★★★ | Coleoptera 1.1Kv1 | Baca et al. 2017 |
| **Diptera** (flies) | ★★★ | Diptera 2.7Kv1 | Faircloth 2017 |
| **Hemiptera** (true bugs) | ★★★ | Hemiptera 2.7Kv1 | Kieran et al. 2018 |
| **Lepidoptera** (butterflies/moths) | ★★ | BUTTERFLY2.0 (AHE, 13 loci) | Kawahara et al. 2018 |
| **Arachnida** (spiders, mites) | ★★★ | Arachnida 1.1Kv1, Spider 2Kv1 | Starrett et al. 2017; Kulkarni et al. 2020 |
| **Orthoptera** (grasshoppers) | ★ (new) | Orthoptera-UCEbaitset-v1 | Jasso-Martínez et al. 2025 |
| **Anthozoa** (corals) | ★★ | Anthozoa 1.7Kv1 | Quattrini et al. 2017 |
| **Onychophora** (velvet worms) | ★ | Onychophora-specific | Sato et al. 2024 |

### UCE publication trend

UCE-based phylogenomics publications have grown from ~2/year (2012–2014) to ~25/year (2024–2025), spanning insects, fishes, birds, mammals, and extending to museum specimens.

---

## BUSCO vs UCE: Comparison

| Aspect | BUSCO | UCEs |
|--------|-------|------|
| **Primary purpose** | Genome/assembly QC | Phylogenomic marker system |
| **Origin** | OrthoDB orthology database (EZlab, UniGe) | Comparative genomics (Bejerano, Faircloth labs) |
| **Target regions** | Coding genes (protein-coding) | Non-coding conserved elements + flanking regions |
| **How loci identified** | Orthology from OrthoDB | Sequence identity across divergent genomes |
| **Phylogenomic use** | Extract BUSCO genes → phylogeny (secondary use) | Primary purpose: target capture → phylogeny |
| **Taxonomic coverage** | Broader: all domains of life | Narrower: mostly metazoans (vertebrates + arthropods) |
| **Best for deep phylogeny** | ✅ Yes (protein-coding, slow evolution) | ✅ Yes (core UCE extremely conserved) |
| **Best for shallow phylogeny** | ⚠️ Limited (highly conserved) | ✅ Yes (flanking regions provide variation) |
| **Best for population genetics** | ❌ No | ✅ Yes (SnpUCE approach) |
| **Input type** | Genome assembly / gene set / transcriptome | Raw reads (Illumina target capture) |
| **Cost per sample** | Low (in silico from assembly) | Medium (wet-lab enrichment) |

---

## Which taxon uses which?

| Quest | Go BUSCO if... | Go UCEs if... |
|-------|---------------|---------------|
| **Plants** | ✅ BUSCO standard (embryophyta/eudicots); Angiosperms353 for phylogenomics | ❌ UCEs rarely used in plants |
| **Birds** | ✅ BUSCO aves (8,338 markers) | ✅ UCE Tetrapods 5K dominate bird phylogenomics |
| **Fish** | ✅ BUSCO actinopterygii (3,640 markers) | ✅ UCE Fish 0.5K + Tetrapods |
| **Mammals** | ✅ BUSCO mammalia (9,226 markers) | ✅ UCE Tetrapods + mammal AHE |
| **Insects** | ✅ BUSCO insecta + order-level | ✅ UCE-specific sets for Hymenoptera, Coleoptera |
| **Spiders/Mites** | ✅ BUSCO arachnida (2,934) | ✅ UCE Arachnida 1.1K + Spider 2K |
| **Fungi** | ✅ BUSCO fungi/ascomycota/basidiomycota | ❌ UCEs not established |
| **Bacteria/Archaea** | ✅ BUSCO with ODB12 (334+36 datasets) | ❌ UCEs not applicable |
| **Corals/Cnidarians** | ✅ BUSCO metazoa | ✅ UCE Anthozoa 1.7Kv1 |
| **Nematodes** | ✅ BUSCO nematoda (3,131) | ❌ UCEs not established |

### Summary: dominant usage

- **BUSCO dominant**: plants, fungi, bacteria, archaea, nematodes, protists — taxa where UCE probes don't exist or are poorly developed
- **UCE dominant**: vertebrates (birds, fish, mammals, reptiles) and arthropods (insects, spiders) — taxa with mature probe sets and large-scale phylogenomic projects
- **Both used**: insects (BUSCO for QC, UCE for phylogenomics), vertebrates (same pattern)

---

## Relevance to ASTER

Both BUSCO and UCE pipelines produce orthologous gene tree sets that feed into the ASTER two-step route:
- BUSCO: genome → BUSCO gene extraction → MAFFT → IQ-TREE → **ASTRAL**
- UCEs: target capture reads → phyluce assembly → MAFFT → IQ-TREE → **ASTRAL**

For ASTRAL-Pro3: multi-copy BUSCO genes (paralogs, especially in plants) can be handled.

For WASTER/CASTER: BUSCO and UCE are not directly relevant — these require whole-genome data rather than preselected loci.

---

*Compiled 2026-07-10 from BUSCO documentation (busco.ezlab.org), UCE documentation (ultraconserved.org), and published literature.*
