# Phylogenomic Database Lookup — Taxon → Available Resources

Quick-reference table: given a user's taxon of interest, which BUSCO lineage datasets and target capture probe sets are available.

Format: each entry lists the most specific available resource. Deeper (more specific) dataset = more accurate BUSCO scores, but requires your taxon to be within that clade.

---

## Eukaryota, top level

| Resource | Type | Name | Size | Notes |
|----------|------|------|:---:|-------|
| BUSCO | lineage | `eukaryota_odb10` | 255 | Most general. Use only if nothing more specific exists. |

---

## Metazoa

| Resource | Type | Name | Size | Notes |
|----------|------|------|:---:|-------|
| BUSCO | lineage | `metazoa_odb10` | 954 | All animals. Use if below phylum-level sets don't fit. |
| BUSCO | lineage | `nematoda_odb10` | 3,131 | Roundworms |
| BUSCO | lineage | `mollusca_odb10` | 5,295 | Snails, clams, squid |

### Vertebrates

| Resource | Type | Name | Size | Coverage |
|----------|------|------|:---:|-------|
| BUSCO | lineage | `vertebrata_odb10` | 3,354 | All vertebrates |
| BUSCO | lineage | `actinopterygii_odb10` | 3,640 | Ray-finned fish |
| BUSCO | lineage | `cyprinodontiformes_odb10` | 15,213 | Killifish & allies |
| BUSCO | lineage | `tetrapoda_odb10` | — | All tetrapods |
| BUSCO | lineage | `mammalia_odb10` | 9,226 | Mammals |
| BUSCO | lineage | `eutheria_odb10` | 11,366 | Placental mammals |
| BUSCO | lineage | `euarchontoglires_odb10` | 12,692 | Primates + rodents + rabbits |
| BUSCO | lineage | `primates_odb10` | — | Primates |
| BUSCO | lineage | `glires_odb10` | 13,798 | Rodents + rabbits |
| BUSCO | lineage | `laurasiatheria_odb10` | 12,234 | Carnivores + ungulates + bats |
| BUSCO | lineage | `carnivora_odb10` | 14,502 | Carnivores |
| BUSCO | lineage | `cetartiodactyla_odb10` | 13,335 | Whales + even-toed ungulates |
| BUSCO | lineage | `sauropsida_odb10` | — | Reptiles + birds |
| BUSCO | lineage | `aves_odb10` | 8,338 | Birds |
| BUSCO | lineage | `passeriformes_odb10` | — | Perching birds (over half of all birds) |

| Probe Set | Type | Name | Targets | Notes |
|-----------|------|------|:---:|-------|
| UCE | capture | Tetrapods 2.5Kv1 | 2,500 UCEs | All tetrapods (Arbor Biosciences) |
| UCE | capture | Tetrapods 5Kv1 | 5,000 UCEs | Expanded tetrapod set |
| UCE | capture | Fish 0.5Kv1 | 500 UCEs | Ray-finned fish (captures 300–400) |
| AHE | capture | Vertebrate AHE | 512 loci | All vertebrates, coding regions |
| AHE | capture | Amphibian AHE | 366 loci | All 3 amphibian orders |
| AHE | capture | FrogCap | — | Water frogs (Pelophylax) |

**If user studies:** birds → use `aves_odb10` (BUSCO) + Tetrapods 5Kv1 (UCE)
**If user studies:** fish → use `actinopterygii_odb10` (BUSCO) + Fish 0.5Kv1 (UCE)
**If user studies:** mammals → use `mammalia_odb10` (BUSCO) + Tetrapods 5Kv1 (UCE)

### Arthropods

| Resource | Type | Name | Size | Coverage |
|----------|------|------|:---:|-------|
| BUSCO | lineage | `arthropoda_odb10` | 1,013 | All arthropods |
| BUSCO | lineage | `insecta_odb10` | 1,367 | All insects |
| BUSCO | lineage | `endopterygota_odb10` | 2,124 | Holometabolous insects |
| BUSCO | lineage | `lepidoptera_odb10` | 5,286 | Butterflies & moths |
| BUSCO | lineage | `hymenoptera_odb10` | 5,991 | Ants, bees, wasps |
| BUSCO | lineage | `diptera_odb10` | 3,285 | True flies |
| BUSCO | lineage | `hemiptera_odb10` | 2,510 | True bugs |
| BUSCO | lineage | `coleoptera_odb10` | — | Beetles (may exist in ODB12) |
| BUSCO | lineage | `arachnida_odb10` | 2,934 | Spiders, mites, scorpions |

| Probe Set | Type | Name | Baits | Targets | Notes |
|-----------|------|------|:---:|:---:|-------|
| UCE | capture | Hymenoptera 2.5Kv2 | 31,829 | 2,590 UCEs | Ants, bees, wasps |
| UCE | capture | Hymenoptera 1.5Kv1 | 2,749 | 1,510 UCEs | Original Hym set |
| UCE | capture | Coleoptera 1.1Kv1 | 13,674 | 1,172 UCEs | Beetles |
| UCE | capture | Diptera 2.7Kv1 | 31,328 | 2,711 UCEs | True flies |
| UCE | capture | Hemiptera 2.7Kv1 | 40,207 | 2,731 UCEs | True bugs |
| UCE | capture | Lepidoptera (via BUTTERFLY2.0) | — | 13 loci | Butterflies (AHE method, 10,898 bp) |
| UCE | capture | Orthoptera-UCEbaitset-v1 | 15,651 | 1,361 UCEs | Grasshoppers & crickets (2025) |
| UCE | capture | Arachnida 1.1Kv1 | 14,799 | 1,120 UCEs | All arachnids |
| UCE | capture | Spider 2Kv1 | 15,015 | >2,000 UCEs | Spiders (Araneae) only |
| UCE | capture | Acari UCE | — | — | Mites |

**If user studies:** bees/ants → `hymenoptera_odb10` + Hymenoptera 2.5Kv2 UCE
**If user studies:** beetles → `coleoptera_odb10`/`endopterygota_odb10` + Coleoptera 1.1Kv1 UCE
**If user studies:** butterflies → `lepidoptera_odb10` + BUTTERFLY2.0 AHE (13 loci, limited)
**If user studies:** spiders → `arachnida_odb10` + Spider 2Kv1 or Arachnida 1.1Kv1 UCE

### Other Invertebrates

| Resource | Type | Name | Size | Notes |
|----------|------|------|:---:|-------|
| BUSCO | lineage | `mollusca_odb10` | 5,295 | Snails, clams, squid |
| BUSCO | lineage | `nematoda_odb10` | 3,131 | Roundworms |
| Probe | capture | Anthozoa 1.7Kv1 | 720 UCEs + 1,071 exons | Corals |
| Probe | capture | Onychophora UCE | — | Velvet worms |
| Probe | capture | Universal Metazoan UCE | — | All metazoans (2024) |

---

## Fungi

| Resource | Type | Name | Size | Coverage |
|----------|------|------|:---:|-------|
| BUSCO | lineage | `fungi_odb10` | 758 | All fungi |
| BUSCO | lineage | `ascomycota_odb10` | 1,706 | Sac fungi (most fungi) |
| BUSCO | lineage | `basidiomycota_odb10` | 1,764 | Club fungi (mushrooms) |
| BUSCO | lineage | `microsporidia_odb10` | 600 | Microsporidia |
| BUSCO | lineage | `mucoromycota_odb10` | 1,614 | Pin molds |
| BUSCO | lineage | `mucorales_odb10` | 2,449 | Mucorales order |
| BUSCO | lineage | `saccharomycetes_odb10` | — | Yeasts |
| BUSCO | lineage | `eurotiales_odb10` | 4,191 | Aspergillus & allies |
| BUSCO | lineage | `eurotiomycetes_odb10` | 3,546 | Eurotiomycetes class |
| BUSCO | lineage | `dothideomycetes_odb10` | 3,786 | Dothideomycetes |
| BUSCO | lineage | `leotiomycetes_odb10` | 3,234 | Leotiomycetes |
| BUSCO | lineage | `agaricales_odb10` | 3,870 | Gilled mushrooms |
| BUSCO | lineage | `agaricomycetes_odb10` | 2,898 | Mushroom-forming fungi |
| BUSCO | lineage | `boletales_odb10` | 4,878 | Boletes |
| BUSCO | lineage | `polyporales_odb10` | — | Polypores |
| BUSCO | lineage | `tremellomycetes_odb10` | — | Jelly fungi |
| BUSCO | lineage | `capnodiales_odb10` | 3,578 | Sooty molds |
| BUSCO | lineage | `chaetothyriales_odb10` | 6,265 | Black yeasts |
| BUSCO | lineage | `glomerellales_odb10` | 6,841 | Glomerella & allies |
| BUSCO | lineage | `helotiales_odb10` | 5,177 | Helotiales |
| BUSCO | lineage | `hypocreales_odb10` | 4,494 | Hypocreales (Fusarium, Trichoderma) |

| Probe Set | Type | Name | Notes |
|-----------|------|------|-------|
| Target capture | capture | UnfATE | Filamentous Ascomycetes (Pezizomycotina). Phylogeny + barcoding. |

**If user studies:** mushrooms → `agaricales_odb10`/`basidiomycota_odb10`
**If user studies:** molds (Aspergillus) → `eurotiales_odb10`
**If user studies:** Fusarium → `hypocreales_odb10`
**If user studies:** fungi generally → `fungi_odb10` → no UCE probe sets available; use genome skimming or RNA-seq

---

## Plants

| Resource | Type | Name | Size | Coverage |
|----------|------|------|:---:|-------|
| BUSCO | lineage | `viridiplantae_odb10` | 425 | Green plants (incl. algae) |
| BUSCO | lineage | `chlorophyta_odb10` | 1,519 | Green algae |
| BUSCO | lineage | `embryophyta_odb10` | 1,614 | Land plants |
| BUSCO | lineage | `liliopsida_odb10` | 3,236 | Monocots |
| BUSCO | lineage | `poales_odb10` | — | Grasses & allies |
| BUSCO | lineage | `eudicots_odb10` | 2,326 | Eudicots (most flowering plants) |
| BUSCO | lineage | `fabales_odb10` | 5,366 | Legumes (peas, beans) |
| BUSCO | lineage | `brassicales_odb10` | 4,596 | Mustards, cabbages |
| BUSCO | lineage | `solanales_odb10` | — | Tomatoes, potatoes |

| Probe Set | Type | Name | Targets | Notes |
|-----------|------|------|:---:|-------|
| Target capture | capture | **Angiosperms353** | 353 nuclear genes | Universal: ALL flowering plants. Most widely used plant probe set. |
| Target capture | capture | Urticaceae542 | 542 loci | Nettle family. Angiosperms353 + lineage-specific. |
| Target capture | capture | Clusioids626 | 626 orthologs | Clusioid clade (Malpighiales). Angiosperms353 + 273 custom. |
| Target capture | capture | Erica target set | ~300 genes | Erica (Ericaceae). Optimized for shallow rapid radiation. |
| Target capture | capture | Compositae probe set | — | Asteraceae (daisy family). |
| Target capture | capture | Annonaceae probe set | — | Custard apple family. |
| Pipeline | software | **GeneMiner2** | — | Reference-free gene recovery from genome skimming. |
| Pipeline | software | **HybPiper** | — | Standard plant target capture assembly pipeline. |
| Pipeline | software | MarkerMiner | — | Design custom probe sets from transcriptomes. |

**If user studies:** any flowering plant → Angiosperms353 (universal) + `embryophyta_odb10` or deeper BUSCO
**If user studies:** legumes → `fabales_odb10` + Angiosperms353
**If user studies:** grasses → `poales_odb10`/`liliopsida_odb10` + Angiosperms353
**If user studies:** specific family with probe set → use that probe set (better shallow resolution) + Angiosperms353 (backbone)

---

## Protists

| Resource | Type | Name | Size | Notes |
|----------|------|------|:---:|-------|
| BUSCO | lineage | `alveolata_odb10` | 171 | Ciliates, dinoflagellates, apicomplexans |
| BUSCO | lineage | `apicomplexa_odb10` | 446 | Malaria parasites & allies |
| BUSCO | lineage | `coccidia_odb10` | 502 | Coccidian parasites |
| BUSCO | lineage | `euglenozoa_odb10` | 130 | Euglenoids & kinetoplastids |
| BUSCO | lineage | `stramenopiles_odb10` | — | Diatoms, brown algae, oomycetes |
| BUSCO | lineage | `aconoidasida_odb10` | 1,135 | Plasmodium & allies |

---

## Bacteria

| Resource | Type | Name | Size | Notes |
|----------|------|------|:---:|-------|
| BUSCO | lineage | `bacteria_odb10` | 124 | All bacteria |
| BUSCO* | lineage | 334 ODB12 datasets | varies | Deep taxonomic coverage at class/order/family level |
| BUSCO | lineage | `firmicutes_odb10` | 218 | Bacillus, Lactobacillus |
| BUSCO | lineage | `proteobacteria` subsets | varies | Alpha, Beta, Gamma, Delta, Epsilon |
| BUSCO | lineage | `actinobacteria_phylum_odb10` | 356 | Streptomyces & allies |
| BUSCO | lineage | `cyanobacteria_odb10` | 773 | Cyanobacteria |

*Note: ASTER tools not suitable for bacteria. Listed for completeness.

---

## Archaea

| Resource | Type | Name | Size | Notes |
|----------|------|------|:---:|-------|
| BUSCO | lineage | `archaea_odb10` | 194 | All archaea |
| BUSCO* | lineage | 36 ODB12 datasets | varies | Expanded coverage |

*Note: ASTER tools not suitable for archaea.

---

## Quick Decision Flow

```
User's taxon?
├── Flowering plant → Angiosperms353 (universal) + embryophyta_odb10
│   ├── Specific family with probe set? → use that + Angiosperms353
│   └── No probe set → GeneMiner2 for genome skimming data
│
├── Vertebrate → BUSCO taxon-specific + Tetrapods UCE
│   ├── Bird → aves_odb10 + Tetrapods 5Kv1 UCE
│   ├── Fish → actinopterygii_odb10 + Fish 0.5Kv1 UCE
│   ├── Mammal → mammalia_odb10 + Tetrapods 5Kv1 UCE
│   └── Amphibian → vertebrata_odb10 + Amphibian AHE
│
├── Insect → BUSCO order-level + UCE (if probe set exists)
│   ├── Ant/bee/wasp → hymenoptera_odb10 + Hym 2.5Kv2 UCE
│   ├── Beetle → endopterygota_odb10 + Coleoptera 1.1Kv1 UCE
│   ├── Fly → diptera_odb10 + Diptera 2.7Kv1 UCE
│   ├── True bug → hemiptera_odb10 + Hemiptera 2.7Kv1 UCE
│   ├── Butterfly → lepidoptera_odb10 + BUTTERFLY2.0 (limited)
│   └── Grasshopper → arthropoda_odb10 + Orthoptera-UCEbaitset-v1
│
├── Arachnid → arachnida_odb10 + Arachnida 1.1Kv1 / Spider 2Kv1 UCE
│
├── Fungus → BUSCO fungi + subclass-level
│   └── No UCE probe sets; use genome skimming or RNA-seq
│
├── Coral/Cnidarian → metazoa_odb10 + Anthozoa 1.7Kv1 UCE
│
├── Nematode → nematoda_odb10
│
├── Mollusk → mollusca_odb10
│
└── Bacteria/Archaea → BUSCO bacteria/archaea subsets (ASTER not applicable)
```

---

*Compiled 2026-07-10. BUSCO lineage list from busco.ezlab.org ODB10; ODB12 expansion noted. UCE probe sets from ultraconserved.org + Arbor Biosciences. Plant probe sets from published literature.*
