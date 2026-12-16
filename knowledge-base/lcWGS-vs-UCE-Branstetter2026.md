# lcWGS vs Target Enrichment — Branstetter et al. 2026

**Reference:** Branstetter MG, Freitas FV, Benavides Silva LR, Bossert S, Danforth BN, Murray EA. 2026. Low-Coverage Genome Sequencing Outperforms Target Enrichment Phylogenomics. *bioRxiv* doi:10.64898/2026.06.05.730492 (preprint, June 9 2026).

---

## What this paper does

Head-to-head comparison of **low-coverage WGS (lcWGS)** vs **UCE target enrichment** using the **same Illumina libraries** from 97 bee specimens (Hymenoptera: Apoidea), collected 1934–2021. lcWGS was ~45M PE reads/sample (moderate coverage), processed with standard UCE pipelines (phyluce).

---

## Key results

### UCE recovery (lcWGS vs target enrichment)

| Metric | lcWGS | UCE enrichment | p-value |
|--------|:---:|:---:|:---:|
| **UCE loci recovered** | **2,355** | 2,170 | <0.001 |
| **UCE alignment length** | **Longer** | Shorter | significant |
| **UCE contigs > 1kb** | **More** | Fewer | significant |

- lcWGS advantage is **largest in oldest/most degraded specimens** — target enrichment loses more loci with age
- lcWGS consistently recovers more UCE loci, longer loci, and more long contigs across all age categories

### Gene tree quality

| Metric | lcWGS | UCE enrichment |
|--------|:---:|:---:|
| Mean ultrafast bootstrap (UFB) | **Higher** | Lower |
| Quartet similarity (quartet similarity) | **Higher** | Lower |
| Phylogenetic concordance (gCF) | Comparable | Comparable |

### Non-target marker recovery (major advantage for lcWGS)

| Marker type | lcWGS | UCE enrichment | Fold difference |
|-------------|:---:|:---:|:---:|
| **BUSCO hymenoptera_odb10** | **3,538** | 155 | **23×** |
| **Mitochondrial genes** | **13** | 8 | 1.6× |
| **Apoidea 20Kv1 UCEs** (in silico extraction) | **12,473** | 5,014 | **2.5×** |

BUSCO and expanded UCE recovery is dramatically better with lcWGS because these loci were not physically enriched in the UCE library preparation.

---

## Specimen age effects

- Both methods show declining recovery with specimen age
- **lcWGS degrades more slowly** with age — it is more resilient to DNA fragmentation
- The gap between lcWGS and UCE enrichment **widens** for older specimens (>10 years, especially >30 years)
- For BUSCO genes, lcWGS even shows a **positive correlation** with collection year in the oldest category

---

## Practical implications

1. **lcWGS is viable and often superior** for museum specimen phylogenomics, even with standard UCE pipelines
2. **No need for specialized probe sets** — any bioinformatically extractable marker class (BUSCO, UCEs, mtDNA, custom probes) can be recovered from the same sequencing data
3. **Data reuse**: lcWGS data can be reanalyzed with new probe sets (e.g., Apoidea 20Kv1) without new sequencing
4. **Cost trade-off**: lcWGS requires 2-3× more sequencing per sample but eliminates probe synthesis costs and labor-intensive enrichment steps

---

## Relevance to ASTER / CAPTUS

This paper directly validates the approach we're testing with CAPTUS:

1. **lcWGS data can effectively recover UCE loci** — CAPTUS's MEGAHIT assembler + BLAT-based UCE extraction should work well for this
2. **CAPTUS has built-in BUSCO extraction** — could recover both UCE and BUSCO markers from the same lcWGS assemblies
3. **ASTRAL species tree quality**: the paper shows lcWGS-derived gene trees have higher bootstrap support and better quartet concordance → better ASTRAL species trees
4. **Cost-effectiveness**: for labs with access to sequencing but limited probe synthesis capabilities, lcWGS + CAPTUS + ASTRAL represents a streamlined end-to-end pipeline

**Suggested testing**: run CAPTUS on lcWGS data from this paper's SRA (if available) and compare UCE recovery to the paper's phyluce-based results.
