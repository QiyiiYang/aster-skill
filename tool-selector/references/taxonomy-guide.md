# Taxonomy Compatibility Guide

Apply the [global user-confirmation rule](../../references/analysis-confirmation.md).
Taxon-name heuristics and file-derived metadata are candidates to confirm, not
permission to supply the user's biological facts or processing choices.

Determines whether ASTER's coalescent framework is valid for the user's taxon. Load after Q1 (taxon) and Q2 (ploidy). Output: compatible / not compatible / requires preprocessing. Does NOT recommend methods — method selection is handled by data-routes.md after all four questions are answered.

## Confirming the major group

Users often provide Latin names (genus, family, or species) without stating the major group. Before assessing compatibility, confirm which group the taxon belongs to. Use this quick reference and confirm with the user:

| Latin name pattern or taxon | Major group |
|--------------------------|-------------|
| Ends in `-aceae` | **Plants** (family, e.g. Fabaceae, Poaceae, Orchidaceae) |
| Ends in `-ales` | **Plants** (order, e.g. Fabales, Brassicales) |
| Ends in `-idae` | **Animals** (family, e.g. Felidae, Canidae, Hominidae) or **Plants** (subclass, e.g. Rosidae) — confirm |
| Ends in `-inae` | **Animals** (subfamily) or **Plants** (subtribe) — confirm |
| Ends in `-ini` | **Animals** (tribe, e.g. Hominini) |
| Ends in `-mycota` / `-mycetes` | **Fungi** (phylum/class, e.g. Ascomycota, Agaricomycetes) |
| Ends in `-virus` / `-viridae` | **Viruses** |
| Common plant genera: *Arabidopsis*, *Oryza*, *Zea*, *Solanum*, *Populus*, *Quercus*, *Pinus*, *Brassica*, *Glycine*, *Medicago*, *Nicotiana*, *Triticum*, *Hordeum*, *Gossypium*, *Citrus*, *Malus*, *Vitis*, *Theobroma*, *Coffea*, *Rosa*, *Fragaria*, *Eucalyptus*, *Helianthus*, *Lactuca*, *Daucus* | **Plants** |
| Common animal genera: *Drosophila*, *Homo*, *Mus*, *Rattus*, *Danio*, *Xenopus*, *Gallus*, *Canis*, *Felis*, *Bos*, *Sus*, *Pan*, *Macaca*, *Caenorhabditis*, *Apis*, *Bombyx*, *Anopheles*, *Aedes*, *Tribolium*, *Nasonia* | **Animals** |
| Common fungal genera: *Saccharomyces*, *Aspergillus*, *Penicillium*, *Fusarium*, *Neurospora*, *Candida*, *Schizosaccharomyces*, *Cryptococcus*, *Puccinia*, *Ustilago*, *Agaricus*, *Coprinus* | **Fungi** |

**Protocol**. If a Latin name is given without the major group, infer the group from the table and confirm before proceeding. **EN** Fabaceae is a plant family. Are you studying plants? **中文** Fabaceae 是豆科植物。请确认研究对象是否为植物？

## Animals

✅ **Compatible.** Sexual reproduction with Mendelian segregation. Standard diploid coalescent assumptions hold.

⚠️ Rapid radiations can cause severe ILS — multi-method cross-validation is essential.

---

## Plants with diploid and autopolyploid representation

✅ **Compatible.** Coalescent methods are valid. Notable: plants have frequent gene duplications — multi-copy gene families may need ASTRAL-Pro3 (see data-routes.md Route D). For an explicitly single-copy tree from sufficiently contiguous annotated genomes, use synteny-aware orthology inference to distinguish retained WGD paralogs from one-to-one orthologs before ASTRAL-IV/wASTRAL: SOI consumes OrthoFinder output, whereas WGDI can start directly from proteins plus GFF.

---

## Plants with allopolyploid representation

⚠️ **Requires preprocessing.** Allopolyploidization produces a phylogenetic network, not a bifurcating tree. The multispecies coalescent cannot represent this directly.

**Required before ASTER:**
1. Confirm that existing haplotype/subgenome-resolved inputs and documented assignments are available. Their assembly/phasing is outside this skill's scope; do not recommend an assembler or generate an upstream assembly workflow.
2. Represent the already identified subgenomes as distinct pseudo-species; if assignments are unavailable, report this route's unmet prerequisite.
3. Each subgenome analyzed independently with standard coalescent methods
4. Compare subgenome trees; use network methods (PhyloNet, SNaQ) for species-level history

If haplotype resolution is infeasible, ASTRAL-Pro3 is a fallback — handles paralogy but does not model the network structure.

---

## Fungi

⚠️ **Conditionally compatible.** Coalescent methods are generally valid for sexually reproducing fungi. Caveats:
- Dikaryotic phase, parasexuality, and HGT in some groups may violate coalescent assumptions
- Multi-copy gene families are common
- If HGT is suspected, cross-check results carefully
- Fruiting-body DNA may contain two haploid nuclei. Before orthology inference, inspect k-mers, read-depth modes, BUSCO duplication, and HiFi assembly phase outputs; do not mix primary and alternate haplotypes across samples without a stated biological representation.

---

## Bacteria, viruses and archaea

❌ **Not compatible.** The multispecies coalescent assumes sexual reproduction with Mendelian segregation. For organisms with predominantly clonal or HGT-driven evolution, the coalescent assumptions do not hold. ASTER's methodology is not designed for these scenarios. Stop here — do not recommend alternative tools.
