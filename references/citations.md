# References

## Reference mapping and window recovery (L2-04)

- Former ANGSD random-base, likelihood and dependent distance routes are removed;
  their upstream sources and validation remain in historical development records.
- [samtools depth](https://www.htslib.org/doc/samtools-depth.html),
  [faidx](https://www.htslib.org/doc/samtools-faidx.html) and
  [bcftools](https://www.htslib.org/doc/bcftools.html): depth flag semantics,
  coordinate slices and all-site per-individual calling. Consensus application
  alone cannot establish callability of missing variant records.
- [bcftools multiallelic caller source](https://github.com/samtools/bcftools/blob/1.25/mcall.c):
  nonvariant REF calls omit FORMAT/GQ; for a single-sample record with ALT=.
  and GT=0/0, QUAL reports REF-call confidence. Only that narrow case may use
  REF QUAL with the confirmed confidence threshold; variant QUAL never replaces GQ.
- [Olofsson et al. 2019, DOI 10.1111/1755-0998.13016](https://doi.org/10.1111/1755-0998.13016):
  reference-based phylogenomics; reference and missingness sensitivity inform the
  workflow, rather than adopting study-specific thresholds or MAF selection.
- [Blom et al. 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11269930/) and
  [nf-phylo source](https://github.com/MozesBlom/nf-phylo): callable masks,
  reference-coordinate windows, window-tree and concatenation comparisons. Our
  implementation/configuration is independently tested, not a reproduced study.
- [IQ-TREE ascertainment correction](https://iqtree.github.io/doc/Substitution-Models#ascertainment-bias-correction):
  distinguish all-site matrices from SNP-only selection and additional MAF bias.

These sources establish design/interface rationale. Synthetic contracts and tiny
native-interface checks do not establish native full-chain or research-data acceptance.

## Transcriptome-based orthology workflow

**Messeder JVS et al. 2024.** A highly resolved nuclear phylogeny uncovers strong
phylogenetic conservatism and correlated evolution of fruit color and size in
*Solanum* L. *New Phytologist* 243:765–780.
[Methods and DOI](https://nph.onlinelibrary.wiley.com/doi/10.1111/nph.19849).
This is the method source for the RNA preparation stage order. The implemented
screening categories and conservative handling of unclassified proteins are
explicit engineering decisions; do not copy the article's ambiguous BLAST
filtering-direction sentence into automatic deletion rules.

Versioned tool-interface sources used during development:

- [TransDecoder 5.7.1 LongOrfs source](https://raw.githubusercontent.com/TransDecoder/TransDecoder/TransDecoder-v5.7.1/TransDecoder.LongOrfs)
- [TransDecoder 5.7.1 Predict source](https://raw.githubusercontent.com/TransDecoder/TransDecoder/TransDecoder-v5.7.1/TransDecoder.Predict)
- [Trinity execution guide](https://github.com/trinityrnaseq/trinityrnaseq/wiki/Running-Trinity)
- [BBDuk guide](https://bbmap.org/docs/guides/bbdukguide)
- [CD-HIT guide](https://github.com/weizhongli/cdhit/wiki/3.-User%27s-Guide)
- [BUSCO user guide](https://busco.ezlab.org/busco_userguide.html)

**Yang Y, Smith SA. 2014.** Orthology inference in nonmodel organisms using
transcriptomes and low-coverage genomes: improving accuracy and matrix occupancy
for phylogenomics. *Molecular Biology and Evolution* 31(11):3081–3092.
DOI: [10.1093/molbev/msu245](https://doi.org/10.1093/molbev/msu245).

The modular phylogenomic dataset-construction scripts are associated with this
method and later updates: https://bitbucket.org/yanglab/phylogenomic_dataset_construction/.
This records source attribution separately from the operational RNA README;
specific versions and compatibility still require verification before use.

## Species tree inference

**Kubatko L. 2026.** An evolving view of species tree inference. *Systematic Biology* 75(2):195–207. DOI: 10.1093/sysbio/syag002

- Landmark review tracing the history of species tree inference from Wright (1931) through the multispecies coalescent revolution.
- Strongly argues against concatenation: statistically inconsistent under ILS, inflates speciation times (52–79%) and support values.
- Recommends multi-method cross-validation: "the safest approach is to apply multiple methods to the same data, assess their consistency, and interpret results in the context of biological knowledge of the taxa."
- Endorses site-based and composite likelihood methods as computationally efficient paths forward.

**Maddison WP. 1997.** Gene trees in species trees. *Systematic Biology* 46:523–536.

- Seminal paper that unified ILS, gene duplication/loss, HGT, and hybridization under a single framework.
- First formulation of the species tree likelihood: L(species tree) = ∏ Σ [P(sequences|gene tree) × P(gene tree|species tree)].

**Roch S, Steel M. 2015.** Likelihood-based tree reconstruction on a concatenation of aligned sequence data sets can be statistically inconsistent. *Theoretical Population Biology* 100:56–62.

- Theoretical proof that concatenation methods can be statistically inconsistent under ILS.

**Kubatko L, Degnan J. 2007.** Inconsistency of phylogenetic estimates from concatenated data under coalescence. *Systematic Biology* 56:17–24.

- Empirical demonstration that concatenation inflates bootstrap support (termed "positively misleading") under ILS.

## Gene tree estimation error and ghost lineages

**Xu B, Yang Z. 2016.** Challenges in species tree estimation under the multispecies coalescent model. *Genetics* 204:1353–1368.

- Showed that errors in estimated gene trees propagate to species tree inference in two-step methods.

**Tricou T, Tannier E, de Vienne DM. 2022.** Ghost lineages highly influence the interpretation of introgression tests. *Systematic Biology* 71:1147–1158.

- Demonstrated that unsampled/extinct species (ghost lineages) can produce false signals of introgression.

## Key methods cited in this skill

### BUSCO marker-interface review (2026-12-04)

[Official BUSCO user guide](https://busco.ezlab.org/busco_userguide.html) was used
to check genome/transcriptome/proteins modes, explicit local/offline lineages,
the HMM/score marker inventory and summary/full-table/sequence output layout.
The Miniprot section documents protein outputs without nucleotide CDS; the
current adapter therefore requires verified source CDS for nucleotide backmapping
or explicitly labels protein-only exports as blocked for the nucleotide tree entry.
The optional metaeuk/augustus flags are backend choices, not an automatic CDS
guarantee. Version 6.1.0 in synthetic tests is a tool fixture; native-tool and
research-data acceptance of the new wrapper remains pending.

**Zhang C, Nielsen R, Mirarab S. 2025.** CASTER: direct species tree inference from whole-genome alignments. *Science* 387:eadk9688.

**Zhang C, Rabiee M, Sayyari E, Mirarab S. 2018.** ASTRAL-III: polynomial time species tree reconstruction from partially resolved gene trees. *BMC Bioinformatics* 19:153.

**Zhang C, Mirarab S. 2022.** Weighting by gene tree uncertainty improves accuracy of quartet-based species trees. *Molecular Biology and Evolution* 39:msac215.

**Zhang C, Nielsen R, Mirarab S. 2025.** ASTER: a package for large-scale phylogenomic reconstructions. *Molecular Biology and Evolution* 42:msaf172.

**Zhang C, Nielsen R. 2026.** WASTER: practical de novo phylogenomics from low-coverage short reads. *Molecular Biology and Evolution* 43:msag073.

**Tabatabaee Y, Zhang C, Warnow T, Mirarab S. 2023.** Phylogenomic branch length estimation using quartets. *Bioinformatics* 39:i185–i193.

## Phylogenomic data platforms

### Target-recovery CLI and output sources (reviewed 2026-12-04)

- [CAPTUS assemble options](https://edgardomortiz.github.io/captus.docs/assembly/assemble/options/index.html),
  [extract options](https://edgardomortiz.github.io/captus.docs/assembly/extract/options/index.html),
  [extract output](https://edgardomortiz.github.io/captus.docs/assembly/extract/output/index.html):
  assembly/extraction separation; NUC_coding_NT vs NUC_genes; native hit ranks;
  --disable_stitching does not select a supercontig product. Adapter version example: 1.6.6.
- [HybPiper CLI source](https://github.com/mossmatters/HybPiper/blob/master/hybpiper/hybpiper_subparsers.py),
  [paralog retriever](https://github.com/mossmatters/HybPiper/blob/master/hybpiper/paralog_retriever.py):
  parent output/prefix, DNA vs supercontig retrieval, all/no-chimeras CDS paralog exports.
  Adapter version example: 2.3.4; no supported paralogous-supercontig export is claimed.
- [GeneMiner2 upstream](https://github.com/sculab/GeneMiner2) and
  [current TipSeek repository](https://github.com/GUIBA-EX/TipSeek): upstream name/interface
  changes require explicit adaptation. The legacy GeneMiner2 adapter pins the installed
  version and checks --assembly-mode and UCE-rescue capabilities. Synthetic version
  1.5.0 in tests is a fixture, not evidence of native-tool acceptance. Contigs are not
  automatically CDS or confirmed paralogs.

The source review establishes adapter contracts; synthetic regression tests establish
control flow and output checks. Neither substitutes for real-data acceptance of the
refactored entry points.

**Yu X, Tang Z, Zhang Z, Song Y, He H, Shi Y, Hou J, Yu Y. 2026.** GeneMiner2: accurate and automated recovery of genes from genome skimming data. *Molecular Ecology Resources*. DOI: 10.1111/1755-0998.70111

- Next-generation tool for recovering target genes from low-coverage genome skimming data without requiring a closely related reference genome. Outperforms Read2Tree and HybPiper in accuracy, completeness, and speed.

**Baker WJ, Bailey P, Barber V, et al. 2022.** A comprehensive phylogenomic platform for exploring the angiosperm tree of life. *Systematic Biology* 71(2):301–319.

- The PAFTOL project from Kew Gardens: 353 nuclear genes (Angiosperms353 probes) across 3,099 samples covering 64 orders, 404 families, and 2,333 genera. Used ASTRAL-III for species tree inference; the largest angiosperm nuclear phylogenomic dataset to date.
