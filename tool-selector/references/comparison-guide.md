# Tool Comparison & FAQ

Use the [response language](../../references/bilingual-interaction.md) for every reply. The English and Chinese examples are alternatives. Present only the selected version unless the user explicitly asks for both.

Direct answers to common comparison, boundary, and preprocessing questions. Quick lookup — detailed routing logic is in [data-routes.md](data-routes.md) and [taxonomy-guide.md](taxonomy-guide.md).

All recommendations/defaults here are explanatory proposals. For a concrete
analysis, follow the [global user-confirmation rule](../../references/analysis-confirmation.md):
obtain the user's confirmation of required facts, choices and the actual parameter
plan before adopting them. A comparison question alone does not require the full
analysis questionnaire, and a recommendation does not count as the user's selection.

---

Choose one topic below. For evidence, use the [knowledge index](../../knowledge-base/INDEX.md). For an observed error, use [Error Doctor](../../error-doctor/README.md). For WGA settings, see the [parameter advisor](../../parameter-advisor/wga.md).

## Tool comparisons

[CASTER, ASTRAL, WASTER, target capture, BUSCO and Pro versions](qa/methods.md)

<a id="how-should-i-choose-between-caster-and-astral"></a>
- [How should I choose between CASTER and ASTRAL?](qa/methods.md#how-should-i-choose-between-caster-and-astral)

<a id="how-do-caster-site-and-caster-pair-differ"></a>
- [How do CASTER-site and CASTER-pair differ?](qa/methods.md#how-do-caster-site-and-caster-pair-differ)

<a id="how-do-waster-and-wastral-differ"></a>
- [How do WASTER and wASTRAL differ?](qa/methods.md#how-do-waster-and-wastral-differ)

<a id="should-a-within-family-study-use-shallow-wgs-or-target-capture"></a>
- [Should a within-family study use shallow WGS or target capture?](qa/methods.md#should-a-within-family-study-use-shallow-wgs-or-target-capture)

<a id="why-compare-busco-and-targeted-markers"></a>
- [Why compare BUSCO and targeted markers?](qa/methods.md#why-compare-busco-and-targeted-markers)

<a id="how-should-astral-pro2-pro-and-astral-iii-be-selected"></a>
- [How should ASTRAL-Pro2, Pro and ASTRAL-III be selected?](qa/methods.md#how-should-astral-pro2-pro-and-astral-iii-be-selected)

<a id="how-does-astral-pro-behave-on-single-copy-genes"></a>
- [How does ASTRAL-Pro behave on single-copy genes?](qa/methods.md#how-does-astral-pro-behave-on-single-copy-genes)

## Boundary questions / 边界询问

[Evidence types, ploidy, tree counts, depth, support and missingness](qa/boundaries.md)

<a id="can-phenotype-organelle-and-nuclear-trees-be-combined"></a>
- [Can phenotype, organelle and nuclear trees be combined?](qa/boundaries.md#can-phenotype-organelle-and-nuclear-trees-be-combined)

<a id="can-dstar-directly-analyze-polyploids"></a>
- [Can Dstar directly analyze polyploids?](qa/boundaries.md#can-dstar-directly-analyze-polyploids)

<a id="can-astral-be-used-with-fewer-than-50-gene-trees"></a>
- [Can ASTRAL be used with fewer than 50 gene trees?](qa/boundaries.md#can-astral-be-used-with-fewer-than-50-gene-trees)

<a id="can-waster-use-deep-sequencing"></a>
- [Can WASTER use deep sequencing?](qa/boundaries.md#can-waster-use-deep-sequencing)

<a id="should-a-large-species-tree-analysis-run-bootstrap"></a>
- [Should a large species-tree analysis run bootstrap?](qa/boundaries.md#should-a-large-species-tree-analysis-run-bootstrap)

<a id="how-are-highly-incomplete-sequences-handled"></a>
- [How are highly incomplete sequences handled?](qa/boundaries.md#how-are-highly-incomplete-sequences-handled)

## Tree inference and review

[Concatenation, selectors, weak splits, TreeShrink and trimAl](qa/trees.md)

<a id="how-do-concatenation-partitions-model-selection-and-inference-connect"></a>
- [How do concatenation partitions, model selection and inference connect?](qa/trees.md#how-do-concatenation-partitions-model-selection-and-inference-connect)

<a id="which-model-selectors-support-concatenation"></a>
- [Which model selectors support concatenation?](qa/trees.md#which-model-selectors-support-concatenation)

<a id="how-are-weak-branches-and-unusually-long-tips-reviewed"></a>
- [How are weak branches and unusually long tips reviewed?](qa/trees.md#how-are-weak-branches-and-unusually-long-tips-reviewed)

## Preprocessing / 前置处理

[WGDI, SOI, SOG and RNA handoff](qa/orthology.md)

<a id="wgdi-soi-parameters"></a>

<a id="why-test-wgdisoi-parameter-gradients-and-who-selects-the-continuation"></a>
- [Why test WGDI/SOI parameter gradients, and who selects the continuation?](qa/orthology.md#why-test-wgdisoi-parameter-gradients-and-who-selects-the-continuation)

<a id="how-do-sog-families-and-strict-single-copy-sets-enter-downstream-analysis"></a>
- [How do SOG families and strict single-copy sets enter downstream analysis?](qa/orthology.md#how-do-sog-families-and-strict-single-copy-sets-enter-downstream-analysis)

<a id="does-the-rna-route-align-proteins-or-cds-downstream"></a>
- [Does the RNA route align proteins or CDS downstream?](qa/orthology.md#does-the-rna-route-align-proteins-or-cds-downstream)

## Alignment and sequence length

[CDS, isoforms, HOGs, single-copy sets and 200 or 300 bp](qa/alignment.md)

<a id="what-are-the-alignment-defaults-and-cds-rules"></a>
- [What are the alignment defaults and CDS rules?](qa/alignment.md#what-are-the-alignment-defaults-and-cds-rules)

<a id="how-are-multiple-transcripts-of-the-same-gene-reduced"></a>
- [How are multiple transcripts of the same gene reduced?](qa/alignment.md#how-are-multiple-transcripts-of-the-same-gene-reduced)

<a id="orthofinder-sets"></a>

<a id="how-do-hog-and-single-copy-sets-support-phylogeny"></a>
- [How do HOG and single-copy sets support phylogeny?](qa/alignment.md#how-do-hog-and-single-copy-sets-support-phylogeny)

<a id="should-the-first-prealignment-length-filter-use-200-or-300-bp"></a>
- [Should the first prealignment length filter use 200 or 300 bp?](qa/alignment.md#should-the-first-prealignment-length-filter-use-200-or-300-bp)

## Mapping and representation

[Reference mapping, alignment prerequisites, merging and ploidy](qa/mapping.md)

<a id="why-were-the-three-ref-mapping-recovery-modes-removed"></a>
- [Why were the three ref-mapping recovery modes removed?](qa/mapping.md#why-were-the-three-ref-mapping-recovery-modes-removed)

<a id="does-caster-need-an-alignment-first"></a>
- [Does CASTER need an alignment first?](qa/mapping.md#does-caster-need-an-alignment-first)

<a id="can-trees-from-different-reference-systems-be-combined"></a>
- [Can trees from different reference systems be combined?](qa/mapping.md#can-trees-from-different-reference-systems-be-combined)

<a id="how-should-polyploid-data-be-represented"></a>
- [How should polyploid data be represented?](qa/mapping.md#how-should-polyploid-data-be-represented)

## Conflict resolution / 冲突解决

[Disagreement between concatenation and summary trees](qa/discordance.md)

<a id="what-should-be-checked-when-concatenation-and-astral-disagree"></a>
- [What should be checked when concatenation and ASTRAL disagree?](qa/discordance.md#what-should-be-checked-when-concatenation-and-astral-disagree)

## RAD-seq WASTER and branch lengths

[RAD-seq, fixed topology and dating](qa/rad.md)

## WGA FAQ

[Cactus, MULTIZ, ROADIES, HAL, MAF and windows](qa/wga.md)

<a id="is-gene-annotation-required-for-chromosome-level-assemblies"></a>
- [Is gene annotation required for chromosome-level assemblies?](qa/wga.md#is-gene-annotation-required-for-chromosome-level-assemblies)

<a id="which-route-should-be-used-for-genome-fasta"></a>
- [Which route should be used for genome FASTA?](qa/wga.md#which-route-should-be-used-for-genome-fasta)

<a id="when-should-cactus-multiz-or-roadies-be-used"></a>
- [When should Cactus, MULTIZ or ROADIES be used?](qa/wga.md#when-should-cactus-multiz-or-roadies-be-used)

#### ROADIES iteration

[Sampling, cumulative inference and stopping criteria](qa/wga.md#roadies-iteration)

<a id="why-review-cactus-preprocessing-after-repeatmasker"></a>
- [Why review Cactus preprocessing after RepeatMasker?](qa/wga.md#why-review-cactus-preprocessing-after-repeatmasker)

<a id="how-can-guide-trees-be-prepared-for-cactus-and-multiz"></a>
- [How can guide trees be prepared for Cactus and MULTIZ?](qa/wga.md#how-can-guide-trees-be-prepared-for-cactus-and-multiz)

<a id="does-a-guide-tree-determine-the-final-tree-and-must-the-reference-be-an-outgroup"></a>
- [Does a guide tree determine the final tree, and must the reference be an outgroup?](qa/wga.md#does-a-guide-tree-determine-the-final-tree-and-must-the-reference-be-an-outgroup)

<a id="why-convert-hal-to-maf-and-what-if-maf-already-exists"></a>
- [Why convert HAL to MAF, and what if MAF already exists?](qa/wga.md#why-convert-hal-to-maf-and-what-if-maf-already-exists)

<a id="how-is-paralogy-risk-reduced-before-caster"></a>
- [How is paralogy risk reduced before CASTER?](qa/wga.md#how-is-paralogy-risk-reduced-before-caster)

<a id="what-does-alnfilter2-with-window-10-step-1-max_gap-1-and-max_pos-1-remove"></a>
- [What does AlnFilter2 with window 10, step 1, max_gap 1 and max_pos 1 remove?](qa/wga.md#what-does-alnfilter2-with-window-10-step-1-max_gap-1-and-max_pos-1-remove)

<a id="is-stricter-filtering-always-better-and-how-should-reports-be-read"></a>
- [Is stricter filtering always better, and how should reports be read?](qa/wga.md#is-stricter-filtering-always-better-and-how-should-reports-be-read)

<a id="can-export-chunks-local-filtering-windows-and-physical-tree-windows-use-the-same-length"></a>
- [Can export chunks, local filtering windows and physical tree windows use the same length?](qa/wga.md#can-export-chunks-local-filtering-windows-and-physical-tree-windows-use-the-same-length)

<a id="do-caster-and-window-trees-share-missingness-rules"></a>
- [Do CASTER and window trees share missingness rules?](qa/wga.md#do-caster-and-window-trees-share-missingness-rules)

## Gene tree models

[Selectors, search starts and support](qa/models.md)

<a id="snp-faq"></a>

## Choosing inference methods for SNP data

[Matrix reuse, physical coordinates and four VCF checks](qa/snp.md)

<a id="snp-faq"></a>
