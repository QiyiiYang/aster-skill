# Reading notes on An Evolving View of Species Tree Inference

> Kubatko L. 2026. Systematic Biology, 75(2):195–207. DOI: 10.1093/sysbio/syag002
> Invited review for the 75th anniversary of Systematic Biology. This historical interpretation does not override the current user-approved concatenation route or require running every method.

## 1. Position of the paper

A reflective review of the field. Kubatko contributed to early coalescent-based methods, STEM and the Princeton 2023 textbook. These notes describe her historical overview, current controversies and future research directions.

## 2. Main arguments recorded in these notes

### 1. Defining a species tree

The review traces coalescent theory through Wright (1931), Fisher (1930), Moran (1958) and Kingman (1982), emphasizing its population-genetic origins. Maddison (1997) brought ILS, duplication/loss, horizontal transfer and hybridization into a common framework with a species-tree likelihood.

```
L(species tree) = ∏ Σ [ P(sequences | gene tree) · P(gene tree | species tree) ]
```

The expression is compact but computationally demanding. For 10 taxa there are 34,459,425 possible unrooted binary gene trees.

### 2. Four classes of inference methods

| Class | Examples | Advantages | Limitations | Interpretation recorded in these notes |
|---------|---------|------|------|-------------|
| Two-step | ASTRAL, MP-EST | Fast, statistically consistent under the stated assumptions | Gene-tree error propagates. SNP data require an appropriate locus/tree representation | ASTRAL is widely used and can be robust under additional processes |
| Bayesian | StarBEAST, BPP | Joint parameter estimation and posterior uncertainty | Computational cost limits scale | Improvements include StarBeast3, with acceleration an active direction |
| Site-based | CASTER, SVDquartets | Avoid intermediate estimated gene trees | Independence and linkage assumptions need attention | These notes highlight the review's citation of CASTER, Zhang et al. 2025 |
| Composite likelihood | SNAPP, PhyloNet as listed in the original notes | Favorable statistical properties under specified models, with computational gains | Dependence among subsets requires attention | Described here as a promising direction |

### 3. Critique of concatenation

These notes emphasize the review's criticism of concatenation.

> "My view is that concatenation (or any method that involves arbitrarily combining loci, such as statistical binning) should not be used to estimate species trees."

Three concerns were recorded.
1. **Topology inconsistency** Concatenation can be statistically inconsistent with ILS under the conditions studied by Roch and Steel (2015).
2. **Divergence-time overestimation** A Sistrurus example reported 52-79% overestimation.
3. **Inflated support** The notes describe the phrase "positively misleading" and a comparison with Felsenstein (1978).

### 4. Main debates

**Concatenation and coalescent inference**, including Song et al. (2012), Gatesy and Springer (2013) and Wu et al. (2013). The original notes characterized Kubatko as strongly favoring coalescent inference. This is an attributed interpretation, not a skill-wide prohibition on concatenation.

**Site-based and multilocus methods** Trade-offs include site independence, linkage and within-locus recombination. These notes favor composite-likelihood approaches as a way to address computational and modeling compromises, relating this to CASTER.

**Model choice** ILS, gene flow, GDL and HGT can produce similar discordance. Comparing appropriate methods can help assess robustness, while disagreement requires biological and analytical investigation.

### 5. Future directions

| Direction | Details |
|------|---------|
| Machine learning | Early work on guided tree search and alternatives to bootstrap estimation, with a Systematic Biology virtual issue |
| Green computing | Efficient algorithms and carbon costs, also discussed by Kumar (2022) |
| Joint process models | Combined ILS, gene flow, GDL and HGT, with limited attempts such as Li et al. (2021) |
| Ghost lineages | Unsampled or extinct species can confound introgression inference, as in Tricou et al. (2022) |
| Epigenetics | Inherited epigenetic modifications could affect species-level variation patterns |

### 6. Species trees as nuisance parameters

For comparative analyses, a species tree can be an intermediate input. Wicke et al. (2023) illustrates consequences for phylogenetic-diversity conservation, while Hibbins et al. (2023) develops comparative methods accommodating gene-tree uncertainty. A user may therefore need guidance on tree uncertainty for a downstream comparative question.

## 3. Implications originally proposed for ASTER Skill

### Reconsidering one-to-one routing

**Earlier limitation** Mapping each data type to exactly one recommended tool.

**Proposed alternative** Evaluate suitable methods and compare results, avoiding a claim that one method is universally correct.

The original notes proposed the following principles. Current execution still depends on user-confirmed scope.
1. Explain concatenation's limitations under ILS. The current skill retains the user-requested concatenation route.
2. Site-based CASTER and two-step ASTRAL offer complementary analyses when appropriate inputs exist.
3. Composite likelihood is a promising theoretical and computational framework discussed in these notes.
4. Bayesian inference provides posterior uncertainty at a higher computational cost.
5. Investigate where suitable methods disagree and what might explain the differences.

### Example recommendation

A possible recommendation, conditional on input suitability and user confirmation, follows.

> Three methods may suit these data. / 这些数据可能适合以下三种方法。
> 1. CASTER-site, a fast site-based option with model-dependent quartet-score interpretation. / CASTER-site 是快速位点法，四叶树得分需按模型解释。
> 2. ASTRAL-IV, a two-step option with CASTLES-II branch lengths. / ASTRAL-IV 是两步法，可提供 CASTLES-II 枝长。
> 3. wASTRAL, a weighted option when suitable branch lengths and supports are available. / 具备合适枝长和支持度时可选择加权的 wASTRAL。
> 
> Comparing suitable methods can identify branches needing further investigation of ILS, gene flow or analytical bias. Ask which comparisons the user wants before execution. / 比较适用方法可识别需进一步检查 ILS、基因流或分析偏差的分支，执行前应确认用户希望进行哪些比较。
