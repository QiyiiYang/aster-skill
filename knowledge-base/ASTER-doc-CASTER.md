# CASTER for species trees from whole-genome alignments

## 1. Overview

CASTER (Coalescence-aware Species Tree estimatoR) scores an alignment without requiring gene boundaries or individual gene trees. The historical notes report up to an 800-fold speedup over a two-step analysis in one comparison. Performance depends on the data.

- **CASTER-site** uses individual sites for a fast first analysis.
- **CASTER-pair** uses nearby site pairs and can provide a more computationally intensive comparison.

The original notes anticipated a combined ASTER 2.0 program. Match the command to the installed version.

## 2. References

### CASTER (Science)
- **Title** CASTER: Direct species tree inference from whole-genome alignments
- **Authors** Chao Zhang, Rasmus Nielsen, Siavash Mirarab
- **Journal** Science, 2025
- **DOI** https://doi.org/10.1126/science.adk9688

### ASTER (package paper)
- **DOI** https://doi.org/10.1093/molbev/msaf172

## 3. Input

Supply aligned, equal-length nucleotide FASTA rows with clear species IDs. Use a mapping file (`<gene_id> <species_name>`) when needed. For separate alignments put one FASTA path per line in `list.txt`. Preserve locus boundaries and species assignments when combining blocks. Avoid blindly appending FASTA files.

The archived examples describe limits of 2 billion sites for site and 500 million for pair. Verify the current build and memory budget. Examples favored >10M sites, ANI >80% and reliably aligned noncoding regions. Coding sequence may experience selection. Deep divergence (e.g. >200 Mya) can compromise alignment. Consider protein-guided CDS alignment in that case. Age alone cannot validate an alignment.

## 4. Output

Read the species topology in Newick and verify branch length availability in the selected version. Per-site scores can support window analysis. The reported accuracy among fully supported branches was 96.2% for site and 99.3% for pair in the benchmark below.

## 5. Command examples

```bash
caster-site -i alignment.fa -o result.nwk -t 20
caster-pair -i alignment.fa -o result.nwk -t 20
# Historical phased example. Check installed flag support first.
caster-pair -i alignment.fa -o result.nwk -t 20 --phased
# One aligned FASTA path per line
caster-site -i list.txt -o result.nwk -t 20
```

Verify phase assumptions for pair. Both entries use nucleotides.

### Recorded caster-site help (v1.25.2.6)

```
caster-site [ --ARG_NAME ARG_VALUE ... ] input_file
-C    --scoring          Preset                       Scoring only (r=1 s=0)
-R    --moreround        Preset                       More rounds (r=16 s=16)
-f    --format           String  auto                 auto/fasta/list/phylip
-t    --thread           Integer 1                    Number of threads
-o    --output           String  <stdout>             Output species tree
-u    --support          Integer 1                    0-2 output detail
-i    --input            String  <last arg>           Input alignment or list
-a    --mapping          String                       Seq→species mapping
-c    --constraint       String                       Constraint tree
-g    --guide            String                       Guide trees
-r    --round            Integer 4                    Placement rounds
-s    --subsample        Integer 4                    Subsampling rounds
      --chunk            Integer 10000                Bootstrap chunk size
      --ambiguity        Integer 0                    0:N, 1:diploid unphased
      --length           String  SULength             SULength/CULength
      --root             String                       Root at species
```

### Recorded caster-pair help (v1.25.0.6)

```
caster-pair [ --ARG_NAME ARG_VALUE ... ] input_file
(same as caster-site plus:)
      --objective        Integer 1                    1:RY, 2:RY+WS+KM, 3:auto
      --pairdist         Integer 20                   Site pairing distance (0=strict)
```

The recorded defaults for placement rounds (`-r`) and subsampling rounds (`-s`) are both 4. Justify any large increase such as 50. Bind `-t` to allocated threads and `-a` to the sequence-to-species map.

## 6. Principles and benchmark notes

### Objective

Score sites or site pairs across quartets and seek a species tree maximizing the sum.

$$W(S,M) = \sum_{i=1}^{\binom{n}{4}} \sum_{j=1}^{L} w(S \upharpoonright q_i, M_j \upharpoonright q_i)$$

The greedy search considers candidates under different random orders in O(n²L), avoiding explicit O(n⁴) quartet enumeration. Dynamic programming combines candidate tripartitions. Theorem 2 concerns consistency of greedy estimation under the stated assumptions. The reported local block bootstrap used 10,000 bp blocks and 1,000 resamples.

### CASTER-site

The notes describe consistency under MSC + JC69/F84 with rate variation among sites and branches. In the JC69 example, informative two-state patterns favor a topology, one- and four-state patterns score zero and three-state patterns contribute negative scores. Negative terms help correct long-branch repulsion when long and short branches mix. The five-parameter F84 weighting uses compatible two-purine/two-pyrimidine patterns, allowing unequal base frequencies and different transition and transversion rates.

### CASTER-pair

The MSC + LM family is described as a strongly lumpable seven-parameter GTR special case. LM1 combines purines and pyrimidines, generalizing TN93 (`--objective 1`). LM2 and LM3 group bases differently. F81 and K81 are shared special cases. The recorded pairing distance is ≤20 bp (`--pairdist`). The notes describe LM1 for highly variable pairs and a combination of LM1, LM2 and LM3 for less variable pairs with fewer than four bases. Score ordering has a different interpretation from a frequency.

### Reported SR201 results

The simulation included 201 species, recombination and 50 replicates.

| Method | Mean erroneous branches | Core hours |
|---|---:|---:|
| CASTER-pair | 1.3 | 8.7 |
| CASTER-site | 1.7 | 4.5 |
| wASTRAL | 1.9 | 4117 |
| ASTRAL | 2.5 | ~4117 |
| RAxML-ng concatenation | 2.9 | 282 |
| SVDQuartets | 3.8 | 402 |

- Reported site speedups ranged from 60× to 150× for selected alternatives. With tenfold larger effective population size, RAxML-ng errors rose 360% and CASTER-pair errors 130%.
- In the four-species, 10 Mbp Farris-zone example, both CASTER variants had 100% accuracy and RAxML-ng had 0%.
- In the unphased diploid comparison, explicit ambiguity handling modestly improved CASTER. GTGTR4 reduced RAxML-ng error by 45%, reaching performance comparable to pair. CASTER ran 30–50× faster.
- Among correct branches, 94.3% (site) and 97.1% (pair) received 100% support. The notes report better predictive performance than wASTRAL and IQ-TREE LRT in that setting.
- With 201 species, 64 cores, 240 GB and 48 hours, recorded sizes reached 2,048 Mbp for site, 512 Mbp for pair and ≤16 Mbp for RAxML-ng and SVDQuartets.
- Examples included 241 mammals (Foley et al., 1.8 billion informative sites, 30 h on 64 cores with 512 GB), 363 birds (Stiller et al., 42k intergenic regions, 254M SNPs, 3.5 h on 8 cores with 32 GB), 51 ruminants (373 Mbp), 38 butterflies (166M SNPs) and 20–27 birches (50,970 RAD loci).

## 7. FAQ

**EN — How do I choose site or pair?** Site is a fast first choice for close relatives. The historical <100 Mya example is illustrative. Consider pair for deeper splits when phase and alignment quality permit. Compare sensitivity.

**中文 — CASTER-site 和 CASTER-pair 怎么选？** 近缘类群可先用较快的 site。历史示例中的 <100 Mya 仅供参考。分化较深且定相和比对质量允许时可考虑 pair，并比较敏感性。

**EN — Do pair scores measure ILS proportions?** No. Pair scores rank alternatives. Even with no ILS, q1 need not equal 1. Site frequencies such as q1=0.43 require model context and cannot establish the cause of discordance.

**中文 — CASTER-pair 的四叶树得分能当 ILS 比例解读吗？** 不能。pair 得分用于比较排序。即使没有 ILS，q1 也未必为 1。site 的 q1=0.43 等频率需结合模型解释，不能据此确定冲突原因。

**EN — Should CASTER produce a final single-gene tree?** Use a gene-tree method for the final inference. A CASTER starting topology for subsequent ML optimization has a separate role.

**中文 — CASTER 用来建单基因树？** 最终单基因树应使用基因树方法。CASTER 可另作后续 ML 优化的起始拓扑。

**EN — Does CASTER require alignment?** Yes. Use homologous aligned nucleotides, for example from Progressive Cactus or a lastz-based workflow. WASTER accepts reads.

**中文 — CASTER 需要先 align 吗？** 需要同源核苷酸比对，例如 Progressive Cactus 或基于 lastz 的流程。WASTER 可直接接收 reads。

**EN — Coding or noncoding regions?** Prefer reliable, plausibly neutral regions. For coding data assess selection, alignment and sensitivity separately.

**中文 — 用编码基因还是非编码基因？** 优先使用可靠且近似中性的区域。使用编码区时单独评估选择压力、比对质量和结果敏感性。

**EN — How can I obtain branch lengths?** Check the output version. Historical options included `caster-site_branchlength` or fixed-topology IQ-TREE `-te`. Check ILS assumptions and evaluate dating separately.

**中文 — CASTER 只输出拓扑没有枝长？** 先检查输出版本。历史方案包括 `caster-site_branchlength` 或 IQ-TREE `-te` 固定拓扑估枝长。核查 ILS 假设，另行评估定年。

**EN — How do I prepare a genome alignment?** Review repeat masking, scaffold handling and a Progressive Cactus or lastz workflow. Supply separate alignments through `list.txt`.

**中文 — 全基因组比对怎么操作？** 检查重复屏蔽和 scaffold 处理，选择 Progressive Cactus 或 lastz 流程。多个比对用 `list.txt` 提供。

**EN — What if concatenation disagrees?** Compare splits, support, coverage, model fit and possible ILS before interpreting the conflict.

**中文 — CASTER 和串联树不一致怎么办？** 解释冲突前先比较分支、支持度、覆盖情况、模型拟合和可能的 ILS。

**EN — Why does memory exceed 700 GB?** Check short blocks (<1 kb), inconsistent LCB labels and `-a` mappings from species.chromosome to species.

**中文 — CASTER 内存 >700GB 怎么办？** 检查短块（<1 kb）、LCB 标签是否一致，以及 `-a` 中从物种.染色体到物种的映射。

**EN — Why does Slurm report Illegal instruction?** Compare CPU features of build and compute hosts. Rebuild for the target CPU in an isolated directory if needed.

**中文 — Slurm Illegal instruction？** 比较编译节点和计算节点的 CPU 指令集。必要时在独立目录为目标 CPU 重新编译。

**EN — How do `-g` and `-c` differ?** `-g` provides guidance. `-c` supplies a constraint or scoring tree according to mode.

**中文 — CASTER -g 和 -c 区别？** `-g` 提供引导。`-c` 按模式提供约束树或评分树。

**EN — What about ambiguities, compilation and proteins?** Check `--ambiguity` for missing versus diploid handling. The recorded build required g++ ≥7. Use nucleotide alignments.

**中文 — 模糊碱基/编译报错/蛋白序列？** 检查 `--ambiguity` 对缺失和二倍体数据的处理。记录中的编译要求为 g++ ≥7。使用核苷酸比对。

## 8. Workflow

WASTER can supply a guide for Progressive Cactus. Review alignment quality and masking before CASTER-site or CASTER-pair. TAPER is an option for appropriate aligned data. ASTRAL instead summarizes gene trees.
