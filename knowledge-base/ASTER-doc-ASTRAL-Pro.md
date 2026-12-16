# ASTRAL-Pro for species trees from multicopy gene families, with CASTLES-Pro branch lengths

> Distinguishes orthology and paralogy in multicopy gene-family trees, including plant and fungal datasets, to infer a species tree. Historical examples below are not universal routing thresholds.

---

## 1. Overview

ASTRAL-Pro extends inference to multicopy families. A plant example with more than 9,000 families but only about 400 single-copy loci illustrates the additional data it can use.

### Version history

| Version | Features described in the source notes |
|------|------|
| ASTRAL-Pro (Java) | Original version, with limitations noted by Zhang |
| ASTRAL-Pro2 | Improved handling of missing data compared with Pro/III |
| ASTRAL-Pro3 (C++) | ASTER implementation integrating CASTLES-Pro |

### CASTLES-Pro branch lengths

| Tool | Purpose | Integration |
|------|------|------|
| CASTLES-Pro | Species-tree branch lengths from multicopy family trees | ASTRAL-Pro3 and ASTRAL-IV in these notes |

---

## 2. Citations

### ASTRAL-Pro
- **Title** ASTRAL-Pro: Quartet-Based Species-Tree Inference despite Paralogy
- **Authors** Chao Zhang, Celine Scornavacca, Erin K. Molloy, Siavash Mirarab
- **Journal** Molecular Biology and Evolution, 2020
- **DOI：** https://doi.org/10.1093/molbev/msaa139
- **Code** https://github.com/chaoszhang/A-pro

### CASTLES-Pro
- **Title** Species Tree Branch Length Estimation despite Incomplete Lineage Sorting, Duplication, and Loss
- **Authors** Yasamin Tabatabaee, Chao Zhang, Shayesteh Arasti, Siavash Mirarab
- **Journal** Genome Biology and Evolution, 2025, as recorded in the source notes
- **DOI：** https://doi.org/10.1093/gbe/evaf200

---

## 3. Input contract

### Files
- **Format** Gene-family trees in Newick format.
- **Content** k multicopy family trees containing paralogs and orthologs.
- **Mapping** `-a mapping.txt`, with rows `<gene_id> <species_name>`.
- **Species names** Either map unique gene names explicitly or use species names as leaf labels where supported.
- **Single-copy case** The objective reduces to the corresponding ASTRAL objective when every family is single-copy.

### Historical performance examples
| Data size | Runtime with 28 cores |
|----------|-------------|
| 100 species + 1000 families | Approximately 20 seconds |
| 100 species + 10000 families | Approximately 5 minutes |
| n<500 and fewer than 10 copies | Under 1 hour in the reported estimate |

---

## 4. Outputs

- **Format** Species tree in Newick format.
- **Topology** Inferred species relationships.
- **Branch lengths** ASTRAL-Pro3 integrates CASTLES-Pro for lengths in substitutions.
- **Support** localPP extended to multicopy gene trees.
- **Additional outputs** Family evolutionary histories where supported.

---

## 5. Command examples

### ASTRAL-Pro3, recommended in these notes
```bash
astral-pro -i all_gene_trees.tre -o species_tree.tre -t 8 -a mapping.txt -u 2
```

### Outgroup specification
```bash
astral-pro -i all_gene_trees.tre -o result.tre -a mapfile.txt --root Volvox_carteri
```
> Branch lengths may be unidentifiable when the outgroup appears in only one gene tree.

### Older Java version
```bash
java -jar astral.1.1.6.jar -i all.tre -a ID.txt -o allastral.tre
```

### Windows GUI
```bash
astral-pro.exe -i all.tre -o output.tre -u 2
```

### Upstream workflow
```bash
# 1. Identify families using OrthoFinder or OrthoMCL.
# 2. Extract multicopy family sequences.
# 3. Infer one unrooted IQ-TREE tree per family.
# 4. Map gene names to species, preferably through an explicit -a mapping file.
# 5. Infer the species tree with ASTRAL-Pro and its rooting procedure.
```

---

## 6. Principle

### Quartet similarity
- A per-locus quartet score distinguishes orthology and paralogy.
- Dynamic programming searches for an optimal species tree.
- Equivalence classes avoid repeated counting.

### Gene-tree rooting
- Root family trees using a parsimony criterion.
- Distinguish duplication and speciation nodes.

### Theoretical and performance notes
- Statistical consistency under the stated MSC assumptions.
- Consistency under the stated gene duplication and loss model.

### CASTLES-Pro
- CASTLES-based estimation extended to multicopy data.
- The source discusses ILS, GDL and HGT as sources of heterogeneity. Check each method's actual guarantees separately.
- A separate source example reports 100 taxa and 10,000 genes in less than 1 minute using less than 4 GB.

---

## 7. FAQ

**Q. Why can ASTRAL and ASTRAL-Pro differ with single-copy input? / 单拷贝输入时 ASTRAL 和 ASTRAL-Pro 为什么可能不同？**
Their objectives should agree in the single-copy case. Compare scores and search convergence, especially with strong ILS. / 单拷贝情况下目标函数应一致。应比较得分和搜索收敛情况，尤其是 ILS 严重时。

**Q. How does Pro2 differ from Pro? / Pro2 和 Pro 有何区别？**
These notes emphasize improved missing-data handling. The historical 30% ASTRAL-III example is not a universal exclusion threshold. / 这些记录强调 Pro2 改善了缺失数据处理。历史记录中 ASTRAL-III 的 30% 示例不是统一排除阈值。

**Q. Are single-copy genes sufficient for plants? / 植物只用单拷贝基因够吗？**
Suitability depends on the data. A dataset with over 9,000 multicopy families and roughly 400 single-copy genes illustrates why ASTRAL-Pro can retain substantially more information. / 是否足够取决于数据。超过 9,000 个多拷贝家族却只有约 400 个单拷贝基因的示例说明 ASTRAL-Pro 可利用更多信息。

**Q. How does copy number affect runtime? / 拷贝数如何影响运行时间？**
The historical estimate was about 1 hour with 28 cores when the mean copy count was below 10. This is an example rather than a resource guarantee. / 历史估计为平均拷贝数低于 10 时，28 核约一小时。这是示例，不是资源保证。

**Q. What if the asterisk installation fails? / asterisk 安装失败怎么办？**
An optional asterisk failure need not prevent astral-pro from running. Verify the actual astral-pro executable and dependencies. / 可选 asterisk 安装失败未必影响 astral-pro；应核实实际可执行文件及依赖。

**Q. How are multicopy families identified? / 如何鉴定多拷贝基因家族？**
Use OrthoFinder or OrthoMCL, extract family sequences, infer unrooted family trees with IQ-TREE, and pass them to ASTRAL-Pro. / 使用 OrthoFinder 或 OrthoMCL，提取家族序列，以 IQ-TREE 构建无根家族树，再交给 ASTRAL-Pro。

**Q. How is the gene-to-species mapping prepared? / 如何准备基因到物种的映射？**
Use an explicit `-a mapfile.txt` or supported species leaf labels. Retain the original gene-ID mapping for auditability. / 使用显式的 `-a mapfile.txt`，或工具支持的物种叶标签，并保留原基因 ID 映射以便追溯。

**Q. How should polyploids be represented? / 多倍体应如何表示？**
Confirm ploidy, phase, allele/homeolog assignment and the biological analysis unit. The historical suggestion to select two arbitrary copies is not a general workflow rule. / 应确认倍性、定相、等位基因或同源亚基因组归属及分析单位。历史上任取两个拷贝的建议不能作为通用流程规则。

**Q. Can trees from Angiosperms353 and Arabidopsis100 be combined? / Angiosperms353 和 Arabidopsis100 的树能否合并？**
Verify homologous locus identities, taxon overlap and copy representation. The source's >80% coverage example and single-copy dating preference are contextual recommendations. / 应核实同源位点身份、样本重叠和拷贝表示。原记录的覆盖率超过 80% 及定年优先单拷贝均为具体背景下的建议。

---

## 8. Position within ASTER

```
Multicopy families -> OrthoFinder -> sequence extraction -> IQ-TREE family trees -> ASTRAL-Pro3 -> species tree with CASTLES-Pro branch lengths


## CLI help output (v1.25.3.8)

```
astral-pro3 [ --ARG_NAME ARG_VALUE ... ] input_file
Abbr  Arg                Type    Default              Description
-C    --scoring          Preset                       Scoring only (r=1 s=0)
-h    --help             Preset                       Print help
-R    --moreround        Preset                       More rounds (r=16 s=16)
-E    --noexit           Preset                       No polytomy warning (e=1)
-T    --tagging          Preset                       Print rooted+tagged gene trees & exit (e=2)
-t    --thread           Integer 1                    Number of threads
-o    --output           String  <stdout>             Output species tree
-u    --support          Integer 1                    0:topo only, 1:length+support, 2:detailed, 3:freqQuad.csv
-i    --input            String  <last arg>           Input gene family trees (Newick)
-a    --mapping          String                       Gene→species mapping
-c    --constraint       String                       Constraint tree
-g    --guide            String                       Guide trees
-r    --round            Integer 4                    Placement rounds
-s    --subsample        Integer 4                    Subsampling rounds
-e    --exit             Integer 0                    0:warn polytomy, 1:resolve, 2:print tagged trees & exit
-l    --lambda           Float   0.5                  Yule lambda
      --sulengthtype     Integer 1                    1:species BL, 2:mean gene BL
      --length           String  SULength             SULength/CULength
      --genelength       Float   1000                 Avg gene length
      --root             String                       Root at species
```
