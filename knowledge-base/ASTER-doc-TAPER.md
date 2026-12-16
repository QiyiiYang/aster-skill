# TAPER for detecting and correcting errors in multiple sequence alignments

> The reported benchmarks detected 70-98% of errors while removing less than 3% of the data.

---

## 1. Overview

TAPER (Two-dimensional Algorithm for Pinpointing ERrors) uses two-dimensional outlier detection to identify erroneous alignment segments, retaining useful signal that blanket removal of alignment columns could lose.

### Main features
- **Accuracy** Reported detection of 70-98% of errors with less than 3% sequence removal.
- **Speed** Reported to be hundreds of times faster than Divvier in the cited comparisons.
- **False positives** Reported rates generally below 0.16%.
- **Impact** Reported mean reduction of 50% in weighted RF distance after filtering.

---

## 2. Citation

### TAPER
- **Title** TAPER: Pinpointing errors in multiple sequence alignments despite varying rates of evolution
- **Authors** Chao Zhang, Yiming Zhao, Edward L. Braun, Siavash Mirarab
- **Journal** Methods in Ecology and Evolution, 2021
- **DOI：** https://doi.org/10.1111/2041-210X.13696
- **Code** https://github.com/chaoszhang/TAPER (Julia implementation)

---

## 3. Input contract

- **Input** Multiple sequence alignment in FASTA format.
- **Default windows** Three sizes, 5, 9 and 17, accommodate errors of different lengths in these source notes.
- **Output** Corrected alignment.

### Parameters

| Parameter | Meaning | Default |
|------|------|------|
| `p` | Fraction of species allowed to contain errors | — |
| `q` | Error-segment length threshold | — |
| `c` | Overall filtering stringency | The cited example removed approximately 0.2% of sequence |

---

## 4. Command examples

```bash
julia taper.jl -i input.fas -o output_cleaned.fas
```

---

## 5. Principle

### Two-dimensional outlier detection
1. **Columns** Calculate a disagreement score for each character at each site.
2. **Rows** Calculate the median disagreement score within a short window for each species.
3. **Decision** Flag segments that are outliers in both dimensions.
4. **Adaptation** Adjust the null model for each site and species to distinguish biological heterogeneity from errors.

### Three window sizes, 5, 9 and 17
- Small windows detect short errors.
- Large windows detect longer errors.
- Combining windows accommodates different error lengths.

---

## 6. FAQ

**Q. Can TAPER correct alignments of individuals within a species? / TAPER 能用于物种内不同个体的错误矫正吗？**
It can inspect genome alignments reconstructed after reference mapping, before subsequent SNP calling. Sparse SNP-only matrices lack the required sequence context. / 可以检查参考比对后恢复的基因组比对，再进行 SNP 检测。只有 SNP 的稀疏矩阵缺少所需序列上下文。

**Q. What errors can TAPER detect? / TAPER 会识别哪些错误？**
Examples include contamination, annotation errors and alignment errors. The cited bird dataset lost approximately 0.2% of sites on average and showed improved gene-tree and species-tree likelihoods. / 例如污染、注释错误和比对错误。所引鸟类数据平均移除约 0.2% 位点，过滤后基因树和物种树似然提高。

**Q. What are its limitations? / TAPER 的局限是什么？**
Very short errors below 20 nt and errors covering more than 50% of sequences can be difficult to detect. Highly divergent alignments can increase false positives. / 短于 20 nt 的错误及覆盖超过 50% 序列的错误可能难以识别；高度分化的比对可能增加误报。

**Q. When should TAPER be used? / 什么时候用 TAPER？**
Consider it for questionable alignments before CASTER, ASTRAL or IQ-TREE inference, especially when manual inspection is impractical. Confirm the filtering strategy with the user. / 比对质量存疑且难以人工检查时，可在 CASTER、ASTRAL 或 IQ-TREE 建树前考虑使用，并先与用户确认过滤策略。

---

## 7. Position within ASTER

```
Raw sequences -> MAFFT/MUSCLE alignment -> TAPER correction -> CASTER/ASTRAL/IQ-TREE inference
                                              ↓
                                        Better gene-tree inputs can improve species-tree inference.
```
