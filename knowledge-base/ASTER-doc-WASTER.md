# WASTER for de novo inference from reads

> The [branch-length workflow](../references/waster-branch-lengths.md) applies to all WASTER tree routes as of 2026-12-11. Confirm the engine, model and SNP treatment. Complete a fixed-topology ML fit with IQ-TREE or RAxML-NG before reporting success. The `waster_branchlength` example below is historical.

See the [QC workflow](../references/waster-workflow.md). Run mode 3 separately for each query against the same DB. Append all query SNP rows to the high_q matrix, then run `mode 4 -C -c high_q.nw` once. Reference genomes are tips. In the reviewed source, `-C` sets r=1/s=0. Missing tips enter in randomized order and are placed greedily in a growing tree. Record the seed and order.

## 1. Overview

WASTER uses k-mers to find variable sites without assembly or prior alignment. The notes describe shallow relationships within genera or families, successful trials at 1.5× and performance comparable to alignment-based methods at 5×. Those coverage examples depend on the data.

## 2. Reference

### WASTER
- **Title** WASTER: Practical de novo Phylogenomics from Low-coverage Short Reads
- **Authors** Chao Zhang, Rasmus Nielsen
- **Journal** Molecular Biology and Evolution, 2026
- **DOI** https://doi.org/10.1093/molbev/msag073

## 3. Inputs and outputs

- Supply one or more FASTQ files per species, typically Illumina short reads. The recorded k-mer length is odd (k=19).
- High depth may require substantial memory and time. The historical notes suggested trials around 5 GB or 10×. Confirm any subsampling plan first.
- Outputs include a Newick topology and a variable-site matrix (`.snps.fa`). Review ascertainment before downstream CASTER-site or IQ-TREE use. Verify the actual output naming convention.

## 4. Command examples

```bash
# Use the input table required by the installed version
waster -i reads_list.txt -o output_prefix -t 20
# Historical example for an individual input
waster -i reads.fq -o tree_output -t 8
# Historical branch-length executable
waster_branchlength -i output.snps.fa -C -c output_tree.nwk -o output.branchlength --mode 4 -t 8
# Guide topology for Progressive Cactus followed by CASTER
waster -i reads_list.txt -o waster_out -t 20
```

The recorded help specifies a species and FASTQ path separated by a tab. `-o` names the output, `-t` controls threads and `--mode 4` starts with an existing SNP matrix.

## 5. Principles and recorded benchmarks

### Variant discovery

1. Enumerate odd-length k-mers on both strands.
2. Group by the k−1 flanking bases after excluding the middle base.
3. Look for differences in the central base across species. Within-sample conflicts can reflect heterozygosity, paralogy or errors and may yield N. Invariant patterns contribute no SNPs.
4. Score the variable nucleotide matrix using the site-based approach.

Unknown read orientation motivates T92 strand symmetry (A=T, C=G) in place of asymmetric base frequencies. Review possible bias when that assumption fails.

### SR201 simulation with recombination and 201 species

| Method | Mean erroneous branches | Relative speed in the notes |
|---|---:|---|
| CASTER-site on true alignment | 2.6 | Fastest |
| WASTER (5× reads) | 3.9 | Baseline |
| SVDQuartets | 4.7 | WASTER 3.7× faster |
| RAxML-ng concatenation | 5.1 | WASTER 5.1× faster |
| Mash | ~15 | Slower |
| Skmer | ~15 | Slower |

The notes also record a separate 4.2 versus 3.9 comparison (<10% difference), a diploidy test (p≈0.11) and higher RAxML-ng error under strong ILS (Nₑ×10, p<10⁻¹⁵). These figures apply to their respective comparisons.

### Empirical examples

| Dataset | Species | Input | Recorded result |
|---|---:|---|---|
| Niviventer | 18 | 1.5× (3.75 Gbp) | Matched published tree |
| Nymphalidae | 35 | 2 Gbp | Three splits differed |
| Betula | 22 | RAD-seq (0.3–3 Gbp) | One split differed, possible introgression |
| Anolis | 11 | 1.5× (2.25 Gbp) | Matched published tree |
| Mandarin fish | 4 | 2× (1.5 Gbp) | Tree recovered |
| Tricholomopsis | 5 | 1 Gbp | Tree recovered |

### Assembly inputs for guide trees

Uncompressed genome FASTA can contribute to mode 2 discovery. FASTA alone does not skip k-mer processing in the implementation reviewed on 2026-12-03. Mode 4 starts from SNPs. Historical examples include 28 primates (published tree with 100% support) and 173 songbirds (17/173 splits different, with Skmer missing 64/170).

### Limitations

Simulated whole-genome and tandem duplications had little effect in the reported settings. Short duplications with point mutations could add ~1.5 erroneous branches through spurious variable sites. Strand bias, loss of heterozygous information, low mutation rates, short inputs (≤2 Mbp) and deep divergence can affect performance. Mash may perform better below 1×. Branch-length estimation and gene-flow detection were described as future work in the original notes.

### Recorded CLI help (v1.25.2.5)

```
waster [ --ARG_NAME ARG_VALUE ... ] input_file
-R    --moreround        Preset                       More rounds (r=16 s=16)
-C    --scoring          Preset                       Scoring only (r=1 s=0)
-t    --thread           Integer 1                    Number of threads
-o    --output           String  <stdout>             Output species tree
-u    --support          Integer 1                    0-2 output detail
-i    --input            String  <last arg>           Species+TAB+FASTQ list
-a    --mapping          String                       Individual→species mapping
-c    --constraint       String                       Constraint tree
-g    --guide            String                       Guide trees
-r    --round            Integer 4                    Placement rounds
-s    --subsample        Integer 4                    Subsampling rounds
      --mode             Integer 1                    1:full, 2:patterns only, 3:SNPs only, 4:from SNPs
      --qcs              Integer 30                   SNP base quality threshold
      --qcn              Integer 20                   Non-SNP base quality threshold
      --consensus        Integer 25000000             Consensus profiles for SNPs
      --pattern          Integer 500000000            Frequent k-mer patterns
      --sampled          Integer 16                   Max sampled species for patterns
      --continue         String                       Resume from patterns file
      --length           String  SULength             SULength/CULength
      --root             String                       Root at species
```

The recorded run required >32 GB and temporary disk for SNPs. Check resources per dataset. The historical branch-length executable did not account for ILS.

## 6. FAQ

**EN — Why does WASTER use T92 instead of F84?** Unknown strand orientation motivates A=T and C=G. Strong strand bias can violate this approximation.

**中文 — 为什么 WASTER 用 T92 模型而非 F84？** 链方向未知，因此采用 A=T、C=G 的近似。强链偏倚可能违反该假设。

**EN — Are WASTER and wASTRAL the same?** WASTER starts from reads or assemblies. wASTRAL weights gene trees using support and/or branch lengths.

**中文 — WASTER 和 wASTRAL 是一回事吗？** WASTER 从 reads 或组装开始。wASTRAL 根据支持度和／或枝长对基因树加权。

**EN — Can I use deeply sequenced samples?** Check memory and runtime first. The historical 5 GB or 10× example is a pilot scale. Confirm any downsampling.

**中文 — 深层测序能跑吗？** 先检查内存和运行时间。历史示例中的 5 GB 或 10× 是试验规模。降采样需先确认。

**EN — How do I save the tree?** Use `-o` to specify the output and verify the saved Newick.

**中文 — 怎么输出树？** 用 `-o` 指定输出并检查保存的 Newick。

**EN — Can WASTER date a tree?** It supplies a topology. The current workflow fits ML lengths on that topology. Dating with BEAST still needs an appropriate clock and calibration.

**中文 — WASTER 能定年吗？** 它提供拓扑，当前流程在固定拓扑上拟合 ML 枝长。使用 BEAST 定年还需合适的时钟和校准。

**EN — How should I handle a large SNP matrix?** For the historical 59 × 22M example, prefer a fixed-topology fit such as IQ-TREE `-te` over arbitrary truncation. Confirm SNP ascertainment treatment.

**中文 — WASTER 得到的 SNP 矩阵怎么精简？** 以历史 59 × 22M 矩阵为例，优先采用 IQ-TREE `-te` 等固定拓扑拟合，避免随意截短。先确认 SNP 取样偏差的处理方式。

**EN — Which datasets are suitable?** Shallow relationships, low-coverage reads, datasets lacking a good reference and Cactus guide-tree preparation are potential uses.

**中文 — 适合什么数据？** 可考虑近缘类群、低覆盖度 reads、缺少优质参考的数据，或为 Cactus 准备引导树。

## 7. Workflow

Reads or assemblies → WASTER topology → fixed-topology ML lengths. When a genome alignment is needed, review the guide topology before Progressive Cactus and CASTER. Dating is a separate analysis.
