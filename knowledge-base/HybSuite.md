# HybSuite — Integrated Pipeline for Hybrid Capture Phylogenomics

**Reference:** Liu Y-X, Lu Z-J, Omollo WO, Wang M-M, Zhang L-G, Xiong T, Wang X-Q, Wang Y-Y, Sun M. 2026. HybSuite: An integrated pipeline for hybrid capture phylogenomics from reads to trees. *Applications in Plant Sciences* 14(3): e70059. DOI: 10.1002/aps3.70059

**GitHub:** https://github.com/Yuxuanliu-HZAU/HybSuite

**Documentation:** https://yuxuanliu-hzau.github.io/HybSuite.docs/

**Lab** Sun's Lab, Huazhong Agricultural University

---

## What it does

HybSuite is a Bash-based integrated pipeline that takes raw Hyb-Seq reads and produces phylogenetic trees in a single run. Built upon HybPiper 2 for core assembly, it wraps the entire workflow: SRA download → adapter trimming → assembly → paralog detection → alignment → species tree inference.

Seven paralog-handling methods are available: HRS (HybPiper Retrieved Sequences), RLWP (Remove Loci With Paralogues), LS (Largest Subtree), MI (Maximum Inclusion), MO (Monophyletic Outgroups), RT (Rooted Tree), and 1to1 (1:1 orthologs).

Three tree inference modes: concatenation (IQ-TREE 2 / RAxML / RAxML-NG) or coalescent summary (ASTRAL-IV / wASTRAL / ASTRAL-Pro3).

## Four-stage workflow

```
Stage 1: NGS dataset construction (SRA download + trim)
Stage 2: Data assembly + paralog detection (HybPiper 2 + paralog_retriever)
Stage 3: Paralog handling + alignment (7 methods → MAFFT → trimAl)
Stage 4: Species tree inference (IQ-TREE concatenation or ASTRAL)
```

Can run all 4 stages at once (`full_pipeline`) or individually.

## Key features

1. **End-to-end**: raw reads → species tree in one command
2. **Auto SRA download**: provide accession numbers, HybSuite downloads from NCBI
3. **Modular**: individual stages can be run independently; pre-assembled data can be injected at any stage
4. **Built-in paralog filtering**: 7 methods, including PhyloPyPruner-based and ParaGone-based approaches
5. **Customizable filtering**: loci and samples can be filtered by coverage thresholds
6. **Visualization**: built-in heatmaps for paralog distribution and locus recovery; phyparts pie charts for gene-species tree conflict
7. **Both concatenation and coalescent**: user chooses the method

## Performance

- Validated on Elaeagnaceae family with Angiosperms353 probes
- Also tested with Arabidopsis100 single-copy nuclear loci
- Compared favorably against HybPiper 2 and CAPTUS for end-to-end workflow simplicity

## Comparison with other tools

| Feature | HybSuite | HybPiper 2 | CAPTUS |
|---------|:---:|:---:|:---:|
| Raw reads → species tree | ✅ one command | ❌ needs manual stitching | ✅ modular pipeline |
| SRA auto-download | ✅ | ❌ | ❌ |
| Paralog handling methods | 7 methods | 1 (paralog_retriever) | Built-in at alignment step |
| Concatenation support | ✅ IQ-TREE/RAxML/RAxML-NG | ❌ external | ❌ external |
| Coalescent support | ✅ ASTRAL-IV/wASTRAL/Pro3 | ❌ external | ❌ external |
| Data types beyond Hyb-Seq | Limited (WGS, RNA-seq "allowed") | Hyb-Seq only | ✅ multi-type (skimming, RNA-seq, WGS) |
| Visualization | ✅ built-in | ❌ | HTML reports |

## Relevance to ASTER

HybSuite directly integrates ASTRAL-IV, wASTRAL, and ASTRAL-Pro3 as its coalescent species tree inference options. It is the most "ASTER-native" upstream pipeline — the user selects `--tree_method astral` and HybSuite handles everything upstream, then invokes ASTRAL for the final species tree.

Primary use case: plant phylogenomics with Angiosperms353 or custom probe sets, especially for users who want minimal command-line interaction (one command end-to-end).

Limitation relative to CAPTUS: HybSuite is primarily designed for target capture / Hyb-Seq data; CAPTUS handles a broader range of mixed data types (genome skimming, RNA-seq, high-depth WGS) within a single analysis.
