# GeneMiner2 — UCE-Optimized Target Capture Recovery

**Reference:** Yu XY, Tang ZZ, Zhang Z, Song YX, He H, Shi Y, Hou JQ, Yu Y. 2026. GeneMiner2: Accurate and automated recovery of genes from genome-skimming data. *Molecular Ecology Resources* 26: e70111. DOI: 10.1111/1755-0998.70111

**GitHub:** https://github.com/GUIBA-EX/GeneMiner2

**Predecessors:** GeneMiner (Xie et al. 2024), Easy353 (Zhang et al. 2022)

---

## What it does

GeneMiner2 is a CLI tool for reference-guided recovery of targeted markers from NGS reads. It is the enhanced successor to GeneMiner and Easy353. Designed primarily for target capture and UCE data, with a specific **UCE assembly mode** that preserves longer flanking regions rather than trimming back to short probe/reference intervals.

Input: paired-end FASTQ + per-locus reference FASTA files → Output: phyluce-compatible contig files + HybPiper-style statistics.

---

## Key features

### UCE-optimized assembly
- **Mate retention**: In UCE mode, if either mate of a paired-end read passes locus filtering, the entire pair is retained — providing more information for flanking region extension beyond short baits.
- **Density-ratio rollback**: Prevents overly long but poorly supported contigs. If `density_ratio < 0.5` (adjustable), automatically rolls back to the first-round assembly.
- **Contig guardrails**: Default rejection of contigs >5000 bp; contigs ≥1000 bp require minimum read density ≥0.003.
- **No trimming to bait length**: Unlike standard HybPiper behavior, UCE mode does not trim contigs back to the short reference/bait interval — prefers longer candidates still supported by reads.

### Performance
- **Rust reimplementation** of the secondary read filter step (`rust/main_refilter_new/`), auto-detected if `cargo` is available, falling back to Python-with-PyInstaller if not.
- **Adaptive k-mer sizing**: `-sb unlimited -ka 0 --min-ka 17 --max-ka 31` for UCE data.

### Compatibility
- Output contigs organized in `uce_contigs/` directory — phyluce-compatible
- HybPiper-style statistics via `stats` subcommand
- AliFilter integration for alignment filtering (alternative to trimAl)
- Reference k-mer index caching (`--reuse-reference-cache`)

---

## Installation

Not a pip/conda package. Build from source:

```bash
git clone https://github.com/GUIBA-EX/GeneMiner2.git
cd GeneMiner2
make                    # auto-detects cargo for Rust; falls back to PyInstaller
cli/geneminer2          # entry point
```

---

## Workflow

### 1. Prepare inputs

**Sample list** (`samples.tsv`, tab-separated):
```
Sample_A    /path/to/Sample_A_R1.fq.gz    /path/to/Sample_A_R2.fq.gz
Sample_B    /path/to/Sample_B_R1.fq.gz    /path/to/Sample_B_R2.fq.gz
```

**Reference directory**: one FASTA per locus
```
references/
  uce-0001.fasta
  uce-0002.fasta
  ...
```

### 2. UCE assembly

```bash
cli/geneminer2 -f samples.tsv -r references/ -o output/ \
  --assembly-mode uce \
  --uce-rescue-reads \
  -sb unlimited -ka 0 --min-ka 17 --max-ka 31 -e 1
```

### 3. Statistics

```bash
cli/geneminer2 stats -f samples.tsv -r references/ -o output/ --stats-no-heatmap
```

### 4. Downstream
```
uce_contigs/ → phyluce match_contigs → MAFFT → IQ-TREE → ASTRAL
```

---

## Output summary

| File | Content |
|------|------|
| `uce_assembly_summary.csv` | Per-sample per-locus assembly status, contig length, read support span, read density |
| `uce_rescue_summary.csv` | Rescue before/after comparison, density ratio, rollback status |
| `uce_contigs/` | phyluce-compatible per-sample contig FASTA files |
| `contigs_all_low/` | Low-support extended candidates (retained for inspection) |
| `uce_stats.tsv` | Per-sample recovery statistics |
| `uce_locus_stats.tsv` | Per-locus recovery statistics |
| `uce_recovery_heatmap.png` | Recovery heatmap (requires pandas/seaborn/matplotlib) |

---

## Comparison with other tools

| Feature | GeneMiner2 | HybPiper | CAPTUS | phyluce |
|------|:---:|:---:|:---:|:---:|
| UCE assembly mode | ✅ Native | ❌ (trim to bait) | ❌ (generic DNA mode) | ✅ (via Trinity/SPAdes) |
| Flanking region retention | ✅ Long (read-supported) | ❌ Trimmed | Partial | Varies by assembler |
| Rust acceleration | ✅ | ❌ | ❌ | ❌ |
| phyluce compatible output | ✅ | ❌ | ❌ | ✅ N/A |
| Density-based QC | ✅ | ❌ | ❌ | ❌ |
| K-mer adaptive | ✅ | N/A | N/A | Per assembler |
| Install complexity | Build from source | conda/pip | conda | conda |

---

## Relevance to ASTER

GeneMiner2 fills a specific niche: high-quality UCE contig assembly with maximal flanking region retention. For the ASTER pipeline:

```
raw reads → GeneMiner2 (UCE mode) → phyluce match_contigs → MAFFT → IQ-TREE → ASTRAL
```

The longer flanking regions produced by GeneMiner2 directly benefit downstream ASTRAL analysis — more informative sites in gene alignments → better gene trees → more accurate species tree.

It is particularly valuable for UCE datasets with short baits (120bp typical) on divergent taxa, where standard assemblers may truncate contigs and lose phylogenetic signal in flanking regions.
