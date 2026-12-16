# L3-01: Locus/CDS alignment and whole-genome alignment

Before a concrete analysis, follow the [Skill-wide user-confirmation rule](analysis-confirmation.md).
Confirm all task-required information/choices and the proposed parameter/resource
plan with the user first. Defaults, examples and discovered file values are not
confirmation. Reuse explicit confirmations that still apply; wait on unresolved
required items instead of deciding for the user.

**Layer**: L3 — Tree Building
**Input**: Per-locus FASTA from L2, or supplied genomes for the WGA branch
**Output**: Alignments → [L3-02-sequence-evaluate](pipeline-L3-02-sequence-evaluate.md) →
eligible `L3-03-concatenation/` or `L3-04-gene-trees/`

For assemblies, select among the [four genome routes](genome-phylogeny.md) first.
L3-01 handles coordinate alignment and [ROADIES](roadies.md) as separate entries.
The independent `wga_pipeline.py --step roadies` samples homologous loci and runs the
native species-tree workflow. It needs no guide and does not produce coordinate WGA.

L3-01 also owns **whole-genome alignment**, including Progressive Cactus and
HAL/coordinate-preserving export. L4-02 owns CASTER inference from evaluated
alignments, not construction of the WGA. Read the four genome routes in
[genome-phylogeny.md](genome-phylogeny.md), including the
FASTA+GFF → longest transcript → translated CDS → HOG → WGDI/SOI → single-copy/
family CDS chain. The MAFFT runner below handles loci/CDS. Independent
`wga_pipeline.py` stages implement repeat-library/softmask, [guide-tree preview and release](wga-guide-tree.md) for Cactus or MULTIZ/ROAST, Cactus alignment, HAL export
and mapped FASTA conversion; `wga_stage.sh` renders one stage. Read the
[WGA configuration and handoff contract](wga-workflow.md).
The same runner dispatches `--step audit` or `--step maffilter` to the WGA
quality gate. L3-02 uses native MafFilter AlnFilter2 for filtering. Coordinate
reuse stops handoff and requires export review. Conversion rechecks uniqueness.
No wLCS or custom MAF filter. For [physical windows](wga-windows.md)
use `wga_windows.py --step extract` after conversion. Render `wga_windows.sh`
for one stage per job. L3-02 compares profiles and exports a confirmed subset.
The 200/300 bp prefilter applies to unaligned loci, not whole chromosomes or
arbitrary raw MAF blocks. Mapping windows and existing WGA skip realignment,
while retaining their own validation/evaluation requirements.

For the confirmed OrthoFinder HOG/single-copy, SOI SOG/strict-subset and RNA-derived
coding-gene workflows, align **matched CDS**, with `SEQUENCE_TYPE=nt`; do not send
their protein evidence or whole transcripts here as alternatives. Require verified
upstream CDS/source maps, preserve unique gene/unit IDs and the sequence map for copy-aware
occupancy. Missing/mismatched CDS blocks that branch. The user confirmed
**protein-guided CDS alignment**, using **MAFFT L-INS-i by default**. Protein
guides are internal; final evaluation/tree input remains the projected real CDS.
Auto and other MAFFT methods remain explicit alternatives. Genetic codes and
resource plans still require task-specific confirmation. The user confirmed
retaining terminal and internal stop symbols/codons, without excluding sequences.

The formal order is sample-by-locus length prefilter here, alignment, then L3-02
suitability evaluation and trees. Run the prefilter before invoking an aligner.
Upstream `evaluate_inputs.tsv` rows with `requires_mafft=1` contain unaligned CDS,
not evaluated MSAs. The new runner consumes the verified prefilter handoff and
publishes aligned nucleotide `evaluate_inputs.tsv`; run L3-02 before inference.
Coordinate-aligned mapping windows with `requires_mafft=0` skip realignment and
enter L3-02 directly. A pending evaluation does not block needed alignment, but
does block L3-03/L3-04 tree inference.

The legacy `align_filter.sh` and the filtering step inside `align.sh` below are
whole-locus checks, not the new sample-by-locus evaluator. Their 300/80 settings
are not selected for the new route. Use individually confirmed alignment/masking/
trimming steps and preserve source/sample/column maps for L3-02; never treat a
legacy-filter success as a L3-02 pass. For CDS use the runner below, not the legacy
direct-DNA shell alignment route.

## Required length prefilter before alignment

Ask the user to select **200 bp (more permissive; exclude <200)** or **300 bp
(stricter; exclude <300)** before the first screen. There is no selected/default
threshold. The position of this initial screen is now confirmed: **before alignment**.
Confirm the effective-length definition too: `acgt` counts resolved A/C/G/T;
`iupac` also counts R/Y/S/W/K/M/B/D/H/V. Both exclude N, gap, ?, and X; invariant
bases count. Do not infer either definition or count padded reference span.

`prefilter_sequences.py` handles explicit **unaligned nucleotide loci**. Required
TSVs: `--loci` with `locus,path` (paths relative to that TSV), `--samples` with
the explicit `sample` cohort, and `--sequence-map` with `record_id,sample` and an
optional `locus` column. The map can include multiple copies per sample, which
are preserved when long enough and counted once for the four-sample floor.

Exclude only the short record at its locus; retain other samples' records.
Then exclude the locus from alignment if fewer than four distinct samples remain.
Never remove a sample globally or choose one family copy. Other sample-count
criteria are still user-specified; there is no inherited 80% cutoff. Source
FASTA, IDs, descriptions and retained sequence characters remain unchanged.

After confirming input scope, threshold, length basis, resources and output,
invoke Python from the configured execution-host runtime:

```text
prefilter_sequences.py --loci loci.tsv --samples samples.tsv --sequence-map sequence_map.tsv
  --min-length <confirmed 200 or 300> --length-basis <confirmed acgt or iupac>
  --output-dir prefilter
```

Use only `prefilter/per_locus/` (or the explicit paths in `alignment_inputs.tsv`)
as alignment input. The script writes per-record `sequence_decisions.tsv`,
`locus_report.tsv`, all-cohort `sample_report.tsv`/`sample_map.tsv`, retained
`sequence_map.tsv`, excluded short sequences/loci, input/code hashes and the plan.
Zero retained loci produces an empty handoff and exit 2: stop before alignment.
`--resume` requires identical inputs/code/parameters/output and intact files;
failed partial directories are retained. Run production workloads in the confirmed
compute allocation. No aligner, site trimming or full evaluation runs here.

Length-pass means only prefiltered alignment input. `evaluation_state=pending`
remains until L3-02 evaluation. After masking/trimming, recompute sequence/sample
statistics there; applying the same length threshold a second time requires an
explicit plan. The alignment runner supplies the typed pending handoff; L3-02 evaluates these inputs.
Coordinate-aligned mapping windows skip this unaligned-input script and realignment;
their initial length screen is handled on the already-aligned input in L3-02.

## Alignment runner and confirmed CDS route

`alignment_pipeline.py` requires a successful, intact prefilter directory, explicit
`--sequence-kind cds|nt`, dataset ID, pinned execution-host absolute MAFFT path/
version and CPU/concurrency settings. It rejects raw/unfiltered directories,
changed prefilter files and already-aligned mapping-window handoffs. `cds` always
uses protein guides; `nt` is for noncoding unaligned nucleotide loci. The default
`--method linsi` runs `--localpair --maxiterate 1000`. Alternatives: `auto`,
`ginsi`, `einsi`, `fftns1`, `fftns2`. No automatic method switch or MAGUS dependency.

CDS processing:

1. Require explicit per-sample translation tables in `--genetic-codes` TSV
   (`sample,genetic_code`); the existing confirmed upstream sample table may be
   reused. No inferred code 1. CDS must be ungapped, in-frame DNA. Internal and
   terminal stop codons are retained and reported. Context-dependent dual-coding
   tables need a separate adapter.
2. Translate these real CDS into protein guides, retaining every accepted gene
   ID/copy and its sample mapping. MAFFT aligns the guides, explicitly in amino-acid
   mode with `--anysymbol` so literal `*` is not dropped. Source DNA is not
   aligned independently or inferred from amino acids.
3. Project each non-gap guide residue back to the next original CDS codon;
   each protein gap becomes `---`. Validate exact IDs, residue order, equal
   lengths and lossless source-codon recovery. A tool failure or mismatch blocks
   publication for the dataset; no silent locus/sample skipping or frame repair.

CDS now defaults to `--terminal-stop retain`, following the user's confirmed
retention policy. Legacy `strip` is rejected with a migration message. All literal
`*` remain in saved protein guides and MAFFT alignments. Every non-gap guide
symbol projects to its original codon, including internal and terminal stops;
there is no separately appended terminal column or forced stop-column homology.
Removing alignment gaps must recover the full original CDS exactly. Stops do
not trigger truncation, gene exclusion or X/NNN masking.
Partial/ambiguous codons remain their actual source triplets; no DNA is invented.

Outputs include `alignments/*.fasta` (NT/CDS), internal `protein_inputs/` and
`protein_alignments/`, `cds_validation.tsv`, `codon_maps/*.json` with 1-based source
codon indices/null gaps, logs/commands, alignment statistics, sample/sequence maps
and `evaluate_inputs.tsv`. Rows declare `SEQUENCE_TYPE=nt`, `requires_mafft=0`,
`alignment_state=protein_guided_codon_aligned` (or `aligned` for noncoding NT),
`evaluation_state=pending`. No tree-ready `l3_inputs.tsv` is emitted.

Use the configured absolute Python/runtime paths and a compute allocation;
`--allow-local` is for small tests. `--threads` is the total CPU budget and
`--parallel-loci` bounds concurrent loci; each MAFFT gets floor(threads/parallel)
threads, at least one, without oversubscription. `--resume` requires matching
inputs, tool/code/parameter fingerprints and intact outputs in the same workspace.

This step does not mask or trim columns. For CDS, later masking/trimming must
preserve complete codons and their maps under a separately confirmed plan;
the legacy generic nucleotide trimmers must not silently break reading frames.

## Modular Scripts

Each step is an independent template — call from any node.

```
L2 per-locus FASTA
  │
  ├─[0] prefilter_sequences.py → prefilter/per_locus/ (sample-level length screen)
  │
  ├─[a] alignment_pipeline.py → alignments/ (CDS: protein guide → codon projection)
  │
  ├─[b] align_taper.sh    ──→ 02_taper/
  │
  ├─[c] align_clipkit.sh  ──→ 03_trimmed/
  ├─[d] align_trimal.sh   ──→ 03_trimmed/  (choose one)
  │
  └─[e] align_filter.sh   ──→ final output
```

### Full pipeline

```bash
prefilter_sequences.py → alignment_pipeline.py → confirmed codon-aware masking/trimming if needed → L3-02 evaluation
```

### Start from middle

```bash
# Already have aligned files from another tool
bash align_clipkit.sh   # with INPUT_DIR pointing to existing alignments
bash align_filter.sh    # with INPUT_DIR=03_trimmed/
```

## Scripts

| Script | Input | Output | Key placeholder | Default |
|------|------|------|------|:---:|
| `prefilter_sequences.py` | Explicit unaligned NT loci + cohort/sequence maps | Length-screened `per_locus/` + decisions | `--min-length`, `--length-basis` | Both required; no default |
| `alignment_pipeline.py` | Verified prefilter handoff | NT/CDS alignments + pending evaluation rows | `--sequence-kind`, codes/stop policy for CDS, tools/resources | L-INS-i; CDS uses protein guides |
| `align_mafft.sh` (legacy generic) | `{{INPUT_DIR}}/*.fasta` | `*_aligned.fasta` | `MAFFT_MODE` | `--localpair --maxiterate 1000` |
| `align_taper.sh` | `*_aligned.fasta` | `*_taper.fasta` | `TAPER_MODE` (aggressive) / `TAPER_CUTOFF` (3.0) |
| `align_clipkit.sh` | aligned or taper `.fasta` | `*_trimmed.fasta` | `CLIPKIT_MODE` | `smart-gap` |
| `align_trimal.sh` | aligned or taper `.fasta` | `*_trimmed.fasta` | `TRIMAL_MODE` | `-automated1` |
| `align_filter.sh` | trimmed `.fasta` | filtered `.fasta` | `MIN_LENGTH` / `TOTAL_TAXA` / `MIN_TAXON_OCCUPANCY` | 300 nt or 100 aa / analysis species count / 80% |

For explicitly confirmed legacy use, the old whole-locus filter has starting
values of 300 aligned nt columns (100 aa for proteins) and 80% taxon occupancy;
it converts the chosen occupancy to a sample count by rounding up. These are
neither the new prealignment record-length rule nor selected L3-02 thresholds.

`align_mafft.sh` and `align_filter.sh` accept `.fa`, `.faa`, `.fasta`, and `.fna`. The filter delegates FASTA parsing to `validate_alignments.py`: every accepted locus must have unique IDs, equal sequence lengths, no `*`, sufficient aligned length, and sufficient non-gap/non-`?` taxa. It writes a per-locus `filter_report.tsv` and copies rejected inputs to `rejected/`; source alignments are not modified.

### Target-recovery copy-aware input

L2-02 publishes one row per mode in l3_inputs.tsv. Use that fasta_dir as alignment input,
preserve every FASTA ID, and process modes separately. For family modes, set
`SEQUENCE_MAP=/persistent/run/dataset/sequence_map.tsv` when running align_filter.sh
or the full align.sh. The validator maps record_id to sample and counts distinct samples
with non-empty sequences; multiple copies from one sample count once. Unknown IDs or
conflicting mappings fail validation. TOTAL_TAXA equals the handoff's expected_taxa,
which counts analysis samples; taxon annotations do not automatically collapse individuals.
Without a map, occupancy continues to count FASTA IDs, suitable only when IDs already
represent the intended sampling units. Keep the mapping for downstream multi-copy trees.

The full align.sh writes accepted files to 04_filtered and preserves 03_trimmed sources.
The same length/occupancy checks and filter_report.tsv apply to both filter entry points.

### BUSCO marker handoff

L2-03 l3_inputs.tsv records the actual sequence_type, expected_taxa, min_length and
gene_tree_entry. Use its per-locus directory and preserve sample IDs; set TOTAL_TAXA
to the full expected cohort, including missing sequences at individual loci. Nucleotide
markers use 300 nt; generic protein parsing below uses 100 aa. For the confirmed
coding-marker workflow, a protein export marked blocked_requires_CDS remains
diagnostic and does not enter alignment/tree inference. Obtain native or validated
matching CDS and export a nucleotide dataset first; do not relabel amino acids
as nucleotide data or infer CDS by reverse translation.

## TAPER Parameters

| Parameter | Default | Description |
|------|:---:|------|
| `TAPER_MODE` | aggressive | `aggressive` (CAPTUS default, `TAPER_aggressive.jl`) or `conservative` (`TAPER.jl`) |
| `TAPER_CUTOFF` | 3.0 | Significance threshold; lower = stricter (removes more) |

TAPER removes <3% of data while detecting 70-98% of alignment errors. Uses three adaptive window sizes (5, 9, 17nt) for short and long errors. Default cutoff 3.0 matches CAPTUS recommendation. Conservative mode removes ~0.2% of sequences; aggressive mode removes slightly more with higher error detection.

## trimAl vs ClipKIT

| | trimAl | ClipKIT |
|------|------|------|
| Script | `align_trimal.sh` | `align_clipkit.sh` |
| CAPTUS use | — | default |
| Modes | 3 | 11 |
| Use case | conservative | smart gap removal |

## Checkpoint

The validator accepts `--sequence-type nt|aa`; shells forward optional
`SEQUENCE_TYPE=nt|aa`. Without it, `.faa` is protein and other suffixes default to
nucleotide. Declare protein `.fasta` explicitly. N is missing for nucleotides but
valid asparagine for proteins; X is missing in both.

L2-04 now exports `reference_coordinate_unfiltered` windows pending
L3-02 evaluation; do not send them directly to gene-tree inference or replace that
evaluation with this legacy filter. After L3-02 publishes evaluated alignments,
`requires_mafft=0` means skip MAFFT/realignment. Preserve equal lengths, sample maps
and regenerated column-to-reference BEDs. Full-N nucleotide rows do not
count as observed taxa. Additional column trimming must propagate the coordinate
map rather than relabel the original BED as if columns were unchanged.

```bash
conda activate aster_skill
which mafft clipkit trimal
ls {{INPUT_DIR}}/*.fasta | wc -l
```
