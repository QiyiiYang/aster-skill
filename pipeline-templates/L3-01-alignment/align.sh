#!/bin/bash
# ============================================================
# L3-01: All-in-one wrapper — chains modular scripts (a→b→c/d→e)
# Prefer individual scripts (align_mafft.sh etc.) for checkpointed re-entry.
# Placeholders: {{...}}
# ============================================================
set -euo pipefail

INPUT_DIR="{{INPUT_DIR}}"              # per-locus FASTA files
OUTPUT_DIR="{{OUTPUT_DIR}}"            # trimmed alignments output
THREADS={{THREADS}}                    # total CPU threads
MAX_CONCURRENT={{MAX_CONCURRENT}}      # parallel loci (≤ THREADS, default 4)
CONDA_ENV="{{CONDA_ENV}}"              # conda environment name
MAFFT_MODE="{{MAFFT_MODE}}"            # default: --localpair --maxiterate 1000; alternatives explicit

# ---- Trimming choices ----
TRIMMER="{{TRIMMER}}"                  # clipkit (CAPTUS default) | trimal
TRIMAL_MODE="{{TRIMAL_MODE}}"          # -automated1 (default) | -gt 0.5 | -gt 0.8 -st 0.001
CLIPKIT_MODE="{{CLIPKIT_MODE}}"        # smart-gap (default) | gappy | kpic-smart-gap | kpic-gappy | kpi-smart-gap
TAPER_ENABLED="{{TAPER_ENABLED}}"      # yes (CAPTUS default) | no
TAPER_CUTOFF={{TAPER_CUTOFF}}          # 3.0 (CAPTUS default, lower = more aggressive)
MIN_LENGTH={{MIN_LENGTH}}              # alignment columns: default 300 nt or 100 aa
TOTAL_TAXA={{TOTAL_TAXA}}              # number of species represented in the analysis
MIN_TAXON_OCCUPANCY={{MIN_TAXON_OCCUPANCY}}  # minimum taxon occupancy percentage (default 80)

# ---- Validate ----
if [ "$TRIMMER" != "clipkit" ] && [ "$TRIMMER" != "trimal" ]; then
    echo "ERROR: TRIMMER must be 'clipkit' or 'trimal', got: $TRIMMER"; exit 1
fi
if [ "$TAPER_ENABLED" != "yes" ] && [ "$TAPER_ENABLED" != "no" ]; then
    echo "ERROR: TAPER_ENABLED must be 'yes' or 'no', got: $TAPER_ENABLED"; exit 1
fi
[ "$MAX_CONCURRENT" -gt 0 ] || { echo "ERROR: MAX_CONCURRENT must be > 0"; exit 1; }
[ "$TOTAL_TAXA" -gt 0 ] || { echo "ERROR: TOTAL_TAXA must be > 0"; exit 1; }
[ "$MIN_TAXON_OCCUPANCY" -gt 0 ] && [ "$MIN_TAXON_OCCUPANCY" -le 100 ] || { echo "ERROR: MIN_TAXON_OCCUPANCY must be 1-100"; exit 1; }
MIN_COVERAGE=$(( (TOTAL_TAXA * MIN_TAXON_OCCUPANCY + 99) / 100 ))

# ---- Conda bootstrap ----
# Resolve bundled resources independently of the working/job directory.
if [[ -z "${ASTER_SKILL_ROOT:-}" ]]; then
    # ASTER_SKILL_ROOT_DEFAULT
    ASTER_SKILL_ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd -P)"
fi
if [[ ! -r "$ASTER_SKILL_ROOT/SKILL.md" || ! -r "$ASTER_SKILL_ROOT/pipeline-templates/env/conda_init.sh" ]]; then
    echo "ERROR: invalid ASTER_SKILL_ROOT: $ASTER_SKILL_ROOT; set it to the Skill installation on this execution host" >&2
    exit 1
fi
export ASTER_SKILL_ROOT
source "$ASTER_SKILL_ROOT/pipeline-templates/env/conda_init.sh"
conda activate "$CONDA_ENV" 2>/dev/null

# ---- Thread allocation ----
TJ=$((THREADS / MAX_CONCURRENT))
[ "$TJ" -lt 2 ] && TJ=2

# ---- Directories ----
ALIGN_DIR="${OUTPUT_DIR}/01_aligned"
TAPER_DIR="${OUTPUT_DIR}/02_taper"       # only if TAPER_ENABLED=yes
TRIMMED_DIR="${OUTPUT_DIR}/03_trimmed"
mkdir -p "$ALIGN_DIR" "$TRIMMED_DIR"
[ "$TAPER_ENABLED" = "yes" ] && mkdir -p "$TAPER_DIR"

echo "========================================="
echo " L3-01 Alignment — MAFFT → TAPER → $TRIMMER"
echo " Started: $(date)"
echo " Input:   $INPUT_DIR (per-locus FASTA files)"
echo " Threads: $THREADS ($MAX_CONCURRENT parallel x $TJ cores)"
echo " TAPER:   $TAPER_ENABLED (cutoff $TAPER_CUTOFF)"
echo " Trimmer: $TRIMMER ($([ "$TRIMMER" = "clipkit" ] && echo "$CLIPKIT_MODE" || echo "$TRIMAL_MODE"))"
echo "========================================="

# ---- Verify tools ----
for tool in mafft parallel; do
    which "$tool" &>/dev/null || { echo "ERROR: $tool not found"; exit 1; }
done
if [ "$TAPER_ENABLED" = "yes" ]; then
    which julia &>/dev/null || echo "[WARN] julia not found, TAPER will be skipped"
fi
if [ "$TRIMMER" = "clipkit" ]; then
    which clipkit &>/dev/null || { echo "ERROR: clipkit not found"; exit 1; }
else
    which trimal &>/dev/null || { echo "ERROR: trimal not found"; exit 1; }
fi

# ==========================================
# Stage 1: MAFFT alignment (per locus, parallel)
# ==========================================
echo "[1] Aligning $(ls "$INPUT_DIR"/*.fasta 2>/dev/null | wc -l) loci..."

ls "$INPUT_DIR"/*.fasta | parallel -j $MAX_CONCURRENT \
    "locus=\$(basename {} .fasta); \
     mafft $MAFFT_MODE --thread $TJ {} > $ALIGN_DIR/\${locus}_aligned.fasta 2>/dev/null && \
     echo \"  \${locus}: OK\" || echo \"  \${locus}: FAILED\""

n_aligned=$(ls "$ALIGN_DIR"/*.fasta 2>/dev/null | wc -l)
echo "  Aligned: $n_aligned loci"

# ==========================================
# Stage 2: TAPER error correction (optional, CAPTUS default)
# ==========================================
TAPER_OUT="$ALIGN_DIR"   # if TAPER disabled, trim from raw alignments
if [ "$TAPER_ENABLED" = "yes" ] && command -v julia &>/dev/null; then
    echo "[2] TAPER correction (cutoff $TAPER_CUTOFF)..."

    ls "$ALIGN_DIR"/*.fasta | parallel -j $MAX_CONCURRENT \
        "locus=\$(basename {} _aligned.fasta); \
         julia \$(which TAPER.jl 2>/dev/null || echo 'TAPER.jl') \
            -i {} -o $TAPER_DIR/\${locus}_taper.fasta \
            -t $TAPER_CUTOFF 2>/dev/null && \
         echo \"  \${locus}: corrected\" || (cp {} $TAPER_DIR/\${locus}_taper.fasta && echo \"  \${locus}: skipped\")"
    TAPER_OUT="$TAPER_DIR"
    echo "  TAPER done."
else
    echo "[2] TAPER disabled (use --disable_taper in CAPTUS)"
fi

# ==========================================
# Stage 3: Trimming (ClipKIT or trimAl)
# ==========================================
echo "[3] Trimming with $TRIMMER..."

if [ "$TRIMMER" = "clipkit" ]; then
    ls "$TAPER_OUT"/*.fasta | parallel -j $MAX_CONCURRENT \
        "locus=\$(basename {}); \
         out=$TRIMMED_DIR/\${locus%_aligned.fasta}_trimmed.fasta; \
         out=\${out%_taper.fasta}_trimmed.fasta; \
         clipkit {} -m $CLIPKIT_MODE -o \$out 2>/dev/null && \
         echo \"  \${locus}: trimmed\" || echo \"  \${locus}: FAILED\""
else
    ls "$TAPER_OUT"/*.fasta | parallel -j $MAX_CONCURRENT \
        "locus=\$(basename {}); \
         out=$TRIMMED_DIR/\${locus%_aligned.fasta}_trimmed.fasta; \
         out=\${out%_taper.fasta}_trimmed.fasta; \
         trimal -in {} -out \$out $TRIMAL_MODE 2>/dev/null && \
         echo \"  \${locus}: trimmed\" || echo \"  \${locus}: FAILED\""
fi

n_trimmed=$(ls "$TRIMMED_DIR"/*.fasta 2>/dev/null | wc -l)
echo "  Trimmed: $n_trimmed loci"

# ==========================================
# Stage 4: Quality filter
# ==========================================
echo "[4] Quality filtering..."

FILTERED_DIR="$OUTPUT_DIR/04_filtered"
filter_args=(--input "$TRIMMED_DIR" --output "$FILTERED_DIR" --min-length "$MIN_LENGTH" --total-taxa "$TOTAL_TAXA" --min-occupancy "$MIN_TAXON_OCCUPANCY")
[[ -z "${SEQUENCE_MAP:-}" ]] || filter_args+=(--sequence-map "$SEQUENCE_MAP")
[[ -z "${SEQUENCE_TYPE:-}" ]] || filter_args+=(--sequence-type "$SEQUENCE_TYPE")
python "$ASTER_SKILL_ROOT/pipeline-templates/L3-01-alignment/validate_alignments.py" "${filter_args[@]}"
n_final=$(find "$FILTERED_DIR" -maxdepth 1 -name '*.fasta' -type f | wc -l)

echo ""
echo "========================================="
echo " ALL DONE $(date)"
echo "  Aligned:  $ALIGN_DIR/ ($n_aligned loci)"
[ "$TAPER_ENABLED" = "yes" ] && echo "  TAPER:    $TAPER_DIR/"
echo "  Legacy-filtered: $FILTERED_DIR/ ($n_final loci) → L3-02 evaluation still required"
echo "========================================="
