#!/bin/bash
# ============================================================
# L3-01b: TAPER Error Correction — aligned FASTA → corrected FASTA
# Two-dimensional outlier detection removes <3% data, catches 70-98% errors.
# Window sizes: 5, 9, 17nt (built-in, adapts to error length).
# Usage: bash align_taper.sh
# Requires: julia + TAPER.jl / TAPER_aggressive.jl in PATH
# Placeholders: {{...}}
# ============================================================
set -euo pipefail

INPUT_DIR="{{INPUT_DIR}}"              # aligned FASTA (from align_mafft.sh)
OUTPUT_DIR="{{OUTPUT_DIR}}"            # taper-corrected output
MAX_CONCURRENT={{MAX_CONCURRENT}}      # parallel, default 4
TAPER_MODE="{{TAPER_MODE}}"            # aggressive (CAPTUS default) | conservative
TAPER_CUTOFF={{TAPER_CUTOFF}}          # 3.0 (recommended; lower = stricter, removes more)
CONDA_ENV="{{CONDA_ENV}}"              # default aster_skill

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

mkdir -p "$OUTPUT_DIR"

if ! command -v julia &>/dev/null; then
    echo "WARN: julia not found — TAPER skipped, copying input"
    find "$INPUT_DIR" -maxdepth 1 -name "*.fasta" -exec cp {} "$OUTPUT_DIR/" \;
    echo "Copied: $(find "$OUTPUT_DIR" -maxdepth 1 -name '*.fasta' | wc -l) files"
    exit 0
fi

echo "========================================="
echo " L3-01b TAPER (mode=$TAPER_MODE, cutoff=$TAPER_CUTOFF, $MAX_CONCURRENT parallel)"
echo " Input:  $INPUT_DIR"
echo " Output: $OUTPUT_DIR"
echo "========================================="

# Select TAPER script: aggressive (matches CAPTUS default) or conservative
if [ "$TAPER_MODE" = "aggressive" ]; then
    TAPER_BIN=$(which TAPER_aggressive.jl 2>/dev/null || which TAPER.jl 2>/dev/null || echo "")
else
    TAPER_BIN=$(which TAPER.jl 2>/dev/null || echo "")
fi

if [ -z "$TAPER_BIN" ]; then
    echo "WARN: TAPER.jl not found — skipping, copying input"
    find "$INPUT_DIR" -maxdepth 1 -name "*.fasta" -exec cp {} "$OUTPUT_DIR/" \;
    echo "Copied: $(find "$OUTPUT_DIR" -maxdepth 1 -name '*.fasta' | wc -l) files"
    exit 0
fi

find "$INPUT_DIR" -maxdepth 1 -name "*.fasta" | parallel -j "$MAX_CONCURRENT" \
    "locus=\$(basename {} _aligned.fasta); locus=\${locus%_taper.fasta}; \
     if julia \"$TAPER_BIN\" {} -c $TAPER_CUTOFF > $OUTPUT_DIR/\${locus}_taper.fasta 2>/dev/null; then \
         echo \"  \${locus}: corrected\"; \
     else \
         cp {} $OUTPUT_DIR/\${locus}_taper.fasta && echo \"  \${locus}: copied (TAPER failed)\"; \
     fi"

n=$(find "$OUTPUT_DIR" -maxdepth 1 -name "*.fasta" | wc -l)
echo "TAPER: $n files → $OUTPUT_DIR/"
