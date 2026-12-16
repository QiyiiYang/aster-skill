#!/bin/bash
# ============================================================
# L3-01c: ClipKIT Trimming — aligned/taper FASTA → trimmed FASTA
# Usage: bash align_clipkit.sh
# Placeholders: {{...}}
# ============================================================
set -euo pipefail

INPUT_DIR="{{INPUT_DIR}}"              # aligned FASTA (from align_mafft or align_taper)
OUTPUT_DIR="{{OUTPUT_DIR}}"            # trimmed output
MAX_CONCURRENT={{MAX_CONCURRENT}}      # parallel, default 4
CLIPKIT_MODE="{{CLIPKIT_MODE}}"        # smart-gap (default) | gappy | kpic-smart-gap | kpic-gappy | kpi-smart-gap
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
which clipkit &>/dev/null || { echo "ERROR: clipkit not found"; exit 1; }

echo "========================================="
echo " L3-01c ClipKIT ($CLIPKIT_MODE, $MAX_CONCURRENT parallel)"
echo " Input:  $INPUT_DIR"
echo " Output: $OUTPUT_DIR"
echo "========================================="

find "$INPUT_DIR" -maxdepth 1 -name "*.fasta" | parallel -j "$MAX_CONCURRENT" \
    "locus=\$(basename {}); \
     name=\${locus%_aligned.fasta}; name=\${name%_taper.fasta}; \
     clipkit {} -m $CLIPKIT_MODE -o $OUTPUT_DIR/\${name}_trimmed.fasta > /dev/null 2>&1 && \
     echo \"  \${name}\" || echo \"  \${name} FAILED\""

n=$(find "$OUTPUT_DIR" -maxdepth 1 -name "*.fasta" | wc -l)
echo "Trimmed: $n loci → $OUTPUT_DIR/"
