#!/bin/bash
# ============================================================
# L3-01a: MAFFT Alignment — per-locus FASTA → aligned FASTA
# Usage: bash align_mafft.sh
# Placeholders: {{...}}
# ============================================================
set -euo pipefail

INPUT_DIR="{{INPUT_DIR}}"              # per-locus FASTA (.fa/.faa/.fasta/.fna)
OUTPUT_DIR="{{OUTPUT_DIR}}"            # aligned output
THREADS={{THREADS}}                    # total CPU
MAX_CONCURRENT={{MAX_CONCURRENT}}      # parallel, default 4
MAFFT_MODE="{{MAFFT_MODE}}"            # default: --localpair --maxiterate 1000; alternative: --auto, etc.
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

[[ "$THREADS" -gt 0 && "$MAX_CONCURRENT" -gt 0 ]] || { echo "ERROR: THREADS and MAX_CONCURRENT must be > 0" >&2; exit 1; }
[ -d "$INPUT_DIR" ] || { echo "ERROR: INPUT_DIR not found: $INPUT_DIR" >&2; exit 1; }
[ ! -e "$OUTPUT_DIR" ] || { echo "ERROR: OUTPUT_DIR already exists: $OUTPUT_DIR" >&2; exit 1; }
TJ=$((THREADS / MAX_CONCURRENT)); [ "$TJ" -lt 2 ] && TJ=2
mkdir -p "$OUTPUT_DIR"

for tool in mafft parallel; do command -v "$tool" >/dev/null || { echo "ERROR: $tool not found" >&2; exit 1; }; done

echo "========================================="
echo " L3-01a MAFFT ($MAFFT_MODE, $MAX_CONCURRENT x $TJ threads)"
echo " Input:  $INPUT_DIR"
echo " Output: $OUTPUT_DIR"
echo "========================================="

mapfile -d '' loci < <(find "$INPUT_DIR" -maxdepth 1 -type f \( -iname '*.fa' -o -iname '*.faa' -o -iname '*.fasta' -o -iname '*.fna' \) -print0 | sort -z)
[ "${#loci[@]}" -gt 0 ] || { echo "ERROR: no per-locus FASTA files found" >&2; exit 1; }
printf '%s\0' "${loci[@]}" | parallel -0 -j "$MAX_CONCURRENT" --halt now,fail=1 \
    "locus=\$(basename {}); locus=\${locus%.*}; mafft $MAFFT_MODE --thread $TJ {} > '$OUTPUT_DIR'/\${locus}_aligned.fasta"

n=$(find "$OUTPUT_DIR" -maxdepth 1 -name "*.fasta" -type f | wc -l)
echo "Aligned: $n loci → $OUTPUT_DIR/"
