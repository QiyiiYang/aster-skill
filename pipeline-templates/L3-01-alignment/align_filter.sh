#!/bin/bash
# ============================================================
# L3-01e: Quality Filter — trimmed FASTA → filtered trimmed FASTA
# Usage: bash align_filter.sh
# Removes loci with length < MIN_LENGTH or taxon occupancy < MIN_TAXON_OCCUPANCY
# Legacy whole-locus check; this does not implement L3-02 sample-level evaluation.
# Placeholders: {{...}}
# ============================================================
set -euo pipefail

INPUT_DIR="{{INPUT_DIR}}"              # trimmed FASTA (from align_clipkit or align_trimal)
OUTPUT_DIR="{{OUTPUT_DIR}}"            # new filtered output directory
MIN_LENGTH={{MIN_LENGTH}}              # alignment columns: default 300 nt or 100 aa
TOTAL_TAXA={{TOTAL_TAXA}}              # number of species represented in the analysis
MIN_TAXON_OCCUPANCY={{MIN_TAXON_OCCUPANCY}}  # percent of species with a non-empty sequence, default 80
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

[ -d "$INPUT_DIR" ] || { echo "ERROR: INPUT_DIR not found: $INPUT_DIR" >&2; exit 1; }
[ ! -e "$OUTPUT_DIR" ] || { echo "ERROR: OUTPUT_DIR already exists: $OUTPUT_DIR" >&2; exit 1; }
[ "$TOTAL_TAXA" -gt 0 ] || { echo "ERROR: TOTAL_TAXA must be > 0" >&2; exit 1; }
[ "$MIN_TAXON_OCCUPANCY" -gt 0 ] && [ "$MIN_TAXON_OCCUPANCY" -le 100 ] || {
    echo "ERROR: MIN_TAXON_OCCUPANCY must be 1-100" >&2
    exit 1
}
MIN_COVERAGE=$(( (TOTAL_TAXA * MIN_TAXON_OCCUPANCY + 99) / 100 ))

echo "========================================="
echo " L3-01e Quality Filter (len >= $MIN_LENGTH columns, taxa >= $MIN_COVERAGE/$TOTAL_TAXA [$MIN_TAXON_OCCUPANCY%])"
echo " Input:  $INPUT_DIR"
echo " Output: $OUTPUT_DIR"
echo "========================================="

args=(--input "$INPUT_DIR" --output "$OUTPUT_DIR" --min-length "$MIN_LENGTH" --total-taxa "$TOTAL_TAXA" --min-occupancy "$MIN_TAXON_OCCUPANCY")
[[ -z "${SEQUENCE_MAP:-}" ]] || args+=(--sequence-map "$SEQUENCE_MAP")
[[ -z "${SEQUENCE_TYPE:-}" ]] || args+=(--sequence-type "$SEQUENCE_TYPE")
exec python "$ASTER_SKILL_ROOT/pipeline-templates/L3-01-alignment/validate_alignments.py" "${args[@]}"
