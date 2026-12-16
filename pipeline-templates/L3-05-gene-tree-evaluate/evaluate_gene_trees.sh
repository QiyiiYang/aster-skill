#!/bin/bash
# One assessment, reviewed refit or release of a confirmed L3-04 publication.
set -euo pipefail
PYTHON_BIN="{{PYTHON_BIN}}"
CONFIG_FILE="{{CONFIG_FILE}}"
OUTPUT_DIR="{{OUTPUT_DIR}}"
RESUME="{{RESUME}}"
if [[ -z "${ASTER_SKILL_ROOT:-}" ]]; then
    # ASTER_SKILL_ROOT_DEFAULT
    ASTER_SKILL_ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd -P)"
fi
[[ -r "$ASTER_SKILL_ROOT/SKILL.md" && "$PYTHON_BIN" = /* ]] || exit 1
[[ "$RESUME" == yes || "$RESUME" == no ]] || exit 1
STEP="{{STEP}}"
args=(--step "$STEP" --config "$CONFIG_FILE" --output-dir "$OUTPUT_DIR")
[[ "$RESUME" == no ]] || args+=(--resume)
exec "$PYTHON_BIN" "$ASTER_SKILL_ROOT/pipeline-templates/L3-05-gene-tree-evaluate/evaluate_gene_trees.py" "${args[@]}"
