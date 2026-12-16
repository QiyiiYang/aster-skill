#!/bin/bash
# Validated wgdi workflow; parameters and absolute tools are explicit JSON.
set -euo pipefail
PYTHON_BIN="{{PYTHON_BIN}}"
CONFIG_FILE="{{CONFIG_FILE}}"
OUTPUT_DIR="{{OUTPUT_DIR}}"
CONDA_ENV="{{CONDA_ENV}}"
RESUME="{{RESUME}}"
SAMPLE_LIST_FILE="{{SAMPLE_LIST_FILE}}"
if [[ -z "${ASTER_SKILL_ROOT:-}" ]]; then
    # ASTER_SKILL_ROOT_DEFAULT
    ASTER_SKILL_ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd -P)"
fi
if [[ ! -r "$ASTER_SKILL_ROOT/SKILL.md" || ! -r "$ASTER_SKILL_ROOT/pipeline-templates/env/conda_init.sh" ]]; then
    echo "ERROR: invalid ASTER_SKILL_ROOT: $ASTER_SKILL_ROOT" >&2; exit 1
fi
export ASTER_SKILL_ROOT
source "$ASTER_SKILL_ROOT/pipeline-templates/env/conda_init.sh"
conda activate "$CONDA_ENV" 2>/dev/null
[[ "$RESUME" == yes || "$RESUME" == no ]] || { echo 'ERROR: RESUME must be yes/no' >&2; exit 1; }
args=(--mode wgdi --config "$CONFIG_FILE" --output-dir "$OUTPUT_DIR" --manifest "$SAMPLE_LIST_FILE")
[[ "$RESUME" == no ]] || args+=(--resume)
[[ "${ASTER_ALLOW_LOCAL_TESTS:-no}" != yes ]] || args+=(--allow-local)
exec "$PYTHON_BIN" "$ASTER_SKILL_ROOT/pipeline-templates/L2-05-orthofinder/synteny_pipeline.py" "${args[@]}"
