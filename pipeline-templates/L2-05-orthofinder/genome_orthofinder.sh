#!/bin/bash
# genome input -> representative proteins/CDS -> complete OrthoFinder inference.
set -euo pipefail
PYTHON_BIN="{{PYTHON_BIN}}"
ORTHOFINDER_BIN="{{ORTHOFINDER_BIN}}"
SAMPLE_LIST_FILE="{{SAMPLE_LIST_FILE}}"
CONFIG_FILE="{{CONFIG_FILE}}"
OUTPUT_DIR="{{OUTPUT_DIR}}"
CONDA_ENV="{{CONDA_ENV}}"
RESUME="{{RESUME}}"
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
[[ "$RESUME" == yes || "$RESUME" == no ]] || { echo 'ERROR: RESUME must be yes/no' >&2; exit 1; }
args=(--entry genome --manifest "$SAMPLE_LIST_FILE" --config "$CONFIG_FILE" --orthofinder "$ORTHOFINDER_BIN" --output-dir "$OUTPUT_DIR")
[[ "$RESUME" == no ]] || args+=(--resume)
[[ -z "${ASTER_OF_STOP_AFTER:-}" ]] || args+=(--stop-after "$ASTER_OF_STOP_AFTER")
[[ -z "${ASTER_OF_RESTART_FROM:-}" ]] || args+=(--restart-from "$ASTER_OF_RESTART_FROM")
[[ "${ASTER_ALLOW_LOCAL_TESTS:-no}" != yes ]] || args+=(--allow-local)
exec "$PYTHON_BIN" "$ASTER_SKILL_ROOT/pipeline-templates/L2-05-orthofinder/orthofinder_pipeline.py" "${args[@]}"
