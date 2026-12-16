#!/bin/bash
# L2 target recovery; completed QC comes from L1. Render to a new job file.
set -euo pipefail
PYTHON_BIN="{{PYTHON_BIN}}"
SAMPLE_LIST_FILE="{{SAMPLE_LIST_FILE}}"
CONFIG_FILE="{{CONFIG_FILE}}"
OUTPUT_DIR="{{OUTPUT_DIR}}"
SCRATCH_ROOT="{{SCRATCH_ROOT}}"
CONDA_ENV="{{CONDA_ENV}}"
RESUME="{{RESUME}}"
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

[[ "$RESUME" == yes || "$RESUME" == no ]] || { echo 'ERROR: RESUME must be yes/no' >&2; exit 1; }
args=(--samples "$SAMPLE_LIST_FILE" --config "$CONFIG_FILE" --output-dir "$OUTPUT_DIR" --scratch-root "$SCRATCH_ROOT" --tool geneminer2)
[[ "$RESUME" == no ]] || args+=(--resume)
[[ "${ASTER_ALLOW_LOCAL_TESTS:-no}" != yes ]] || args+=(--allow-local)
exec "$PYTHON_BIN" "$ASTER_SKILL_ROOT/pipeline-templates/L2-02-target-capture-assembly/target_pipeline.py" "${args[@]}"
