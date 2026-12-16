#!/bin/bash
# Validate completed L1 QC and prepare references; no read cleaning here.
set -euo pipefail
PYTHON_BIN="{{PYTHON_BIN}}"
SAMPLE_LIST_FILE="{{SAMPLE_LIST_FILE}}"
PROBE_FILE="{{PROBE_FILE}}"
PROBE_MAP="{{PROBE_MAP}}"
REFERENCE_KIND="{{REFERENCE_KIND}}"
LOCUS_RULE="{{LOCUS_RULE}}"
OUTPUT_DIR="{{OUTPUT_DIR}}"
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
args=(--samples "$SAMPLE_LIST_FILE" --reference "$PROBE_FILE" --reference-kind "$REFERENCE_KIND" --locus-rule "$LOCUS_RULE" --output-dir "$OUTPUT_DIR")
[[ -z "$PROBE_MAP" ]] || args+=(--probe-map "$PROBE_MAP")
[[ "$RESUME" == no ]] || args+=(--resume)
exec "$PYTHON_BIN" "$ASTER_SKILL_ROOT/pipeline-templates/L2-02-target-capture-assembly/prepare_inputs.py" "${args[@]}"
