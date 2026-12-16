#!/bin/bash
# Independent WGA stage; render with a confirmed execution-host runtime.
set -euo pipefail
PYTHON_BIN="{{PYTHON_BIN}}"
CONFIG_FILE="{{CONFIG_FILE}}"
OUTPUT_DIR="{{OUTPUT_DIR}}"
STEP="{{STEP}}"
RESUME="{{RESUME}}"
if [[ -z "${ASTER_SKILL_ROOT:-}" ]]; then
    # ASTER_SKILL_ROOT_DEFAULT
    ASTER_SKILL_ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd -P)"
fi
[[ -r "$ASTER_SKILL_ROOT/SKILL.md" ]] || { echo 'ERROR: invalid ASTER_SKILL_ROOT' >&2; exit 1; }
[[ "$RESUME" == yes || "$RESUME" == no ]] || { echo 'ERROR: RESUME must be yes/no' >&2; exit 1; }
export ASTER_SKILL_ROOT
args=(--step "$STEP" --config "$CONFIG_FILE" --output-dir "$OUTPUT_DIR")
[[ "$RESUME" == no ]] || args+=(--resume)
case "$STEP" in
    extract) script=L3-01-alignment/wga_windows.py ;;
    compare|select) script=L3-02-sequence-evaluate/wga_window_evaluate.py ;;
    *) echo "ERROR: choose extract, compare or select" >&2; exit 1 ;;
esac
exec "$PYTHON_BIN" "$ASTER_SKILL_ROOT/pipeline-templates/$script" "${args[@]}"
