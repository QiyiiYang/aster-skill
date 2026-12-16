#!/bin/bash
set -euo pipefail

CONFIG_FILE="{{CONFIG_FILE}}"
OUTPUT_DIR="{{OUTPUT_DIR}}"
PYTHON_BIN="{{PYTHON_BIN}}"

# Resolve bundled resources independently of the working/job directory.
if [[ -z "${ASTER_SKILL_ROOT:-}" ]]; then
    # ASTER_SKILL_ROOT_DEFAULT
    ASTER_SKILL_ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd -P)"
fi
if [[ ! -r "$ASTER_SKILL_ROOT/SKILL.md" ]]; then
    echo "ERROR: invalid ASTER_SKILL_ROOT: $ASTER_SKILL_ROOT; set it to the Skill installation on this execution host" >&2
    exit 1
fi
export ASTER_SKILL_ROOT
# All scientific choices and runtime executable paths are explicit in the JSON.
# No automatic precision fallback and no legacy environment activation.
exec "$PYTHON_BIN" "$ASTER_SKILL_ROOT/pipeline-templates/L4-01-two-step/infer_species_tree.py" \
    --config "$CONFIG_FILE" --output-dir "$OUTPUT_DIR" "$@"
