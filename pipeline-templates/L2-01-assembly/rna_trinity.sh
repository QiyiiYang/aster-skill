#!/bin/bash
# Legacy filename: delegates to the complete RNA pre-orthology driver.
# Render explicit Python/driver paths and pass the documented driver arguments.
set -euo pipefail
PYTHON_BIN="{{PYTHON_BIN}}"
PIPELINE_SCRIPT="{{PIPELINE_SCRIPT}}"
ENV_BIN_DIR="{{ENV_BIN_DIR}}"
[[ -s "$PIPELINE_SCRIPT" && -d "$ENV_BIN_DIR" ]] || { echo 'ERROR: missing RNA driver or environment bin directory' >&2; exit 1; }
export PATH="$ENV_BIN_DIR:$PATH"
exec "$PYTHON_BIN" "$PIPELINE_SCRIPT" "$@"
