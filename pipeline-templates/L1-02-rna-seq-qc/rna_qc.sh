#!/bin/bash
set -euo pipefail
PYTHON_BIN="{{PYTHON_BIN}}"
QC_SCRIPT="{{QC_SCRIPT}}"
ENV_BIN_DIR="{{ENV_BIN_DIR}}"
SAMPLE_LIST_FILE="{{SAMPLE_LIST_FILE}}"
CONFIG_FILE="{{CONFIG_FILE}}"
OUTPUT_DIR="{{OUTPUT_DIR}}"
RESUME="{{RESUME}}"
[[ -s "$QC_SCRIPT" && -s "$SAMPLE_LIST_FILE" && -s "$CONFIG_FILE" && -d "$ENV_BIN_DIR" ]] || { echo 'ERROR: missing QC driver, inputs or environment bin' >&2; exit 1; }
[[ "$RESUME" == yes || "$RESUME" == no ]] || { echo 'ERROR: RESUME must be yes/no' >&2; exit 1; }
export PATH="$ENV_BIN_DIR:$PATH"
args=(--samples "$SAMPLE_LIST_FILE" --config "$CONFIG_FILE" --output-dir "$OUTPUT_DIR")
[[ "$RESUME" == no ]] || args+=(--resume)
exec "$PYTHON_BIN" "$QC_SCRIPT" "${args[@]}"
