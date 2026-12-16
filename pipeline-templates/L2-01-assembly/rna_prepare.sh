#!/bin/bash
# Render this wrapper with explicit paths; substantial execution belongs in SLURM.
set -euo pipefail
PYTHON_BIN="{{PYTHON_BIN}}"
PIPELINE_SCRIPT="{{PIPELINE_SCRIPT}}"
ENV_BIN_DIR="{{ENV_BIN_DIR}}"
SAMPLE_LIST_FILE="{{SAMPLE_LIST_FILE}}"
CONFIG_FILE="{{CONFIG_FILE}}"
OUTPUT_DIR="{{OUTPUT_DIR}}"
SCRATCH_ROOT="{{SCRATCH_ROOT}}"
RESUME="{{RESUME}}"
[[ -s "$PIPELINE_SCRIPT" && -s "$SAMPLE_LIST_FILE" && -s "$CONFIG_FILE" && -d "$SCRATCH_ROOT" && -d "$ENV_BIN_DIR" ]] || { echo 'ERROR: missing script, manifest, config, environment bin or scratch directory' >&2; exit 1; }
export PATH="$ENV_BIN_DIR:$PATH"
[[ "$RESUME" == yes || "$RESUME" == no ]] || { echo 'ERROR: RESUME must be yes/no' >&2; exit 1; }
args=(--samples "$SAMPLE_LIST_FILE" --config "$CONFIG_FILE" --output-dir "$OUTPUT_DIR" --scratch-root "$SCRATCH_ROOT")
[[ "$RESUME" == no ]] || args+=(--resume)
exec "$PYTHON_BIN" "$PIPELINE_SCRIPT" "${args[@]}"
