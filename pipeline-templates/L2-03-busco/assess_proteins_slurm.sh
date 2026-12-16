#!/bin/bash
#SBATCH --job-name=busco-assess
#SBATCH --partition={{PARTITION}}
#SBATCH --qos={{QOS}}
#SBATCH --cpus-per-task={{THREADS}}
#SBATCH --mem={{MEMORY}}
#SBATCH --time={{TIME}}
#SBATCH --output={{LOG_DIR}}/busco-assess-%j.out
#SBATCH --error={{LOG_DIR}}/busco-assess-%j.err
set -euo pipefail
PYTHON_BIN="{{PYTHON_BIN}}"
ENV_BIN_DIR="{{ENV_BIN_DIR}}"
ASSESS_SCRIPT="{{ASSESS_SCRIPT}}"
MANIFEST_FILE="{{MANIFEST_FILE}}"
LINEAGE_DIR="{{LINEAGE_DIR}}"
BUSCO_BIN="{{BUSCO_BIN}}"
OUTPUT_DIR="{{OUTPUT_DIR}}"
THREADS={{THREADS}}
TIMEOUT="{{TIMEOUT}}"
RESUME="{{RESUME}}"
[[ -s "$ASSESS_SCRIPT" && -s "$MANIFEST_FILE" && -d "$LINEAGE_DIR" && -d "$ENV_BIN_DIR" ]] || { echo 'ERROR: missing driver, manifest, lineage or environment bin' >&2; exit 1; }
[[ "$RESUME" == yes || "$RESUME" == no ]] || { echo 'ERROR: RESUME must be yes/no' >&2; exit 1; }
export PATH="$ENV_BIN_DIR:$PATH"
args=(--manifest "$MANIFEST_FILE" --lineage "$LINEAGE_DIR" --busco "$BUSCO_BIN" --output-dir "$OUTPUT_DIR" --threads "$THREADS" --timeout "$TIMEOUT")
[[ "$RESUME" == no ]] || args+=(--resume)
exec "$PYTHON_BIN" "$ASSESS_SCRIPT" "${args[@]}"
