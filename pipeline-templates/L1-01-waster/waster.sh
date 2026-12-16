#!/bin/bash
# Execute a reviewed QC/DB plan. QC and plan creation are separate Python stages.
set -euo pipefail
PYTHON_BIN="{{PYTHON_BIN}}"
PIPELINE_SCRIPT="{{PIPELINE_SCRIPT}}"
PLAN_FILE="{{PLAN_FILE}}"
OUTPUT_DIR="{{OUTPUT_DIR}}"
SCRATCH_ROOT="{{SCRATCH_ROOT}}"
WASTER_BIN="{{WASTER_BIN}}"
BRANCH_ENGINE="{{BRANCH_ENGINE}}"
BRANCH_EXECUTABLE="{{BRANCH_EXECUTABLE}}"
BRANCH_VERSION="{{BRANCH_VERSION}}"
BRANCH_MODEL="{{BRANCH_MODEL}}"
BRANCH_SNP_TREATMENT="{{BRANCH_SNP_TREATMENT}}"
BRANCH_SEED={{BRANCH_SEED}}
BBMERGE_BIN="{{BBMERGE_BIN}}"
JAVA_BIN="{{JAVA_BIN}}"
BBTOOLS_JAR="{{BBTOOLS_JAR}}"
THREADS={{THREADS}}
HEAP="{{HEAP}}"
TIMEOUT="{{TIMEOUT}}"
ROOT_LABEL="{{ROOT_LABEL}}"
RESUME="{{RESUME}}"
ALLOW_LOCAL="{{ALLOW_LOCAL}}"
[[ -s "$PIPELINE_SCRIPT" && -s "$PLAN_FILE" && -d "$SCRATCH_ROOT" ]] || { echo 'ERROR: missing script, plan or scratch directory' >&2; exit 1; }
[[ "$RESUME" == yes || "$RESUME" == no ]] || { echo 'ERROR: invalid RESUME' >&2; exit 1; }
[[ "$ALLOW_LOCAL" == yes || "$ALLOW_LOCAL" == no ]] || { echo 'ERROR: invalid ALLOW_LOCAL' >&2; exit 1; }
args=(run --plan "$PLAN_FILE" --output-dir "$OUTPUT_DIR" --scratch-root "$SCRATCH_ROOT"
      --waster "$WASTER_BIN" --threads "$THREADS" --timeout "$TIMEOUT" --heap "$HEAP"
      --branch-engine "$BRANCH_ENGINE" --branch-executable "$BRANCH_EXECUTABLE"
      --branch-version "$BRANCH_VERSION" --branch-model "$BRANCH_MODEL"
      --branch-snp-treatment "$BRANCH_SNP_TREATMENT" --branch-seed "$BRANCH_SEED")
if [[ -n "$BBTOOLS_JAR" ]]; then
    args+=(--java "$JAVA_BIN" --bbtools-jar "$BBTOOLS_JAR")
else
    args+=(--bbmerge "$BBMERGE_BIN")
fi
[[ -z "$ROOT_LABEL" ]] || args+=(--root "$ROOT_LABEL")
[[ "$RESUME" == no ]] || args+=(--resume)
[[ "$ALLOW_LOCAL" == no ]] || args+=(--allow-local)
"$PYTHON_BIN" "$PIPELINE_SCRIPT" "${args[@]}"
