#!/bin/bash
#SBATCH --job-name=waster-reads
#SBATCH --partition={{PARTITION}}
#SBATCH --qos={{QOS}}
#SBATCH --cpus-per-task={{THREADS}}
#SBATCH --mem={{MEMORY}}
#SBATCH --time={{TIME}}
#SBATCH --output={{LOG_DIR}}/waster-reads-%j.out
#SBATCH --error={{LOG_DIR}}/waster-reads-%j.err
set -euo pipefail

# Create LOG_DIR before sbatch, outside OUTPUT_DIR. Pass absolute paths.
PREPARE_SCRIPT="{{PREPARE_SCRIPT}}"
MANIFEST="{{SAMPLE_LIST_FILE}}"
OUTPUT_DIR="{{OUTPUT_DIR}}"
STAGE="{{PREPARE_STAGE}}"        # decompress | bbmerge
RESUME="{{RESUME}}"              # yes | no
JAVA_BIN="{{JAVA_BIN}}"
BBTOOLS_JAR="{{BBTOOLS_JAR}}"
HEAP="{{HEAP}}"                  # e.g. 4g; request more SLURM memory than heap
TIMEOUT="{{TIMEOUT}}"            # BBMerge seconds per sample

[[ -s "$PREPARE_SCRIPT" && -s "$MANIFEST" ]] || { echo 'ERROR: missing script/manifest' >&2; exit 1; }
[[ "$STAGE" == decompress || "$STAGE" == bbmerge ]] || { echo 'ERROR: invalid stage' >&2; exit 1; }
[[ "$RESUME" == yes || "$RESUME" == no ]] || { echo 'ERROR: RESUME must be yes/no' >&2; exit 1; }
[[ "$OUTPUT_DIR" = /* && "$MANIFEST" = /* && "$PREPARE_SCRIPT" = /* ]] || { echo 'ERROR: absolute paths required' >&2; exit 1; }
command -v python3 >/dev/null
args=("$STAGE" --manifest "$MANIFEST" --output-dir "$OUTPUT_DIR")
[[ "$RESUME" == no ]] || args+=(--resume)
if [[ "$STAGE" == bbmerge ]]; then
    args+=(--java "$JAVA_BIN" --bbtools-jar "$BBTOOLS_JAR" --threads "$SLURM_CPUS_PER_TASK" --heap "$HEAP" --timeout "$TIMEOUT")
fi
python3 "$PREPARE_SCRIPT" "${args[@]}"
