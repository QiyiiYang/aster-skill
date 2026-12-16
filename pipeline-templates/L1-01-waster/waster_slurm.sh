#!/bin/bash
#SBATCH --job-name=waster-pipeline
#SBATCH --partition={{PARTITION}}
#SBATCH --qos={{QOS}}
#SBATCH --cpus-per-task={{THREADS}}
#SBATCH --mem={{MEMORY}}
#SBATCH --time={{TIME}}
#SBATCH --output={{LOG_DIR}}/waster-%j.out
#SBATCH --error={{LOG_DIR}}/waster-%j.err
set -euo pipefail
# Render waster.sh with its mandatory fixed-topology ML settings first.
# Create LOG_DIR outside OUTPUT_DIR before sbatch; completion includes ML lengths.
RUN_SCRIPT="{{RUN_SCRIPT}}"
[[ -s "$RUN_SCRIPT" ]] || { echo 'ERROR: missing rendered run script' >&2; exit 1; }
bash "$RUN_SCRIPT"
