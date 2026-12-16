#!/bin/bash
#SBATCH --job-name=rna-qc
#SBATCH --partition={{PARTITION}}
#SBATCH --qos={{QOS}}
#SBATCH --cpus-per-task={{THREADS}}
#SBATCH --mem={{MEMORY}}
#SBATCH --time={{TIME}}
#SBATCH --output={{LOG_DIR}}/rna-qc-%j.out
#SBATCH --error={{LOG_DIR}}/rna-qc-%j.err
set -euo pipefail
# Create LOG_DIR outside OUTPUT_DIR and render rna_qc.sh before submission.
RUN_SCRIPT="{{RUN_SCRIPT}}"
[[ -s "$RUN_SCRIPT" ]] || { echo 'ERROR: missing rendered QC wrapper' >&2; exit 1; }
bash "$RUN_SCRIPT"
