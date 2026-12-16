#!/bin/bash
#SBATCH --job-name={{JOB_NAME}}
#SBATCH --partition={{PARTITION}}
#SBATCH --qos={{QOS}}
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task={{THREADS}}
#SBATCH --mem={{MEMORY}}
#SBATCH --time={{TIME}}
#SBATCH --signal=B:USR1@{{SIGNAL_SECONDS}}
#SBATCH --output={{LOG_DIR}}/%x-%j.out
#SBATCH --error={{LOG_DIR}}/%x-%j.err
set -euo pipefail
PYTHON_BIN="{{PYTHON_BIN}}"
STAGE_SCRIPT="{{STAGE_SCRIPT}}"
SPEC_FILE="{{SPEC_FILE}}"
PROFILE_FILE="{{PROFILE_FILE}}"  # empty string: all capabilities are specified in the task
[[ -s "$STAGE_SCRIPT" && -s "$SPEC_FILE" ]] || { echo 'ERROR: missing staging driver/spec' >&2; exit 1; }
export ASTER_SCHEDULER=slurm
export ASTER_ALLOCATION_ID="${SLURM_JOB_ID:?SLURM allocation required}"
export ASTER_ALLOCATION_NODES="${SLURM_JOB_NUM_NODES:-1}"
export ASTER_CPUS_PER_TASK="${SLURM_CPUS_PER_TASK:?CPU allocation required}"
if [[ -n "${SLURM_MEM_PER_NODE:-}" ]]; then
    export ASTER_MEMORY_MB="$SLURM_MEM_PER_NODE"
elif [[ -n "${SLURM_MEM_PER_CPU:-}" ]]; then
    export ASTER_MEMORY_MB="$((SLURM_MEM_PER_CPU * SLURM_CPUS_PER_TASK))"
fi
if [[ -n "${SLURM_TMPDIR:-}" ]]; then export ASTER_WORK_ROOT="$SLURM_TMPDIR"; fi
# Exec keeps the SLURM batch PID so the advance signal reaches the Python handler.
args=(--spec "$SPEC_FILE")
[[ -z "$PROFILE_FILE" ]] || args+=(--profile "$PROFILE_FILE")
exec "$PYTHON_BIN" "$STAGE_SCRIPT" "${args[@]}"
