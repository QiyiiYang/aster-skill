#!/bin/bash
#SBATCH --job-name=busco-markers
#SBATCH --partition={{PARTITION}}
#SBATCH --cpus-per-task={{THREADS}}
#SBATCH --mem={{MEMORY}}
#SBATCH --time={{TIME}}
#SBATCH --output={{LOG_DIR}}/busco-markers-%j.out
#SBATCH --error={{LOG_DIR}}/busco-markers-%j.err
# BUSCO single-copy marker route. Render to a new job; inputs/lineage are explicit.
set -euo pipefail
PYTHON_BIN="{{PYTHON_BIN}}"
MANIFEST_FILE="{{MANIFEST_FILE}}"
LINEAGE_DIR="{{LINEAGE_DIR}}"
BUSCO_BIN="{{BUSCO_BIN}}"
BUSCO_VERSION="{{BUSCO_VERSION}}"
OUTPUT_DIR="{{OUTPUT_DIR}}"
SEQUENCE_TYPE="{{SEQUENCE_TYPE}}"
GENETIC_CODE="{{GENETIC_CODE}}"
PREDICTOR="{{PREDICTOR}}"
BUSCO_CONFIG="{{BUSCO_CONFIG}}"
THREADS="{{THREADS}}"
TIMEOUT="{{TIMEOUT}}"
CONDA_ENV="{{CONDA_ENV}}"
RESUME="{{RESUME}}"
BUSCO_MODE="{{BUSCO_MODE}}"
# Resolve bundled resources independently of the working/job directory.
if [[ -z "${ASTER_SKILL_ROOT:-}" ]]; then
    # ASTER_SKILL_ROOT_DEFAULT
    ASTER_SKILL_ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd -P)"
fi
if [[ ! -r "$ASTER_SKILL_ROOT/SKILL.md" || ! -r "$ASTER_SKILL_ROOT/pipeline-templates/env/conda_init.sh" ]]; then
    echo "ERROR: invalid ASTER_SKILL_ROOT: $ASTER_SKILL_ROOT; set it to the Skill installation on this execution host" >&2
    exit 1
fi
export ASTER_SKILL_ROOT
source "$ASTER_SKILL_ROOT/pipeline-templates/env/conda_init.sh"
conda activate "$CONDA_ENV" 2>/dev/null

[[ "$RESUME" == yes || "$RESUME" == no ]] || { echo 'ERROR: RESUME must be yes/no' >&2; exit 1; }
args=(--manifest "$MANIFEST_FILE" --lineage "$LINEAGE_DIR" --busco "$BUSCO_BIN" --expected-version "$BUSCO_VERSION" --output-dir "$OUTPUT_DIR" --sequence-type "$SEQUENCE_TYPE" --genetic-code "$GENETIC_CODE" --predictor "$PREDICTOR" --threads "$THREADS" --timeout "$TIMEOUT")
[[ "$BUSCO_MODE" == manifest ]] || args+=(--mode "$BUSCO_MODE")
[[ -z "$BUSCO_CONFIG" ]] || args+=(--busco-config "$BUSCO_CONFIG")
[[ "$RESUME" == no ]] || args+=(--resume)
[[ "${ASTER_ALLOW_LOCAL_TESTS:-no}" != yes ]] || args+=(--allow-local)
exec "$PYTHON_BIN" "$ASTER_SKILL_ROOT/pipeline-templates/L2-03-busco/busco_markers.py" "${args[@]}"
