#!/bin/bash
# ============================================================
# aster-skill conda bootstrap — single source of truth
# Source this file in all pipeline template scripts:
#   source "$ASTER_SKILL_ROOT/pipeline-templates/env/conda_init.sh"
#
# Priority:
#   1. CONDA_BASE_PATH env var (user override)
#   2. Auto-detect conda from common paths
#   3. Discover an existing installation from common paths or PATH
# ============================================================

# Protect against conda activate scripts referencing unbound variables
# (e.g. Julia activation sets JULIA_DEPOT_PATH, LD_LIBRARY_PATH)
export LD_LIBRARY_PATH="${LD_LIBRARY_PATH:-}"
export JULIA_DEPOT_PATH="${JULIA_DEPOT_PATH:-}"

# If user set CONDA_BASE_PATH, use it directly. Keep CONDA_ENV_PATH as a
# backwards-compatible alias; both variables point to the Conda base install.
CONDA_BASE_OVERRIDE="${CONDA_BASE_PATH:-${CONDA_ENV_PATH:-}}"
if [ -n "$CONDA_BASE_OVERRIDE" ]; then
    if [ ! -r "$CONDA_BASE_OVERRIDE/etc/profile.d/conda.sh" ]; then
        echo "ERROR: invalid Conda base: $CONDA_BASE_OVERRIDE (expected etc/profile.d/conda.sh)" >&2
        return 1 2>/dev/null || exit 1
    fi
    source "$CONDA_BASE_OVERRIDE/etc/profile.d/conda.sh"
    return 0 2>/dev/null || exit 0
fi

# Auto-detect conda base
CONDA_BASE=""
for p in ~/anaconda3 ~/miniconda3 /opt/anaconda3 /opt/homebrew/anaconda3 /usr/local/anaconda3; do
    if [ -f "$p/etc/profile.d/conda.sh" ]; then
        CONDA_BASE="$p"
        break
    fi
done

if [ -n "$CONDA_BASE" ]; then
    source "$CONDA_BASE/etc/profile.d/conda.sh"
else
    # Try conda from PATH as last resort
    if command -v conda &>/dev/null; then
        eval "$(conda shell.bash hook)"
    else
        echo "========================================="
        echo " ERROR: conda not found."
        echo ""
        echo " Options:"
        echo "   1. Set CONDA_BASE_PATH to your conda base install:"
        echo "      export CONDA_BASE_PATH=/path/to/anaconda3"
        echo ""
        echo "   2. Run the aster_skill installer:"
        echo "      bash \"\$ASTER_SKILL_ROOT/pipeline-templates/env/install.sh\""
        echo "========================================="
        exit 1
    fi
fi
