#!/bin/bash
# Create one reviewed environment with an explicitly selected package manager.
# Usage: ENV_MANAGER_KIND=conda ENV_MANAGER_EXE=/absolute/conda bash install.sh /absolute/prefix /absolute/spec.yml
set -euo pipefail

TARGET_PREFIX="${1:-}"
ENV_YAML="${2:-${ASTER_ENV_FILE:-}}"
MANAGER="${ENV_MANAGER_EXE:-${MICROMAMBA_EXE:-}}"
MANAGER_KIND="${ENV_MANAGER_KIND:-}"
if [[ -z "$MANAGER_KIND" && -z "${ENV_MANAGER_EXE:-}" && -n "${MICROMAMBA_EXE:-}" ]]; then MANAGER_KIND=micromamba; fi
[[ "$MANAGER" == /* && -x "$MANAGER" ]] || { echo 'ERROR: ENV_MANAGER_EXE must name an absolute executable' >&2; exit 1; }
case "$MANAGER_KIND" in conda|mamba|micromamba) ;; *) echo 'ERROR: explicitly choose ENV_MANAGER_KIND=conda, mamba or micromamba' >&2; exit 1;; esac
[[ "$TARGET_PREFIX" == /* && "$TARGET_PREFIX" != / && "$TARGET_PREFIX" != *'/../'* ]] || { echo 'ERROR: provide the complete absolute environment prefix' >&2; exit 1; }
[[ "$ENV_YAML" == /* && -r "$ENV_YAML" ]] || { echo 'ERROR: provide a reviewed absolute environment YAML path' >&2; exit 1; }
[[ ! -e "$TARGET_PREFIX" && ! -L "$TARGET_PREFIX" ]] || { echo "ERROR: refusing existing environment: $TARGET_PREFIX" >&2; exit 1; }
if [[ "$MANAGER_KIND" == conda ]]; then
    "$MANAGER" env create --yes --prefix "$TARGET_PREFIX" --file "$ENV_YAML"
else
    "$MANAGER" create --yes --prefix "$TARGET_PREFIX" --file "$ENV_YAML"
fi
printf 'Created environment: %s\n' "$TARGET_PREFIX"
printf 'Created with: %s (%s)\n' "$MANAGER_KIND" "$MANAGER"
