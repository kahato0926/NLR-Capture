#!/bin/bash
# NLR-Capture launcher for non-SLURM environments.
set -euo pipefail

SCRIPT_DIR="$(dirname "$(realpath "$0")")"
exec bash "${SCRIPT_DIR}/tt1.sh" "$@"
