#!/bin/bash
# Submit the current NLR-Capture workflow as CPU -> GPU -> CPU jobs.
set -euo pipefail
ROOT="$(dirname "$(realpath "$0")")"
exec python3 -B "$ROOT/scripts/submit_slurm.py" "$@"
