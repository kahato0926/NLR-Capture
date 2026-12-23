#!/bin/bash
# NLR-Capture command-line entry point.
set -euo pipefail

PACKAGE_ROOT="$(cd "$(dirname "$(realpath "$0")")" && pwd)"
export PIPELINE_ROOT="${PACKAGE_ROOT}"

args=("$@")
has_config=false
show_help=false
for arg in "${args[@]}"; do
    case "${arg}" in
        --config|--config=*) has_config=true ;;
        -h|--help) show_help=true ;;
    esac
done
if [ "${has_config}" = false ] && [ "${show_help}" = false ]; then
    if [ ! -f "${PACKAGE_ROOT}/pipe.config" ]; then
        echo "ERROR: ${PACKAGE_ROOT}/pipe.config not found; run: python set.py" >&2
        exit 2
    fi
    args+=(--config "${PACKAGE_ROOT}/pipe.config")
fi

exec bash "${PACKAGE_ROOT}/pipeline/tt_pipeline.sh" "${args[@]}"
