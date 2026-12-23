#!/bin/bash
set -euo pipefail

TEST_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PACKAGE_ROOT="$(cd "${TEST_DIR}/.." && pwd)"
OUT_DIR="${OUT_DIR:-${TEST_DIR}/output}"

if [ ! -f "${PACKAGE_ROOT}/pipe.config" ]; then
    echo "ERROR: ${PACKAGE_ROOT}/pipe.config not found; run: python ${PACKAGE_ROOT}/set.py" >&2
    exit 1
fi

exec bash "${PACKAGE_ROOT}/nlr_capture.sh" \
    --genome "${TEST_DIR}/TAIR12_ColCC_chr5.fa" \
    --gff "${TEST_DIR}/TAIR12_chr5.cleaned.gff" \
    --out "${OUT_DIR}"
