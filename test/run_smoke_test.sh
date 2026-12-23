#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
for script in *.sh pipeline/*.sh scripts/*.sh test/*.sh; do bash -n "$script"; done
python3 -B -m unittest discover -s test -p 'test_*.py'
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
python3 -B scripts/qc.py input "$tmp" test/TAIR12_ColCC_chr5.fa test/TAIR12_chr5.cleaned.gff ''
diff -u test/expected_input.tsv "$tmp/qc/input_summary.tsv"
