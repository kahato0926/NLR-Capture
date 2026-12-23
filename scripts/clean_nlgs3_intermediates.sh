#!/bin/bash
# Clean NLGS3 / NLGenomeSweeper-compatible intermediate files.
#
# Usage:
#   bash clean_nlgs3_intermediates.sh <pipeline_output_dir> [options]
#
# Safe default: dry-run.  Nothing is removed unless --apply is supplied.
#
# Core files are always preserved:
#   step3_nlgenome_sweeper/*_nlr_*bpflanking_merged.bed
#   step3_nlgenome_sweeper/NLGenomeSweeper/02_domain_identification/All_candidates.bed
#   step3_nlgenome_sweeper/NLGenomeSweeper/Species_specific_consensus.fa
#   step4_nhmmer/*_nhmmer_*bpflanking.bed
#   pipeline.log, nlgs.log, summary.tsv and completion flags
#
# --after-nhmmer removes the profiler cluster FASTA files as well.  Use it
# only after step4_nhmmer.sh has completed.

set -euo pipefail

usage() {
    sed -n '2,26p' "$0" | sed 's/^# \{0,1\}//'
}

target=""
apply=false
after_nhmmer=false
include_nhmmer=false

while [ $# -gt 0 ]; do
    case "$1" in
        --apply)
            apply=true
            shift
            ;;
        --after-nhmmer)
            after_nhmmer=true
            shift
            ;;
        --include-nhmmer)
            include_nhmmer=true
            shift
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        -*)
            echo "Unknown argument: $1" >&2
            usage >&2
            exit 2
            ;;
        *)
            [ -z "${target}" ] || {
                echo "Only one output directory may be specified" >&2
                exit 2
            }
            target="$1"
            shift
            ;;
    esac
done

[ -n "${target}" ] || {
    usage >&2
    exit 2
}
[ -d "${target}" ] || {
    echo "Directory not found: ${target}" >&2
    exit 2
}

target="$(readlink -f "${target}")"
if [ -d "${target}/step3_nlgenome_sweeper" ]; then
    step3="${target}/step3_nlgenome_sweeper"
    step4="${target}/step4_nhmmer"
elif [ -d "${target}/NLGenomeSweeper" ]; then
    step3="${target}"
    step4="$(dirname "${target}")/step4_nhmmer"
else
    echo "No step3_nlgenome_sweeper/NLGenomeSweeper directory found under: ${target}" >&2
    exit 2
fi

nlg="${step3}/NLGenomeSweeper"
genome_search="${nlg}/01_candidate_identification/genome_search"
profiler="${genome_search}/profiler"
removed=0
removed_bytes=0

remove_path() {
    local path="$1"
    [ -e "${path}" ] || [ -L "${path}" ] || return 0
    local size
    size=$(du -sb "${path}" 2>/dev/null | awk '{print $1}')
    size="${size:-0}"
    removed=$((removed + 1))
    removed_bytes=$((removed_bytes + size))
    if [ "${apply}" = true ]; then
        rm -rf -- "${path}"
        printf 'REMOVED\t%s\t%s bytes\n' "${path}" "${size}"
    else
        printf 'WOULD_REMOVE\t%s\t%s bytes\n' "${path}" "${size}"
    fi
}

remove_glob() {
    local pattern="$1"
    local path
    for path in ${pattern}; do
        [ -e "${path}" ] || [ -L "${path}" ] || continue
        remove_path "${path}"
    done
}

echo "target=${target}"
echo "mode=$([ "${apply}" = true ] && echo APPLY || echo DRY_RUN)"
echo "after_nhmmer=${after_nhmmer} include_nhmmer=${include_nhmmer}"
echo

# Round-specific files: they are no longer needed after the final merged BED
# has been produced.
remove_path "${genome_search}/first_pass"
remove_path "${genome_search}/second_pass"
remove_path "${genome_search}/Candidate_sites.with_flanking.fa"
remove_path "${genome_search}/Candidate_sites.wflanking.txt"
remove_path "${genome_search}/candidate_sites.bed"
remove_path "${genome_search}/All_candidates.bed"
remove_path "${genome_search}/Species_specific_consensus.fa"
remove_path "${genome_search}/profiler_file.fa"
remove_path "${nlg}/02_domain_identification/Candidate_sites.with_flanking.fa"

# Duplicate convenience files written by nlgs3.py.  The authoritative final
# candidate BED remains at step3_nlgenome_sweeper/*_nlr_*bpflanking_merged.bed.
remove_path "${step3}/candidates.raw.bed"
remove_glob "${step3}/candidates.*bp.bed"
remove_path "${step3}/candidate_regions.fa"

# Empty diagnostic files carry no information.  Non-empty ones are retained so
# a failed run can still be debugged.
if [ -d "${step3}" ]; then
    for path in \
        "${step3}/nlgs3.stdout.log" \
        "${step3}/nlgs3.stderr.log" \
        "${step3}/nlgs3.bedtools.err"; do
        [ -f "${path}" ] && [ ! -s "${path}" ] && remove_path "${path}"
    done
fi

if [ -d "${profiler}" ]; then
    if [ "${after_nhmmer}" = true ]; then
        remove_path "${profiler}"
    else
        # Keep *consensus.txt.fa until nhmmer has consumed them.
        while IFS= read -r -d '' path; do
            remove_path "${path}"
        done < <(find "${profiler}" -maxdepth 1 -type f ! -name '*consensus.txt.fa' -print0)
    fi
fi

if [ "${include_nhmmer}" = true ] && [ -d "${step4}" ]; then
    # Keep the final union BED and the consensus list.  Delete per-profile
    # HMM/alignment/nhmmer output.
    while IFS= read -r -d '' path; do
        remove_path "${path}"
    done < <(find "${step4}" -maxdepth 1 -type f \
        ! -name '*_nhmmer_*bpflanking.bed' \
        ! -name 'all_consensus.txt' \
        -print0)
fi

# Remove only empty directories; never remove the step3/step4 roots.
if [ "${apply}" = true ]; then
    find "${nlg}/01_candidate_identification" -type d -empty -delete 2>/dev/null || true
    find "${step4}" -type d -empty -delete 2>/dev/null || true
fi

echo
printf 'TOTAL\t%s paths\t%s bytes\n' "${removed}" "${removed_bytes}"
if [ "${apply}" = false ]; then
    echo "No files deleted; add --apply to execute the cleanup."
fi
