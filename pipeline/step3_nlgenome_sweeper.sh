#!/bin/bash
# step3_nlgenome_sweeper.sh - version 3
# Standalone NLGenomeSweeper replacement.
#
# No NLGenomeSweeper executable is required.  The two-pass candidate search is
# implemented by nlgs3.py, while the output layout remains compatible with the
# original tool so step4_nhmmer.sh can consume profiler/*consensus.txt.fa.

run_nlgenome_sweeper() {
    local check_pass=0
    local threads_used="${THREADS:-1}"
    local slop_bp="${SLOP_BP:-}"
    local python_bin="${NLGS3_PYTHON:-python3}"
    local nlgs3_script="${NLGS3_SCRIPT:-}"
    local nlgs3_consensus="${NLGS3_CONSENSUS:-}"
    local nlgs3_profiler_reference="${NLGS3_PROFILE_REFERENCE:-}"
    local nlg_outdir="${OUT_DIR}/step3_nlgenome_sweeper"
    local species="${GENOME_NAME}"
    local raw_bed="${nlg_outdir}/NLGenomeSweeper/02_domain_identification/All_candidates.bed"
    local final_bed="${nlg_outdir}/${species}_nlr_${slop_bp}bpflanking_merged.bed"
    local fai_file="${GENOME_FILE}.fai"
    local stdout_log="${nlg_outdir}/nlgs3.stdout.log"
    local stderr_log="${nlg_outdir}/nlgs3.stderr.log"
    local bedtools_err="${nlg_outdir}/nlgs3.bedtools.err"

    if ! [[ "${slop_bp}" =~ ^[0-9]+$ ]]; then
        log "ERROR" "Step3 stopped: SLOP_BP must be a non-negative integer -> ${slop_bp:-undefined}"
        check_pass=1
    fi
    if [ -z "${GENOME_FILE:-}" ] || [ ! -f "${GENOME_FILE}" ]; then
        log "ERROR" "Step3 stopped: genome file undefined or not found -> ${GENOME_FILE:-undefined}"
        check_pass=1
    fi
    if [ -z "${OUT_DIR:-}" ]; then
        log "ERROR" "Step3 stopped: OUT_DIR is not defined"
        check_pass=1
    fi
    if [ -z "${nlgs3_script}" ] || [ ! -f "${nlgs3_script}" ]; then
        log "ERROR" "Step3 stopped: NLGS3_SCRIPT not found -> ${nlgs3_script:-undefined}"
        check_pass=1
    fi
    if [ -z "${nlgs3_consensus}" ] || [ ! -f "${nlgs3_consensus}" ]; then
        log "ERROR" "Step3 stopped: NLGS3_CONSENSUS not found -> ${nlgs3_consensus:-undefined}"
        check_pass=1
    fi
    if [ -z "${nlgs3_profiler_reference}" ] || [ ! -f "${nlgs3_profiler_reference}" ]; then
        log "ERROR" "Step3 stopped: NLGS3_PROFILE_REFERENCE not found -> ${nlgs3_profiler_reference:-undefined}"
        check_pass=1
    fi
    if ! command -v "${python_bin}" >/dev/null 2>&1; then
        log "ERROR" "Step3 stopped: Python is unavailable -> ${python_bin}"
        check_pass=1
    fi
    for tool in samtools bedtools; do
        if ! command -v "${tool}" >/dev/null 2>&1; then
            log "ERROR" "Step3 stopped: required tool is missing: ${tool}"
            check_pass=1
        fi
    done
    if [ "${check_pass}" -ne 0 ]; then
        exit 1
    fi

    mkdir -p "${nlg_outdir}" || {
        log "ERROR" "Step3 stopped: failed to create output directory -> ${nlg_outdir}"
        exit 1
    }
    if [ ! -f "${fai_file}" ]; then
        log "INFO" "Step3: genome index missing; creating: ${fai_file}"
        samtools faidx "${GENOME_FILE}" || {
            log "ERROR" "Step3 stopped: samtools faidx failed"
            exit 1
        }
    fi

    log "INFO" "========================================"
    log "INFO" "Step3: starting standalone NLGS3 (no NLGenomeSweeper dependency)"
    log "INFO" "========================================"
    log "INFO" "Sample: ${species} | flanking: ${slop_bp}bp | threads: ${threads_used}"
    log "INFO" "Input genome: $(basename "${GENOME_FILE}")"
    log "INFO" "NLGS3 script: ${nlgs3_script}"
    log "INFO" "Output directory: ${nlg_outdir}"

    if ! /usr/bin/time -f "[NLGS3] elapsed: %e sec | memory: %M KB | CPU: %P | exit: %x" \
        -o "${nlg_outdir}/${species}_nlgs3_time.log" \
        "${python_bin}" "${nlgs3_script}" \
        --genome "${GENOME_FILE}" \
        --out "${nlg_outdir}" \
        --threads "${threads_used}" \
        --flank-bp 10000 \
        --consensus "${nlgs3_consensus}" \
        --profile-reference "${nlgs3_profiler_reference}" \
        --overwrite \
        >"${stdout_log}" 2>"${stderr_log}"; then
        log "ERROR" "Step3 stopped: NLGS3 failed"
        log "ERROR" "  stdout: ${stdout_log}"
        log "ERROR" "  stderr: ${stderr_log}"
        tail -40 "${stderr_log}" | tee -a "${LOG_FILE}" || true
        exit 1
    fi
    cat "${nlg_outdir}/${species}_nlgs3_time.log" | tee -a "${LOG_FILE}"
    rm -f "${nlg_outdir}/${species}_nlgs3_time.log"

    if [ ! -f "${raw_bed}" ]; then
        log "ERROR" "Step3 stopped: NLGS3 did not produce candidate BED -> ${raw_bed}"
        exit 1
    fi

    if [ ! -s "${raw_bed}" ]; then
        : > "${final_bed}"
        export NLG_RAW_BED="${raw_bed}"
        export NLG_FINAL_BED="${final_bed}"
        export NLG_OUTDIR="${nlg_outdir}"
        export NLG_CANDIDATE_NUM=0
        log "WARNING" "NLGS3 found no candidates; continuing with other candidate sources"
        return 0
    fi

    local raw_count
    raw_count=$(wc -l < "${raw_bed}" | awk '{print $1}')
    log "INFO" "NLGS3 raw candidate BED lines: ${raw_count}"
    log "INFO" "Starting bedtools processing: ${slop_bp}bp flanking -> sort -> merge"

    if ! bedtools slop -b "${slop_bp}" -s -i "${raw_bed}" -g "${fai_file}" 2>"${bedtools_err}" \
        | bedtools sort -i - 2>>"${bedtools_err}" \
        | awk -v OFS='\t' '{print $1, $2, $3, $4, ".", ($2<$3?"+":"-")}' 2>>"${bedtools_err}" \
        | bedtools merge -s -d 1 -c 1,5,6 -o distinct,distinct,distinct > "${final_bed}" 2>>"${bedtools_err}"; then
        log "ERROR" "Step3 stopped: bedtools processing failed"
        log "ERROR" "  bedtools error log: ${bedtools_err}"
        exit 1
    fi
    if [ ! -s "${final_bed}" ]; then
        log "ERROR" "Step3 stopped: bedtools produced no valid BED -> ${final_bed}"
        exit 1
    fi

    local final_count
    final_count=$(wc -l < "${final_bed}" | awk '{print $1}')
    export NLG_RAW_BED="${raw_bed}"
    export NLG_FINAL_BED="${final_bed}"
    export NLG_OUTDIR="${nlg_outdir}"
    export NLG_CANDIDATE_NUM="${raw_count}"
    log "INFO" "Step3 complete: ${raw_count} candidates; ${final_count} merged ${slop_bp}bp-flanking rows"
    log "INFO" "  - NLGS3 output: ${nlg_outdir}"
    log "INFO" "  - raw candidate BED: ${raw_bed}"
    log "INFO" "  - flanking merged BED: ${final_bed}"
}

export -f run_nlgenome_sweeper
