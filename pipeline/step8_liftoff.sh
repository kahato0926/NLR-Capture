#!/bin/bash
# Direct (non-SLURM) Liftoff and protein extraction.

run_liftoff() {
    local log_file="${OUT_DIR}/helixer/liftoff.log"
    local liftoff_dir="${OUT_DIR}/helixer/liftoff_intermediate"
    local conda_sh="${LIFTOFF_CONDA_ROOT}/etc/profile.d/conda.sh"

    if [ "${RUN_LIFTOFF:-true}" != "true" ]; then
        log "INFO" "Skipping Liftoff (RUN_LIFTOFF=false)"
        return 0
    fi
    [ -s "${HELIXER_GFF:-}" ] || {
        log "ERROR" "Helixer GFF not found or empty: ${HELIXER_GFF:-undefined}"
        return 1
    }
    [ -s "${GENOME_FILE:-}" ] || {
        log "ERROR" "Genome FASTA not found: ${GENOME_FILE:-undefined}"
        return 1
    }
    [ -s "${MERGED_FASTA_FILE:-}" ] || {
        log "ERROR" "Merged region FASTA not found: ${MERGED_FASTA_FILE:-undefined}"
        return 1
    }
    [ -f "${conda_sh}" ] || {
        log "ERROR" "Liftoff conda.sh not found: ${conda_sh}"
        return 1
    }
    [ -d "${LIFTOFF_CONDA_ENV:-}" ] || {
        log "ERROR" "Liftoff conda environment not found: ${LIFTOFF_CONDA_ENV:-undefined}"
        return 1
    }

    mkdir -p "${OUT_DIR}/helixer" "${liftoff_dir}"
    log "INFO" "Starting Liftoff"
    log "INFO" "  annotation: ${HELIXER_GFF}"
    log "INFO" "  genome: ${GENOME_FILE}"
    log "INFO" "  target FASTA: ${MERGED_FASTA_FILE}"
    log "INFO" "  log: ${log_file}"

    if ! (
        activate_env "$LIFTOFF_CONDA_ROOT" "$LIFTOFF_CONDA_ENV" || exit 1
        cd "$liftoff_dir" || exit 1
        liftoff \
            -g "${HELIXER_GFF}" \
            -o "${LIFTOFF_GFF}" \
            -dir "${liftoff_dir}" \
            "${GENOME_FILE}" \
            "${MERGED_FASTA_FILE}" || exit 1
        gffread -y "${LIFTOFF_PEP}" -g "${GENOME_FILE}" "${LIFTOFF_GFF}"
    ) > "${log_file}" 2>&1; then
        log "ERROR" "Liftoff or gffread failed; see ${log_file}"
        tail -40 "${log_file}" | tee -a "${LOG_FILE}" || true
        return 1
    fi
    [ -s "${LIFTOFF_GFF}" ] || {
        log "ERROR" "Liftoff did not produce a GFF: ${LIFTOFF_GFF}"
        return 1
    }
    [ -s "${LIFTOFF_PEP}" ] || {
        log "ERROR" "Liftoff protein FASTA is empty: ${LIFTOFF_PEP}"
        return 1
    }
    log "INFO" "Liftoff completed: ${LIFTOFF_GFF}"
    log "INFO" "Liftoff protein FASTA: ${LIFTOFF_PEP}"
}

export -f run_liftoff
