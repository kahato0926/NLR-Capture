#!/bin/bash
# Direct (non-SLURM) Helixer execution.

run_helixer() {
    local script="${HELIXER_SCRIPT:-}"
    local merged_fasta="${MERGED_FASTA_FILE:-}"
    local out_gff="${HELIXER_GFF:-}"
    local lineage="${HELIXER_LINEAGE:-land_plant}"
    local log_file="${OUT_DIR}/helixer/helixer.log"

    if [ "${RUN_HELIXER:-true}" != "true" ]; then
        log "INFO" "Skipping Helixer (RUN_HELIXER=false)"
        return 0
    fi
    [ -n "${script}" ] && [ -f "${script}" ] || {
        log "ERROR" "Helixer script not found: ${script:-undefined}"
        return 1
    }
    [ -s "${merged_fasta}" ] || {
        log "ERROR" "Merged region FASTA not found or empty: ${merged_fasta:-undefined}"
        return 1
    }
    [ -n "${out_gff}" ] || {
        log "ERROR" "HELIXER_GFF is not defined"
        return 1
    }

    mkdir -p "${OUT_DIR}/helixer"
    log "INFO" "Starting Helixer"
    log "INFO" "  input FASTA: ${merged_fasta}"
    log "INFO" "  output GFF: ${out_gff}"
    log "INFO" "  lineage: ${lineage}"
    log "INFO" "  log: ${log_file}"

    if ! bash "${script}" "${merged_fasta}" "${out_gff}" "${lineage}" \
        > "${log_file}" 2>&1; then
        log "ERROR" "Helixer failed; see ${log_file}"
        tail -40 "${log_file}" | tee -a "${LOG_FILE}" || true
        return 1
    fi
    [ -s "${out_gff}" ] || {
        log "ERROR" "Helixer did not produce a non-empty GFF: ${out_gff}"
        return 1
    }
    log "INFO" "Helixer completed: ${out_gff}"
}

export -f run_helixer
