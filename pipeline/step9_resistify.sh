#!/bin/bash
# Direct (non-SLURM) Resistify and final NLR merge.

merge_tsv_with_header() {
    local out="$1"
    shift
    local first=1
    local f
    : > "${out}"
    for f in "$@"; do
        [ -s "${f}" ] || continue
        if [ "${first}" -eq 1 ]; then
            cat "${f}" >> "${out}"
            first=0
        else
            tail -n +2 "${f}" >> "${out}"
        fi
    done
}

concat_fasta_files() {
    local out="$1"
    shift
    local f
    : > "${out}"
    for f in "$@"; do
        if [ -s "${f}" ]; then cat "${f}" >> "${out}"; fi
    done
}

init_empty_resistify_dir() {
    local dir="$1"
    mkdir -p "${dir}"
    : > "${dir}/results.tsv"
    : > "${dir}/motifs.tsv"
    : > "${dir}/nbarc.fasta"
}

run_resistify() {
    local final_dir="${OUT_DIR}/final"
    local log_file="${OUT_DIR}/logs/resistify.log"
    local conda_sh="${RESISTIFY_CONDA_ROOT}/etc/profile.d/conda.sh"
    local has_annotation="${HAS_ANNOTATION:-false}"
    local origin_resistify_dir="${OUT_DIR}/origin_resistify"
    local helixer_add_resistify_dir="${OUT_DIR}/helixer_add_resistify"
    local helixer_resistify_dir="${OUT_DIR}/helixer/helixer_resistify"
    local work_dir="${OUT_DIR}/resistify_work"
    local filter_py=""

    if [ "${RUN_RESISTIFY:-true}" != "true" ]; then
        log "INFO" "Skipping Resistify (RUN_RESISTIFY=false)"
        return 0
    fi
    [ -s "${LIFTOFF_PEP:-}" ] || {
        log "ERROR" "Liftoff protein FASTA not found: ${LIFTOFF_PEP:-undefined}"
        return 1
    }
    [ -f "${conda_sh}" ] || {
        log "ERROR" "Resistify conda.sh not found: ${conda_sh}"
        return 1
    }
    [ -d "${RESISTIFY_CONDA_ENV:-}" ] || {
        log "ERROR" "Resistify conda environment not found: ${RESISTIFY_CONDA_ENV:-undefined}"
        return 1
    }
    [ -f "${EXTRACT_PY:-}" ] || {
        log "ERROR" "EXTRACT_PY not found: ${EXTRACT_PY:-undefined}"
        return 1
    }
    [ -f "${EXTRACT_A_MERGE_B_PY:-}" ] || {
        log "ERROR" "EXTRACT_A_MERGE_B_PY not found: ${EXTRACT_A_MERGE_B_PY:-undefined}"
        return 1
    }
    filter_py="$(dirname "${EXTRACT_PY}")/filter_valid_proteins.py"
    [ -f "${filter_py}" ] || {
        log "ERROR" "filter_valid_proteins.py not found: ${filter_py}"
        return 1
    }
    if [ "${has_annotation}" = "true" ]; then
        [ -s "${PEP_ABS:-}" ] || {
            log "ERROR" "Original protein FASTA not found: ${PEP_ABS:-undefined}"
            return 1
        }
        [ -s "${NLR_GFF_ABS:-}" ] || {
            log "ERROR" "Original NLR GFF not found: ${NLR_GFF_ABS:-undefined}"
            return 1
        }
        [ -s "${LIFTOFF_GFF:-}" ] || {
            log "ERROR" "Liftoff GFF not found: ${LIFTOFF_GFF:-undefined}"
            return 1
        }
    fi

    mkdir -p "${final_dir}" "${work_dir}" "${OUT_DIR}/logs"

    # Remove files that older pipeline versions wrote into final/.  Only the
    # documented final deliverables are allowed in this directory.
    rm -rf "${final_dir}/helixer_add_resistify"
    rm -f \
        "${final_dir}/combined_nlr.tsv" \
        "${final_dir}/helixer_nlr.gff" \
        "${final_dir}/helixer_add_gene_list.txt" \
        "${final_dir}/helixer_nonoverlap_genes.gff" \
        "${final_dir}/helixer_nonoverlap_genes.pep" \
        "${final_dir}/liftoff_genes.gff" \
        "${final_dir}/liftoff_nonoverlap_genes.gff"

    rm -rf "${OUT_DIR}/helixer/liftoff_intermediate"
    find "${OUT_DIR}/helixer" -maxdepth 1 -type f -name '*.mm' -delete 2>/dev/null || true
    find "${OUT_DIR}" -maxdepth 1 -type f -name '*.mmi' -delete 2>/dev/null || true

    rm -rf "${origin_resistify_dir}" "${helixer_add_resistify_dir}" "${helixer_resistify_dir}"
    log "INFO" "Starting Resistify"
    log "INFO" "  final directory: ${final_dir}"
    log "INFO" "  log: ${log_file}"
    log "INFO" "  original annotation available: ${has_annotation}"

    rm -f "$work_dir"/{helixer_add_nlr_rename.tsv,helixer_add_excluded_proteins.tsv,helixer_nonoverlap_genes.valid.pep}
    (
        set -e
        activate_env "$RESISTIFY_CONDA_ROOT" "$RESISTIFY_CONDA_ENV"

        if [ "${has_annotation}" = "true" ]; then
            python "${filter_py}" \
                -i "${PEP_ABS}" \
                -o "${work_dir}/origin_valid_proteins.pep" \
                -e "${work_dir}/origin_excluded_proteins.tsv"
            if [ -s "${work_dir}/origin_valid_proteins.pep" ] \
                && grep -q '^>' "${work_dir}/origin_valid_proteins.pep"; then
                resistify nlr --threads "${THREADS}" \
                    "${work_dir}/origin_valid_proteins.pep" \
                    -o "${origin_resistify_dir}"
                test -f "$origin_resistify_dir/results.tsv"
                if [ "$(wc -l < "$origin_resistify_dir/results.tsv")" -gt 1 ]; then
                    python "${EXTRACT_PY}" -g "$NLR_GFF_ABS" \
                        -l "$origin_resistify_dir/results.tsv" --all -o "$final_dir/origin_nlr.gff"
                else
                    : > "$final_dir/origin_nlr.gff"
                fi
            else
                init_empty_resistify_dir "${origin_resistify_dir}"
                : > "${final_dir}/origin_nlr.gff"
            fi
        else
            # No original annotation to subtract: classify all Liftoff proteins.
            python "${filter_py}" \
                -i "${LIFTOFF_PEP}" \
                -o "${work_dir}/liftoff_valid_proteins.pep" \
                -e "${work_dir}/liftoff_excluded_proteins.tsv"
            if [ -s "${work_dir}/liftoff_valid_proteins.pep" ] \
                && grep -q '^>' "${work_dir}/liftoff_valid_proteins.pep"; then
                resistify nlr --threads "${THREADS}" \
                    "${work_dir}/liftoff_valid_proteins.pep" \
                    -o "${helixer_resistify_dir}"
            else
                init_empty_resistify_dir "${helixer_resistify_dir}"
            fi
        fi

        if [ "${has_annotation}" = "true" ]; then
            awk -F'\t' '$3 == "gene"' "${LIFTOFF_GFF}" > "${work_dir}/liftoff_genes.gff"
            if [ -s "${final_dir}/origin_nlr.gff" ]; then
                bedtools intersect \
                    -a "${work_dir}/liftoff_genes.gff" \
                    -b "${final_dir}/origin_nlr.gff" \
                    -wa -v > "${work_dir}/liftoff_nonoverlap_genes.gff"
            else
                cp "${work_dir}/liftoff_genes.gff" \
                    "${work_dir}/liftoff_nonoverlap_genes.gff"
            fi
            awk -F 'ID=' '{if (NF > 1) {split($2, a, ";"); print a[1]}}' \
                "${work_dir}/liftoff_nonoverlap_genes.gff" | sort -u > "${work_dir}/helixer_add_gene_list.txt"
            if [ -s "${work_dir}/helixer_add_gene_list.txt" ]; then
                python "${EXTRACT_PY}" \
                    -g "${LIFTOFF_GFF}" \
                    -l "${work_dir}/helixer_add_gene_list.txt" \
                    --all \
                    -o "${work_dir}/helixer_nonoverlap_genes.gff"
                gffread -y "${work_dir}/helixer_nonoverlap_genes.pep" \
                    -g "${GENOME_FILE}" "${work_dir}/helixer_nonoverlap_genes.gff"
                python "${filter_py}" \
                    -i "${work_dir}/helixer_nonoverlap_genes.pep" \
                    -o "${work_dir}/helixer_nonoverlap_genes.valid.pep" \
                    -e "${work_dir}/helixer_add_excluded_proteins.tsv"
                if [ -s "${work_dir}/helixer_nonoverlap_genes.valid.pep" ] \
                    && grep -q '^>' "${work_dir}/helixer_nonoverlap_genes.valid.pep"; then
                    resistify nlr --threads "${THREADS}" \
                        "${work_dir}/helixer_nonoverlap_genes.valid.pep" \
                        -o "${helixer_add_resistify_dir}"
                    test -f "$helixer_add_resistify_dir/results.tsv"
                    if [ "$(tail -n +2 "${helixer_add_resistify_dir}/results.tsv" | wc -l)" -gt 0 ]; then
                        python "${EXTRACT_PY}" \
                            -g "${LIFTOFF_GFF}" \
                            -l "${helixer_add_resistify_dir}/results.tsv" \
                            --all \
                            -o "${final_dir}/helixer_add_nlr.gff"
                        python "$(dirname "${EXTRACT_PY}")/rename_add_nlr.py" \
                            --gff "${final_dir}/helixer_add_nlr.gff" \
                            --map-out "${work_dir}/helixer_add_nlr_rename.tsv" \
                            --replace "${helixer_add_resistify_dir}" \
                                      "${work_dir}/helixer_add_gene_list.txt" \
                                      "${work_dir}/helixer_nonoverlap_genes.gff" \
                                      "${work_dir}/helixer_nonoverlap_genes.valid.pep" \
                                      "${work_dir}/liftoff_genes.gff" \
                                      "${work_dir}/liftoff_nonoverlap_genes.gff"
                    else
                        : > "${final_dir}/helixer_add_nlr.gff"
                    fi
                else
                    rm -rf "${helixer_add_resistify_dir}"
                    : > "${final_dir}/helixer_add_nlr.gff"
                fi
            else
                rm -rf "${helixer_add_resistify_dir}"
                : > "${final_dir}/helixer_add_nlr.gff"
            fi

            cat "${final_dir}/origin_nlr.gff" > "${final_dir}/combined_nlr.gff"
            cat "${final_dir}/helixer_add_nlr.gff" >> "${final_dir}/combined_nlr.gff"
            if [ -s "${final_dir}/combined_nlr.gff" ]; then
                gffread -y "${final_dir}/combined_nlr.pep" \
                    -g "${GENOME_FILE}" "${final_dir}/combined_nlr.gff"
            else
                : > "${final_dir}/combined_nlr.pep"
            fi

            if [ -s "${helixer_add_resistify_dir}/results.tsv" ]; then
                merge_tsv_with_header "${final_dir}/results.tsv" \
                    "${origin_resistify_dir}/results.tsv" \
                    "${helixer_add_resistify_dir}/results.tsv"
            else
                cp "${origin_resistify_dir}/results.tsv" "${final_dir}/results.tsv"
            fi

            merge_tsv_with_header "${final_dir}/motifs.tsv" \
                "${origin_resistify_dir}/motifs.tsv" \
                "${helixer_add_resistify_dir}/motifs.tsv"
            concat_fasta_files "${final_dir}/nbarc.fasta" \
                "${origin_resistify_dir}/nbarc.fasta" \
                "${helixer_add_resistify_dir}/nbarc.fasta"
        fi
    ) > "${log_file}" 2>&1

    log "INFO" "Resistify completed"
    if [ -s "${final_dir}/combined_nlr.gff" ]; then
        log "INFO" "Final GFF: ${final_dir}/combined_nlr.gff"
    fi
    if [ -s "${final_dir}/results.tsv" ]; then
        log "INFO" "Final TSV: ${final_dir}/results.tsv"
    fi
    if [ -s "${final_dir}/combined_nlr.pep" ]; then
        log "INFO" "Final protein FASTA: ${final_dir}/combined_nlr.pep"
    fi
}

export -f run_resistify
