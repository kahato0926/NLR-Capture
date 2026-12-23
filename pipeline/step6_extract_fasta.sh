#!/bin/bash
# Step6: 从合并BED提取基因组FASTA序列 | 纯函数+export -f | 适配Step5导出变量 | 保留原耗时统计/日志逻辑
# 依赖：主pipeline全局变量 GENOME_FILE/LOG_FILE
# 依赖：Step5导出变量 MERGED_BED_FILE/MERGED_FASTA_FILE（必须有效）
# 输出：无新变量导出（流程最终步） + export -f extract_region_fasta

#========================================[extract fasta]=====================================
extract_region_fasta() {
    # 🔥 空值容错+前置校验：Step5核心变量判空，避免unbound variable报错
    if [ -z "${MERGED_BED_FILE:-}" ] || [ -z "${MERGED_FASTA_FILE:-}" ]; then
        log "ERROR" "Step5 variables MERGED_BED_FILE/MERGED_FASTA_FILE are undefined; run merge_bed_regions first" >> "${LOG_FILE}"
        exit 1
    fi

    local fai_file="${GENOME_FILE}.fai"
    # 检查核心依赖文件（合并BED+基因组文件）
    [ ! -f "${MERGED_BED_FILE:-}" ] && { log "ERROR" "Step5 merged BED is missing or undefined: ${MERGED_BED_FILE}" >> "${LOG_FILE}"; exit 1; }
    [ ! -f "${GENOME_FILE:-}" ] && { log "ERROR" "Genome file is missing or undefined: ${GENOME_FILE}" >> "${LOG_FILE}"; exit 1; }

    # 自动创建基因组索引（失败则直接退出，保证后续提取正常）
    if [ ! -f "${fai_file}" ]; then
        samtools faidx "${GENOME_FILE}" 2>> "${LOG_FILE}" || { log "ERROR" "samtools failed to create the genome index" >> "${LOG_FILE}"; exit 1; }
    fi

    # 提取序列（保留原time耗时统计、bedtools参数、日志重定向逻辑）
    log "INFO" "Extracting genomic sequences from merged BED; output FASTA: ${MERGED_FASTA_FILE}" >> "${LOG_FILE}"
    \time -f "[bedtools getfasta] elapsed: %e sec | max memory: %M KB" -o - \
        bedtools getfasta -fi "${GENOME_FILE}" -bed "${MERGED_BED_FILE}" -fo "${MERGED_FASTA_FILE}" -name >> "${LOG_FILE}" 2>&1 || {
        log "ERROR" "bedtools getfasta failed; stopping pipeline" >> "${LOG_FILE}"
        exit 1
    }

    if [ ! -s "${MERGED_FASTA_FILE}" ] || ! grep -q '^>' "${MERGED_FASTA_FILE}"; then
        log "ERROR" "Extracted region FASTA is empty: ${MERGED_FASTA_FILE}" >> "${LOG_FILE}"
        exit 1
    fi

    # 统计并打印结果（保留原统计维度，日志格式统一）
    local seq_count
    local fasta_size
    seq_count=$(grep -c "^>" "${MERGED_FASTA_FILE}" || true)
    fasta_size=$(wc -c < "${MERGED_FASTA_FILE}")
    log "INFO" "Genomic sequence extraction completed" >> "${LOG_FILE}"
    log "INFO" "  - extracted sequences: ${seq_count}" >> "${LOG_FILE}"
    log "INFO" "  - FASTA size: ${fasta_size} bytes" >> "${LOG_FILE}"
    log "INFO" "  - FASTA path: ${MERGED_FASTA_FILE}" >> "${LOG_FILE}"
    log "INFO" "========================================" >> "${LOG_FILE}"
    log "INFO" "===== NLR annotation region preparation complete =====" >> "${LOG_FILE}"
    log "INFO" "========================================" >> "${LOG_FILE}"
}

# 关键：与前序所有step一致，导出函数供主pipeline跨环境/子shell调用
export -f extract_region_fasta
