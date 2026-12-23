#!/bin/bash
# Step5: 合并所有有效BED区域 | 纯函数+export -f | 适配Step1/3/4导出变量 | 保留原日志/逻辑
# 依赖：主pipeline全局变量 GENOME_NAME/OUT_DIR/LOG_FILE/SLOP_BP
# 依赖：Step1/3/4导出变量 NLR_SLOP_BED_FILE/NLG_FINAL_BED/NHMMER_FINAL_BED（任一有效即可）
# 输出：export MERGE_DIR/MERGED_BED_FILE/MERGED_FASTA_FILE + export -f merge_bed_regions

#=======================================[merge BED]==========================================
merge_bed_regions() {
    # 读取全局参数，无则赋默认值（与前序step保持一致）
    local SLOP_BP="${SLOP_BP:-20000}"
    # 定义合并输出路径（与前序step目录命名风格统一）
    local merge_dir="${OUT_DIR}/helixer"
    local final_bed="${merge_dir}/${GENOME_NAME}_merged_${SLOP_BP}bpflanking.bed"
    local final_fasta="${merge_dir}/${GENOME_NAME}_merged_regions.fa"
    
    # 目录创建+确保目录存在
    mkdir -p "${merge_dir}" || exit 1

    # 收集有效BED文件（🔥 空值容错：${变量:-} 避免unbound variable报错）
    local bed_files=()
    local nlr_slop_bp="$SLOP_BP"
    if [ -z "${NLR_SLOP_BED_FILE:-}" ] || [ ! -s "${NLR_SLOP_BED_FILE:-}" ]; then
        NLR_SLOP_BED_FILE=$(readlink -f "${OUT_DIR}/step2_nlr_annotator/${GENOME_NAME}_nlr-annotator_${nlr_slop_bp}bpflanking.bed" 2>/dev/null || true)
    fi
    [ -n "${NLR_SLOP_BED_FILE:-}" ] && [ -s "${NLR_SLOP_BED_FILE:-}" ] && bed_files+=("${NLR_SLOP_BED_FILE}")
    [ -n "${NLG_FINAL_BED:-}" ] && [ -s "${NLG_FINAL_BED:-}" ] && bed_files+=("${NLG_FINAL_BED}")
    [ -n "${NHMMER_FINAL_BED:-}" ] && [ -s "${NHMMER_FINAL_BED:-}" ] && bed_files+=("${NHMMER_FINAL_BED}")

    # 校验有效BED文件数量，无则终止并报错
    if [ ${#bed_files[@]} -eq 0 ]; then
        log "ERROR" "No valid BED files to merge; stopping pipeline" >> "${LOG_FILE}"
        exit 1
    fi
    log "INFO" "Merging ${#bed_files[@]} BED files: ${bed_files[*]}" >> "${LOG_FILE}"

    # 合并BED（先排序再合并，去重去重叠区域，保留原日志重定向）
    cat "${bed_files[@]}" | bedtools sort -i - | bedtools merge -i - > "${final_bed}" 2>> "${LOG_FILE}" || {
        log "ERROR" "BED sorting/merging failed" >> "${LOG_FILE}"
        exit 1
    }

    # 导出Step5全局变量（与前序step export形式完全一致）
    export MERGE_DIR="${merge_dir}"
    export MERGED_BED_FILE="${final_bed}"
    export MERGED_FASTA_FILE="${final_fasta}"
    log "INFO" "BED regions merged; final BED: ${MERGED_BED_FILE}" >> "${LOG_FILE}"
}

# 关键：与前序step一致，导出函数供主pipeline跨环境/子shell调用
export -f merge_bed_regions
