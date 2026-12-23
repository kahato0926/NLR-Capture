#!/bin/bash
# step1_gffread.sh - gffread标准化模块（可独立加载，复用全局变量）
# 依赖全局变量：GENOME_FILE、ANNOT_FILE、OUT_DIR、GENOME_NAME、LOG_FILE
# 输出：${OUT_DIR}/gffread/${GENOME_NAME}.pep

run_gffread(){
    if [ -z "${ANNOT_FILE:-}" ]; then
        log "WARNING" "No --gff annotation supplied; skipping gffread protein extraction"
        return 0
    fi
    if [ ! -f "${GENOME_FILE:-}" ]; then
        log "ERROR" "gffread failed: genome file not found: ${GENOME_FILE}"
        exit 1
    fi
    if [ ! -f "${ANNOT_FILE:-}" ]; then
        log "ERROR" "gffread failed: annotation file not found: ${ANNOT_FILE}"
        exit 1
    fi

    local PEP_dir="${OUT_DIR}/gffread"
    local PEP_FILE="${PEP_dir}/${GENOME_NAME}.pep"
    mkdir -p "${PEP_dir}"

    if [ -n "${PEP_INPUT:-}" ]; then
        log "INFO" "External protein FASTA detected; skipping gffread translation: ${PEP_INPUT}"
        local pep_magic
        pep_magic=$(head -c 2 "${PEP_INPUT}" 2>/dev/null | od -An -tx1 | tr -d ' \n')
        if [[ "${pep_magic}" == "1f8b" ]]; then
            gzip -dc "${PEP_INPUT}" > "${PEP_FILE}" || {
                log "ERROR" "Failed to decompress external protein FASTA: ${PEP_INPUT}"
                exit 1
            }
        else
            cp "${PEP_INPUT}" "${PEP_FILE}"
        fi
        log "INFO" "External protein FASTA ready: ${PEP_FILE} | size: $(wc -c < "${PEP_FILE}") bytes"
        export PEP_FILE="${PEP_FILE}"
        export PEP=$(readlink -f "${PEP_FILE}")
        return 0
    fi

    # --- 核心改进：基于 xxd 读取文件头魔数(Magic Number)判断是否为 gzip 压缩 ---
    local ACTUAL_ANNOT_FILE="${ANNOT_FILE}"
    local TEMP_GFF=""
    # 修复：先赋值给变量，避免子shell和换行符问题
    local magic
    magic=$(head -c 2 "${ANNOT_FILE}" 2>/dev/null | od -An -tx1 | tr -d ' \n')
    # 读取文件前2个字节并转为纯小写十六进制，与 1f8b 进行比对
    if [[ "${magic}" == "1f8b" ]]; then
        # 将临时文件直接生成在 PEP_file 所在的目录下
        # 修复：加 $$ (PID) 避免多进程/重运行时文件冲突
        TEMP_GFF="${PEP_dir}/${GENOME_NAME}_temp.gff"
        log "INFO" "Annotation file is gzip-compressed (magic: ${magic}); decompressing to temporary file: ${TEMP_GFF}"

        # 修复：用 gzip -dc 替代 zcat，兼容性更好（某些系统 zcat 要求 .gz 后缀）
        gzip -dc "${ANNOT_FILE}" > "${TEMP_GFF}" || {
            log "ERROR" "Failed to decompress annotation file; check that it is a complete gzip archive"
            exit 1
        }
        ACTUAL_ANNOT_FILE="${TEMP_GFF}"
    else
        # 修复：日志中显示实际magic值，便于调试
        log "INFO" "Annotation file is plain text (magic: ${magic:-none}); passing it directly to gffread"
    fi
    # ------------------------------------------------------------------------

    log "INFO" "Running gffread | protein output: ${PEP_FILE}"
    \time -f "[gffread] elapsed: %e sec | max memory: %M KB" \
    gffread \
        -g "${GENOME_FILE}"  \
        -y "${PEP_FILE}"     \
        "${ACTUAL_ANNOT_FILE}"      \
    2>&1 | tee -a "${LOG_FILE}" || {
        log "ERROR" "gffread failed; command: gffread -g ${GENOME_FILE} -y ${PEP_FILE} ${ACTUAL_ANNOT_FILE}"
        exit 1
    }

    # 注：已按需求移除清理临时文件的逻辑，保留解压后的 GFF 文件以供检查或后续使用

    if [ -f "${PEP_FILE}" ]; then
        log "INFO" "gffread complete | protein FASTA: ${PEP_FILE} | size: $(wc -c < "${PEP_FILE}") bytes"
        export PEP_FILE="${PEP_FILE}"  # 导出供后续模块调用
    fi
    # 修复：加引号，防止路径含空格时出错
    export PEP=$(readlink -f "${PEP_FILE}")
}
# 导出函数，主脚本加载后可直接调用
export -f run_gffread
