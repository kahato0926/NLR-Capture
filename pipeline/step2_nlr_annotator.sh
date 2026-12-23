#!/bin/bash
# step2_nlr_annotator.sh - 修复printf %M格式错误 + 强制调用GNU /usr/bin/time + 🔥 修复日志混入BED文件问题
# 依赖全局变量：GENOME_FILE、THREADS、OUT_DIR、GENOME_NAME、LOG_FILE、ANNOTATOR_DIR
# 输出：NLR_GFF_FILE、NLR_BED_FILE、NLR_SLOP_BED_FILE

run_nlr_annotator() {
    # 配置变量读取 + 兜底
    local SOFTDIR="${ANNOTATOR_DIR:-}"
    local SLOP_BP="${SLOP_BP:-50000}"
    local THREADS_USED="${THREADS:-1}"

    # 前置强校验
    if [ -z "${SOFTDIR}" ]; then
        log "ERROR" "NLR-Annotator stopped: ANNOTATOR_DIR is not defined in the configuration"
        exit 1
    fi
    if [ -z "${GENOME_FILE:-}" ] || [ ! -f "${GENOME_FILE}" ]; then
        log "ERROR" "NLR-Annotator stopped: genome file missing or undefined: ${GENOME_FILE:-}"
        exit 1
    fi
    if [ "${THREADS_USED}" -eq 1 ] && [ -z "${THREADS:-}" ]; then
        log "WARNING" "THREADS is not defined; NLR-Annotator will use 1 thread"
    fi

    # 校验核心依赖文件
    local jar_path="${SOFTDIR}/NLR-Annotator-v2.1b.jar"
    local mot_path="${SOFTDIR}/mot.txt"
    local store_path="${SOFTDIR}/store.txt"
    for file in "$jar_path" "$mot_path" "$store_path"; do
        if [ ! -f "$file" ]; then
            log "ERROR" "NLR-Annotator stopped: required dependency not found: $file"
            exit 1
        fi
    done

    # 定义标准化路径
    local nlr_output_dir="${OUT_DIR}/step2_nlr_annotator"
    mkdir -p "${nlr_output_dir}"
    local log_out="${nlr_output_dir}/${GENOME_NAME}_nlr_annotator.out"
    local log_err="${nlr_output_dir}/${GENOME_NAME}_nlr_annotator.err"
    local gff_file="${nlr_output_dir}/${GENOME_NAME}_nlr-annotator.gff"
    local bed_file="${nlr_output_dir}/${GENOME_NAME}_nlr-annotator.bed"
    local slop_bed_file="${nlr_output_dir}/${GENOME_NAME}_nlr-annotator_${SLOP_BP}bpflanking.bed"
    local fai_file="${GENOME_FILE}.fai"
    # 🔥 新增：临时time统计文件（单独存储，避免流混合）
    local time_tmp_log="${nlr_output_dir}/${GENOME_NAME}_time_tmp.log"
    rm -f "${time_tmp_log}" # 清空旧的临时文件

    # 🔥 修复1：转义%为%%，避免printf解析为格式化符；强制指定/usr/bin/time（GNU版，支持%M）
    local TIME_CMD="/usr/bin/time"
    local TIME_FORMAT="[NLR-Annotator] sample: ${GENOME_NAME} | step: %s | elapsed: %e sec | max memory: %%M KB | CPU: %P | exit: %x"
    # 校验GNU time是否存在
    if [ ! -f "${TIME_CMD}" ]; then
        log "WARNING" "GNU /usr/bin/time not found; using shell time without memory statistics"
        TIME_CMD="time"
        TIME_FORMAT="[NLR-Annotator] sample: ${GENOME_NAME} | step: %s | elapsed: %e sec | CPU: %P | exit: %x"
    fi

    log "INFO" "========================================"
    log "INFO" "Starting NLR-Annotator | sample: ${GENOME_NAME}"
    log "INFO" "Configuration: tool directory=${SOFTDIR} | flanking=${SLOP_BP}bp | threads=${THREADS_USED}"
    log "INFO" "Start time: $(date +'%Y-%m-%d %H:%M:%S')"
    log "INFO" "Logs: stdout=${log_out} | stderr=${log_err}"
    log "INFO" "========================================"

    # 核心命令执行：🔥 修复2：time的-o指定输出文件，避免和printf冲突
    if ${TIME_CMD} -f "${TIME_FORMAT}" -o "${time_tmp_log}" \
        java -jar "${jar_path}" \
        -i "${GENOME_FILE}" \
        -t "${THREADS_USED}" \
        -x "${mot_path}" \
        -y "${store_path}" \
        -g "${gff_file}" > "${log_out}" 2> "${log_err}"; then

        # 读取time统计结果并打印到全局日志
        if [ -f "${time_tmp_log}" ]; then
            sed -i "s/%s/core annotation/" "${time_tmp_log}"
            cat "${time_tmp_log}" | tee -a "${LOG_FILE}"
            rm -f "${time_tmp_log}"
        fi
        log "INFO" "NLR-Annotator core command completed; starting post-processing"

        # 创建faidx索引
        if [ ! -f "${fai_file}" ]; then
            log "INFO" "Genome FASTA index missing; creating: ${fai_file}"
            # 🔥 修复3：隔离time日志和samtools输出，用临时文件存储time统计，避免流混合
            if ${TIME_CMD} -f "${TIME_FORMAT}" -o "${time_tmp_log}" \
                samtools faidx "${GENOME_FILE}" 2>> "${log_err}"; then
                sed -i "s/%s/create FAIDX index/" "${time_tmp_log}"
                cat "${time_tmp_log}" | tee -a "${LOG_FILE}"
                rm -f "${time_tmp_log}"
                log "INFO" "samtools faidx index created"
            else
                log "ERROR" "samtools faidx failed; stopping step"
                [ -f "${time_tmp_log}" ] && rm -f "${time_tmp_log}"
                exit 1
            fi
        else
            log "INFO" "Genome FASTA index already exists; skipping creation"
        fi

        # GFF转BED
        log "INFO" "Converting GFF annotation to BED: ${bed_file}"
        if awk -v OFS='\t' '!/^#/{split($9,a,";");sub(/name=/,"",a[1]);print $1,$4-1,$5,a[1],".",$7}' \
            "${gff_file}" > "${bed_file}" 2>> "${log_err}"; then
            log "INFO" "GFF to BED conversion completed"
        else
            log "ERROR" "GFF to BED conversion failed; stopping step"
            exit 1
        fi

        # bedtools slop扩展侧翼 🔥 修复3：核心修复点，彻底隔离日志和BED内容
        log "INFO" "Extending regions by ${SLOP_BP} bp with bedtools slop: ${slop_bed_file}"
        if ${TIME_CMD} -f "${TIME_FORMAT}" -o "${time_tmp_log}" \
            bedtools slop -b "${SLOP_BP}" -s -i "${bed_file}" -g "${fai_file}" > "${slop_bed_file}" 2>> "${log_err}"; then
            # 替换步骤占位符并写入全局日志
            sed -i "s/%s/flanking extension/" "${time_tmp_log}"
            cat "${time_tmp_log}" | tee -a "${LOG_FILE}"
            rm -f "${time_tmp_log}"
            log "INFO" "bedtools slop extension completed"
        else
            log "ERROR" "bedtools slop extension failed; stopping step"
            [ -f "${time_tmp_log}" ] && rm -f "${time_tmp_log}"
            exit 1
        fi

        # 成功汇总+导出全局变量
        log "INFO" "========================================"
        log "INFO" "NLR-Annotator completed | sample: ${GENOME_NAME}"
        log "INFO" "End time: $(date +'%Y-%m-%d %H:%M:%S')"
        log "INFO" "Core output files:"
        log "INFO" "  - annotation GFF: ${gff_file}"
        log "INFO" "  - annotation BED: ${bed_file}"
        log "INFO" "  - ${SLOP_BP}bp flanking BED: ${slop_bed_file}"
        log "INFO" "========================================"
        export NLR_GFF_FILE="${gff_file}"
        export NLR_BED_FILE="${bed_file}"
        export NLR_SLOP_BED_FILE="${slop_bed_file}"

    else
        # 失败处理：读取time统计结果
        if [ -f "${time_tmp_log}" ]; then
            sed -i "s/%s/core annotation failed/" "${time_tmp_log}"
            cat "${time_tmp_log}" | tee -a "${LOG_FILE}"
            rm -f "${time_tmp_log}"
        fi
        log "ERROR" "========================================"
        log "ERROR" "NLR-Annotator core command failed | sample: ${GENOME_NAME}"
        log "ERROR" "Failure time: $(date +'%Y-%m-%d %H:%M:%S')"
        log "ERROR" "Debug log paths:"
        log "ERROR" "  - stdout log: ${log_out}"
        log "ERROR" "  - stderr log: ${log_err}"
        # 🔥 关键：查看Java执行的实际错误（核心命令失败的根本原因）
        log "ERROR" "Core error details (Java log):"
        cat "${log_err}" | tee -a "${LOG_FILE}"
        log "ERROR" "========================================"
        exit 1
    fi
}
# 导出函数，主脚本加载后可直接调用
export -f run_nlr_annotator
