#!/bin/bash
# init_env.sh - 分析环境初始化模块
# 功能：提取基因组名+创建输出子目录+绑定日志文件+导出全局环境变量
# 依赖：需先加载log.sh模块（提供log日志函数）
# 前置：需提前定义GENOME_FILE、output_dir全局变量（由parse_args.sh导出）

init_env() {
    # 第一步：校验前置变量是否存在（parse_args必须已导出GENOME_FILE和output_dir）
    if [ -z "${GENOME_FILE_first:-}" ] || [ -z "${output_dir:-}" ] || [ -z "${GENOME_FILE:-}" ]; then
        log "ERROR" "Environment initialization failed: missing GENOME_FILE/output_dir (run argument parsing first)"
        exit 1
    fi
    # 校验基因组文件是否存在
    if [ ! -f "${GENOME_FILE_first}" ]; then
        log "ERROR" "Environment initialization failed: genome file not found: ${GENOME_FILE_first}"
        exit 1
    fi

    # 第二步：提取基因组名（支持fa/fasta/fna后缀，忽略大小写，兼容带路径的文件名）
    # basename提取纯文件名 → sed正则删除后缀（i忽略大小写）
    GENOME_NAME=$(basename "${GENOME_FILE_first}" | sed -E 's/\.(fa|fasta|fna)$//i')
    # 校验基因组名提取是否成功
    if [ -z "${GENOME_NAME}" ]; then
        log "ERROR" "Environment initialization failed: cannot derive genome name from ${GENOME_FILE_first} (check file suffix)"
        exit 1
    fi

    # 第三步：定义核心路径（输出目录复用解析结果，日志文件绑定到输出目录）
    OUT_DIR="${output_dir}"  # 统一输出目录变量名（大写，符合生信规范）
    # LOG_FILE 一旦切换到这里，log() 就会立即写入该路径；必须先建好目录。
    if ! mkdir -p "${OUT_DIR}/logs"; then
        log "ERROR" "Cannot create log directory: ${OUT_DIR}/logs (check permissions)"
        exit 1
    fi
    LOG_FILE="${OUT_DIR}/logs/pipeline.log"  # 日志文件归档到 logs/

    # 第四步：创建输出目录（含子目录），mkdir -p确保父目录存在，{}批量创建子目录
    # 保留你定义的子目录：nhmmer、tblastn、NLR-annotator、gffread
    log "INFO" "Creating output directory and subdirectories: ${OUT_DIR}"
    mkdir -p "${OUT_DIR}/gffread" "${OUT_DIR}/logs" || {
        log "ERROR" "Cannot create output directory/subdirectories: ${OUT_DIR} (check permissions)"
        exit 1
    }
    # 第五步：导出全局环境变量（供所有后续模块/流程调用）
    export GENOME_NAME OUT_DIR LOG_FILE
    # Resume mode keeps the existing log; a fresh run starts a new log.
    if [ "${RESUME:-false}" = "true" ]; then
        touch "${LOG_FILE}"
    else
        > "${LOG_FILE}"
    fi

    # 第六步：打印环境初始化信息（格式化输出，清晰易读）
    log "INFO" "========================================"
    log "INFO" "Analysis environment initialized | core parameters"
    log "INFO" "========================================"
    log "INFO" "  Input genome: ${GENOME_FILE_first}"
    log "INFO" "  Genome name: ${GENOME_NAME}"
    log "INFO" "  Main output directory: ${OUT_DIR}"
    log "INFO" "  Pipeline log: ${LOG_FILE}"
    log "INFO" "  Resume mode: ${RESUME:-false}"
    log "INFO" "  Output subdirectories: nhmmer, tblastn, NLR-annotator, gffread"
    log "INFO" "========================================"
}

# 模块导出（供source引入后全局调用）
export -f init_env
