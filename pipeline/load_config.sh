#!/bin/bash
# load_config.sh - 配置文件加载校验模块
# 功能：加载指定配置文件+校验必选参数+导出全局变量+打印配置信息
# 依赖：需先加载log.sh模块（提供log日志函数）
# 使用：load_config 配置文件路径（CONFIG_FILE需提前定义/传入）

# 输出分区的 DefMemPerCPU（MB）；查询失败时留空，交由调度器校验。
partition_mem_per_cpu() {
    local partition="${1:-}"
    [ -n "${partition}" ] || return 0
    scontrol show partition "${partition}" 2>/dev/null \
        | sed -n 's/.*DefMemPerCPU=\([0-9]\+\)\([[:space:]].*\)\{0,1\}$/\1/p' \
        | head -1
}

# 保持配置的 CPU 数与内存量；若超过分区 DefMemPerCPU，只降低内存并记录原因。
mem_within_partition_cap() {
    local partition="$1"
    local requested_mem="$2"
    local cpus="$3"
    local limit_kb
    limit_kb=$(partition_mem_per_cpu "${partition}")
    if [ -z "${limit_kb}" ]; then
        printf '%s' "${requested_mem}"
        return 0
    fi
    local requested_kb limit
    if [[ "${requested_mem}" =~ ^([0-9]+)G$ ]]; then
        requested_kb=$(( BASH_REMATCH[1] * 1024 ))
    elif [[ "${requested_mem}" =~ ^([0-9]+)M$ ]]; then
        requested_kb=${BASH_REMATCH[1]}
    else
        printf '%s' "${requested_mem}"
        return 0
    fi
    # 向下取整到 MB，避免调度器的 MB/GB 换算导致再次超过上限。
    limit=$(( limit_kb * cpus ))
    if [ "${requested_kb}" -gt "${limit}" ]; then
        printf '%sM' "${limit}"
    else
        printf '%s' "${requested_mem}"
    fi
}

load_config(){
    # 第一步：校验入参（CONFIG_FILE是否传入/定义）
    if [ -z "${CONFIG_FILE:-}" ]; then
        log "ERROR" "No configuration file specified; define CONFIG_FILE first"
        exit 1
    fi
    # 校验配置文件是否存在
    if [ ! -f "${CONFIG_FILE}" ]; then
        log "ERROR" "Configuration file not found: ${CONFIG_FILE}"
        exit 1
    fi

    # 第二步：加载配置文件（bash语法解析，失败则退出）
    log "INFO" "Loading configuration file: ${CONFIG_FILE}"
    source "${CONFIG_FILE}" || { log "ERROR" "Failed to load configuration file: ${CONFIG_FILE}" ; exit 1; }

    # NLGS3 默认相对于流程目录解析；配置文件可覆盖为迁移后的绝对路径。
    local script_dir="${SCRIPT_DIR:-$(dirname "${CONFIG_FILE}")}"
    local pipeline_dir="${PIPELINE_ROOT:-${script_dir}}"
    if [ ! -f "${pipeline_dir}/nlgs3.py" ]; then
        local parent_dir
        parent_dir="$(dirname "${pipeline_dir}")"
        if [ -f "${parent_dir}/nlgs3.py" ]; then
            pipeline_dir="${parent_dir}"
        fi
    fi

    # Required NLR-Capture configuration parameters.
    ANNOTATOR_DIR="${ANNOTATOR_DIR:-${pipeline_dir}/external/NLR-Annotator}"
    HELIXER_SCRIPT="${HELIXER_SCRIPT:-${pipeline_dir}/scripts/helixer.sh}"
    EXTRACT_PY="${EXTRACT_PY:-${pipeline_dir}/scripts/extract.py}"
    EXTRACT_A_MERGE_B_PY="${EXTRACT_A_MERGE_B_PY:-${pipeline_dir}/scripts/extract_A_merge_B.py}"
    NLGS3_PYTHON="${NLGS3_PYTHON:-python3}"
    NLGS3_SCRIPT="${NLGS3_SCRIPT:-${pipeline_dir}/nlgs3.py}"
    NLGS3_CONSENSUS="${NLGS3_CONSENSUS:-${pipeline_dir}/data/combined_consensus.fa}"
    NLGS3_PROFILE_REFERENCE="${NLGS3_PROFILE_REFERENCE:-${pipeline_dir}/data/Vitis_vinifera_NB-ARC_consensus.NLG_based.fa}"
    HELIXER_MODE="${HELIXER_MODE:-sif}"
    HELIXER_EXEC="${HELIXER_EXEC:-}"
    HELIXER_CONDA_ENV="${HELIXER_CONDA_ENV:-}"
    CONDA_ROOT=$(resolve_conda_root)
    LIFTOFF_CONDA_ROOT="${LIFTOFF_CONDA_ROOT:-$CONDA_ROOT}"
    RESISTIFY_CONDA_ROOT="${RESISTIFY_CONDA_ROOT:-$CONDA_ROOT}"
    HELIXER_CONDA_ROOT="${HELIXER_CONDA_ROOT:-$CONDA_ROOT}"
    export CONDA_ROOT RESISTIFY_CONDA_ROOT GPU_MIN_FREE_MB GPU_WAIT_TIMEOUT
    HELIXER_GPU="${HELIXER_GPU:-}"
    HELIXER_EXTRA_ARGS="${HELIXER_EXTRA_ARGS:-}"
    if [ "${HELIXER_MODE}" = "sif" ]; then
        HELIXER_SIF="${HELIXER_SIF:-${pipeline_dir}/external/helixer.sif}"
    else
        HELIXER_SIF="${HELIXER_SIF:-}"
    fi
    HELIXER_LINEAGE="${HELIXER_LINEAGE:-land_plant}"
    RUN_HELIXER="${RUN_HELIXER:-true}"
    RUN_LIFTOFF="${RUN_LIFTOFF:-true}"
    RUN_RESISTIFY="${RUN_RESISTIFY:-true}"
    CONTAINER_RUNTIME="${CONTAINER_RUNTIME:-}"
    KEEP_NLGS3_INTERMEDIATES="${KEEP_NLGS3_INTERMEDIATES:-false}"
    case "${HELIXER_MODE}" in
        sif|direct|auto) ;;
        *)
            log "ERROR" "Invalid HELIXER_MODE: ${HELIXER_MODE} (use sif, direct or auto)"
            exit 1
            ;;
    esac
    local required_vars=(
        "ANNOTATOR_DIR" "CONDA_ENV" "SLOP_BP" "THREADS"
        "HELIXER_SCRIPT" "LIFTOFF_CONDA_ROOT" "LIFTOFF_CONDA_ENV"
        "RESISTIFY_CONDA_ENV" "EXTRACT_PY" "EXTRACT_A_MERGE_B_PY"
    )
    # 遍历校验必选参数：无值则报错退出
    for var in "${required_vars[@]}"; do
        # ${!var:-}：间接引用变量，无值则返回空（严格模式兼容）
        if [ -z "${!var:-}" ]; then
            log "ERROR" "Required parameter ${var} is missing from ${CONFIG_FILE} (check the configuration file)"
            exit 1
        fi
    done

    # 第四步：导出必选参数为全局环境变量（供主脚本/其他模块调用）
    export ANNOTATOR_DIR CONDA_ENV SLOP_BP THREADS
    export NLGS3_PYTHON NLGS3_SCRIPT NLGS3_CONSENSUS NLGS3_PROFILE_REFERENCE
    export HELIXER_SCRIPT HELIXER_SIF HELIXER_LINEAGE CONTAINER_RUNTIME
    export HELIXER_MODE HELIXER_EXEC HELIXER_CONDA_ENV HELIXER_CONDA_ROOT HELIXER_GPU HELIXER_EXTRA_ARGS
    export LIFTOFF_CONDA_ROOT LIFTOFF_CONDA_ENV RESISTIFY_CONDA_ENV
    export EXTRACT_PY EXTRACT_A_MERGE_B_PY
    export RUN_HELIXER RUN_LIFTOFF RUN_RESISTIFY
    export KEEP_NLGS3_INTERMEDIATES
    log "INFO" "Required parameters exported as global variables"

    # 第五步：打印配置加载成功信息（格式化输出，更易读）
    log "INFO" "========================================"
    log "INFO" "Configuration loaded | core parameters"
    log "INFO" "========================================"
    log "INFO" "  Conda environment: ${CONDA_ENV}"
    log "INFO" "  NLR-Annotator directory: ${ANNOTATOR_DIR}"
    log "INFO" "  Flanking length: ${SLOP_BP} bp"
    log "INFO" "  Threads: ${THREADS}"
    log "INFO" "  NLGS3 script: ${NLGS3_SCRIPT}"
    log "INFO" "  NLGS3 consensus: ${NLGS3_CONSENSUS}"
    log "INFO" "  Helixer script: ${HELIXER_SCRIPT}"
    log "INFO" "  Helixer mode: ${HELIXER_MODE}"
    log "INFO" "  Helixer executable: ${HELIXER_EXEC:-auto}"
    log "INFO" "  Helixer conda environment: ${HELIXER_CONDA_ENV:-current PATH}"
    log "INFO" "  Helixer GPU: ${HELIXER_GPU:-all visible}"
    log "INFO" "  Helixer container: ${HELIXER_SIF}"
    log "INFO" "  Liftoff environment: ${LIFTOFF_CONDA_ENV}"
    log "INFO" "  Resistify environment: ${RESISTIFY_CONDA_ENV}"
    log "INFO" "  Run Helixer: ${RUN_HELIXER}"
    log "INFO" "  Run Liftoff: ${RUN_LIFTOFF}"
    log "INFO" "  Run Resistify: ${RUN_RESISTIFY}"
    log "INFO" "========================================"
}

# 模块导出（供source引入时，函数可全局调用）
export -f load_config
export -f partition_mem_per_cpu
export -f mem_within_partition_cap
