#!/bin/bash
# log.sh - 最终版：日志双输出（终端彩色打印 + 文件同步归档）
# 颜色定义
RED='\033[31m'
GREEN='\033[32m'
BLUE='\033[94m'
YELLOW='\033[33m'
RESET='\033[0m'
# 全局日志文件变量
LOG_FILE=""
# 导出所有变量，供其他模块调用
export RED GREEN BLUE YELLOW RESET LOG_FILE

log() {
    # 校验入参：必须传入2个参数（日志级别+日志内容）
    if [ $# -ne 2 ]; then
        local ts=$(date +"%Y-%m-%d %H:%M:%S")
        printf '[%s]\tERROR\tlog function error: expected level and message arguments\n' "${ts}" \
            >> "${LOG_FILE:-/dev/null}"
        printf '[%s]\tERROR\tlog function error: expected level and message arguments\n' "${ts}"
        exit 1
    fi

    # 定义局部变量
    local level="$1"
    local msg="$2"
    local timestamp=$(date +"%Y-%m-%d %H:%M:%S")
    # 日志核心内容（无颜色，用于写入文件）
    local log_content
    printf -v log_content '[%s]\t%s\t%s' "${timestamp}" "${level}" "${msg}"

    local color="${GREEN}"
    case "$level" in
        ERROR) color="${RED}" ;;
        INFO) color="${BLUE}" ;;
        WARN|WARNING) color="${YELLOW}" ;;
    esac
    [ -n "${LOG_FILE:-}" ] && printf '%s\n' "${log_content}" >> "${LOG_FILE}"
    if [ -t 1 ] && [ -z "${NO_COLOR:-}" ]; then
        printf '%b%s%b\n' "${color}" "${log_content}" "${RESET}"
    else
        printf '%s\n' "${log_content}"
    fi
}
# 导出log函数，供其他模块调用
export -f log
