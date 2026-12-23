#!/bin/bash
# parse_args.sh - 命令行参数解析模块
# 功能：解析--genome/--config/--out/--gff参数，校验合法性并导出全局变量

parse_args(){
    # 初始化参数变量（全局，后续export供主脚本使用）
    CONFIG_FILE="" GENOME_FILE_first="" ANNOT_FILE="" PEP_INPUT="" output_dir="" GENOME_FILE=""
    RESUME=false
    DRY_RUN=false
    RERUN_FROM=''
    
    # 解析命令行参数
    while [[ $# -gt 0 ]] ; do
        case $1 in
            --genome|--config|--out|--gff|--pep|--rerun-from)
                if [[ -z ${2:-} || $2 == --* ]]; then echo "Missing value: $1" >&2; exit 2; fi ;;
        esac
        case "$1" in
            --dry-run) DRY_RUN=true; shift ;;
            --rerun-from)
                [[ $2 =~ ^step([1-9]|10)$ ]] || { echo 'Expected step1 through step10' >&2; exit 2; }
                RERUN_FROM=$2; RESUME=true; shift 2 ;;
            --config)
                CONFIG_FILE="$2"
                shift 2
                ;;
            --genome)
                GENOME_FILE_first="$2"
                shift 2
                ;;
            --gff)
                ANNOT_FILE="$2"
                shift 2
                ;;
            --pep)
                PEP_INPUT="$2"
                shift 2
                ;;
            --out)
                output_dir="$2"
                shift 2
                ;;
            --resume)
                RESUME=true
                shift
                ;;
            -h | --help)
                echo "Usage: $0 --genome <GENOME_FILE> --config <CONFIG_FILE> --out <OUTPUT_DIR> [--gff <ANNOT_FILE>] [--pep <PROTEIN_FASTA>] [--resume]"
                echo "  --genome  Genome FASTA file (required)"
                echo "  --config  Configuration file (required)"
                echo "  --out     Main output directory (required)"
                echo "  --gff     Annotation GFF3 file (optional)"
                echo "  --pep     External protein FASTA; skips gffread translation (optional)"
                echo "  --resume  Reuse matching stage markers and outputs"
                echo "  --rerun-from step1..step10  Resume earlier stages, force this and later stages"
                echo "  --dry-run  Print the stage plan without writing files"
                echo "  -h/--help Show this help"
                exit 0
                ;;
            *)
                log "ERROR" "Unknown args : $1 ! Use --help check the usage"
                exit 1
                ;;
        esac
    done

    # 必选参数非空校验（加${}兼容严格模式）
    if [ -z "${CONFIG_FILE}" ]; then
        log "ERROR" "CONFIG_FILE not specified (use --config)"
        exit 1
    fi
    if [ -z "${GENOME_FILE_first}" ]; then
        log "ERROR" "GENOME_FILE not specified (use --genome)"
        exit 1
    fi
    if [ -z "${output_dir}" ]; then
        log "ERROR" "output_dir not specified (use --out)"
        exit 1
    fi
    output_dir=$(realpath -m "$output_dir")
    CONFIG_FILE=$(realpath -m "$CONFIG_FILE")
    GENOME_FILE_first=$(realpath -m "$GENOME_FILE_first")
    if [[ -n $ANNOT_FILE ]]; then ANNOT_FILE=$(realpath -m "$ANNOT_FILE"); fi
    if [[ -n $PEP_INPUT ]]; then
        [[ -n $ANNOT_FILE ]] || { echo '--pep requires --gff' >&2; exit 2; }
        PEP_INPUT=$(realpath -m "$PEP_INPUT")
    fi
    # 文件存在性校验（仅校验必选文件，可选文件有值时才校验）
    [ ! -f "${CONFIG_FILE}" ] && { log "ERROR" "${CONFIG_FILE} does not exist" ; exit 1; }
    [ ! -f "${GENOME_FILE_first}" ] && { log "ERROR" "${GENOME_FILE_first} does not exist" ; exit 1; }
    [ -n "${ANNOT_FILE}" ] && [ ! -f "${ANNOT_FILE}" ] && { log "ERROR" "${ANNOT_FILE} does not exist" ; exit 1; }
    [ -n "${PEP_INPUT}" ] && [ ! -f "${PEP_INPUT}" ] && { log "ERROR" "${PEP_INPUT} does not exist" ; exit 1; }
    GENOME_FILE="$output_dir/tmp.fa"
    for input in "$GENOME_FILE_first" "$ANNOT_FILE" "$PEP_INPUT" "$CONFIG_FILE"; do
        if [[ $input == "$output_dir/"* ]]; then echo 'Keep input files outside the output directory' >&2; exit 2; fi
    done
    # 导出为全局环境变量（供主脚本/其他模块调用）
    export CONFIG_FILE GENOME_FILE output_dir GENOME_FILE_first PEP_INPUT RESUME
    [ -n "${ANNOT_FILE}" ] && export ANNOT_FILE

    # 打印参数解析结果（核心：适配带颜色的log函数）
    log "INFO" "Finished parsing command-line arguments:"
    log "INFO" "CONFIG_FILE: ${CONFIG_FILE}"
    log "INFO" "GENOME_FILE: ${GENOME_FILE_first}"
    log "INFO" "OUTPUT_DIR:  ${output_dir}"
    #[ -n "${ANNOT_FILE:-}" ] && log "INFO" "ANNOT_FILE:  ${ANNOT_FILE}"
}

# 模块导出（供source引入时调用）
export -f parse_args
