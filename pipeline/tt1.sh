#!/bin/bash
# Shared NLR-Capture stages for local execution and Slurm workers.
# This script executes stages; only the Slurm launcher submits jobs.
set -euo pipefail
IFS=$'\n\t'

SCRIPT_DIR="$(dirname "$(realpath "$0")")"
PIPELINE_ROOT="${PIPELINE_ROOT:-${SCRIPT_DIR}}"
if [ ! -f "${PIPELINE_ROOT}/nlgs3.py" ] \
    && [ -f "$(dirname "${PIPELINE_ROOT}")/nlgs3.py" ]; then
    PIPELINE_ROOT="$(dirname "${PIPELINE_ROOT}")"
fi
export PIPELINE_ROOT
source "${SCRIPT_DIR}/log.sh"
source "$SCRIPT_DIR/conda_utils.sh"
source "${SCRIPT_DIR}/parse_args.sh"
source "${SCRIPT_DIR}/load_config.sh"
source "${SCRIPT_DIR}/init_env.sh"
source "${SCRIPT_DIR}/step1_gffread.sh"
source "${SCRIPT_DIR}/step2_nlr_annotator.sh"
source "${SCRIPT_DIR}/step3_nlgenome_sweeper.sh"
source "${SCRIPT_DIR}/step4_nhmmer.sh"
source "${SCRIPT_DIR}/step5_merge_bed.sh"
source "${SCRIPT_DIR}/step6_extract_fasta.sh"
source "${SCRIPT_DIR}/step7_helixer.sh"
source "${SCRIPT_DIR}/step8_liftoff.sh"
source "${SCRIPT_DIR}/step9_resistify.sh"
source "${SCRIPT_DIR}/resume.sh"

parse_args "$@"
SOURCE_GFF=$ANNOT_FILE

launcher_root=$PIPELINE_ROOT
load_config
if [[ $(realpath "$PIPELINE_ROOT") != $(realpath "$launcher_root") ]]; then
    echo 'Configuration belongs to another release. Regenerate it with set.py.' >&2
    exit 2
fi
phase=${NLR_CAPTURE_SLURM_PHASE:-all}
case $phase in
    all) phase_first=1 phase_last=10 ;;
    prepare) phase_first=1 phase_last=6 ;;
    helixer) phase_first=7 phase_last=7 ;;
    finish) phase_first=8 phase_last=10 ;;
    *) echo "Invalid Slurm phase: $phase" >&2; exit 2 ;;
esac
if [[ $phase != all ]]; then
    [[ -n ${SLURM_JOB_ID:-} ]] || { echo 'Slurm workers require a Slurm allocation' >&2; exit 2; }
    [[ ${SLURM_CPUS_PER_TASK:-0} =~ ^[1-9][0-9]*$ && $THREADS =~ ^[1-9][0-9]*$ ]] &&
        (( SLURM_CPUS_PER_TASK >= THREADS )) || {
        echo 'Slurm cpus-per-task must be at least THREADS in pipe.config' >&2; exit 2;
    }
fi
OUT_DIR=$output_dir
GENOME_NAME=$(basename "$GENOME_FILE_first" | sed -E 's/\.(fa|fasta|fna)$//i')
if [[ $DRY_RUN == false ]]; then
    mkdir -p "$OUT_DIR"
    exec 9<"$OUT_DIR"
    flock -n 9 || { echo 'Output directory is in use' >&2; exit 1; }
    identity=$(printf '%s\n' "$GENOME_FILE_first" "$SOURCE_GFF" "$PEP_INPUT" | sha256sum)
    if [[ -n $(ls -A "$OUT_DIR") ]] &&
        [[ $RESUME != true || ! -f $OUT_DIR/logs/nlr_capture_v1.1.run || $(cat "$OUT_DIR/logs/nlr_capture_v1.1.run") != "$identity" ]]; then
        echo 'Use a new directory, or --resume for the same NLR-Capture inputs.' >&2
        exit 2
    fi
    init_env
    printf '%s\n' "$identity" > "$OUT_DIR/logs/nlr_capture_v1.1.run"
    activate_env "$CONDA_ROOT" "$CONDA_ENV"
    start_tracking
    for tool in gffread java samtools bedtools seqkit /usr/bin/time; do
        command -v "$tool" >/dev/null || { log ERROR "Required tool not found: $tool"; exit 1; }
    done
    if [[ $phase == all || $phase == prepare ]]; then
        python -B "$PIPELINE_ROOT/scripts/qc.py" input "$OUT_DIR" "$GENOME_FILE_first" "$ANNOT_FILE" "$PEP_INPUT" 2>&1 | tee -a "$LOG_FILE"
        seqkit seq -w 60 "$GENOME_FILE_first" > "$GENOME_FILE"
        rm -f "$GENOME_FILE.fai"
        samtools faidx "$GENOME_FILE"
    else
        [[ -s $GENOME_FILE && -s $GENOME_FILE.fai ]] || {
            echo 'Prepared genome/index missing; resubmit the full chain with --resume' >&2; exit 2;
        }
    fi
    if [[ -n $ANNOT_FILE ]]; then
        ANNOT_FILE="$OUT_DIR/qc/annotation.gff"
        [[ -f $ANNOT_FILE ]] || { echo 'Prepared annotation missing' >&2; exit 2; }
    fi
fi

export PEP_FILE="${OUT_DIR}/gffread/${GENOME_NAME}.pep"
run_stage step1 run_gffread
if [ -s "${PEP_FILE}" ]; then
    export PEP="${PEP_FILE}"
fi

export NLR_GFF_FILE="${OUT_DIR}/step2_nlr_annotator/${GENOME_NAME}_nlr-annotator.gff"
export NLR_BED_FILE="${OUT_DIR}/step2_nlr_annotator/${GENOME_NAME}_nlr-annotator.bed"
export NLR_SLOP_BED_FILE="${OUT_DIR}/step2_nlr_annotator/${GENOME_NAME}_nlr-annotator_${SLOP_BP}bpflanking.bed"
run_stage step2 run_nlr_annotator

NLG_OUTDIR="${OUT_DIR}/step3_nlgenome_sweeper"
export NLG_OUTDIR
export NLG_RAW_BED="${NLG_OUTDIR}/NLGenomeSweeper/02_domain_identification/All_candidates.bed"
export NLG_FINAL_BED="${NLG_OUTDIR}/${GENOME_NAME}_nlr_${SLOP_BP:-20000}bpflanking_merged.bed"
run_stage step3 run_nlgenome_sweeper

export NHMMER_OUTDIR="${OUT_DIR}/step4_nhmmer"
export NHMMER_FINAL_BED="${NHMMER_OUTDIR}/${GENOME_NAME}_nhmmer_${SLOP_BP:-20000}bpflanking.bed"
run_stage step4 run_nhmmer

if [[ $DRY_RUN == true || $phase_first -gt 4 || $LAST_ACTION == SKIP ]]; then
    :
elif [ "${KEEP_NLGS3_INTERMEDIATES:-false}" != "true" ] \
    && [ -s "${NHMMER_FINAL_BED:-}" ]; then
    log "INFO" "Cleaning NLGS3/nhmmer intermediates"
    if ! bash "${PIPELINE_ROOT}/scripts/clean_nlgs3_intermediates.sh" \
        "${OUT_DIR}" --apply --include-nhmmer \
        >> "${LOG_FILE}" 2>&1; then
        log "WARNING" "Failed to clean NLGS3/nhmmer intermediates; files remain"
    fi
elif [ "${KEEP_NLGS3_INTERMEDIATES:-false}" != "true" ]; then
    log "WARNING" "nhmmer produced no final BED; keeping intermediates for debugging"
fi

export MERGE_DIR="${OUT_DIR}/helixer"
export MERGED_BED_FILE="${MERGE_DIR}/${GENOME_NAME}_merged_${SLOP_BP:-20000}bpflanking.bed"
export MERGED_FASTA_FILE="${MERGE_DIR}/${GENOME_NAME}_merged_regions.fa"
run_stage step5 merge_bed_regions

run_stage step6 extract_region_fasta

export GENOME_ABS
GENOME_ABS="$GENOME_FILE"
export HELIXER_DIR="${OUT_DIR}/helixer"
export HELIXER_GFF="${HELIXER_DIR}/helixer.gff"
export LIFTOFF_GFF="${HELIXER_DIR}/liftoff_helixer.gff"
export LIFTOFF_PEP="${HELIXER_DIR}/liftoff_helixer.pep"
export PEP_ABS=""
if [ -n "${PEP_FILE:-}" ] && [ -s "${PEP_FILE}" ]; then
    PEP_ABS="$(readlink -f "${PEP_FILE}")"
fi
export NLR_GFF_ABS=""
if [ -n "${ANNOT_FILE:-}" ] && [ -s "${ANNOT_FILE}" ]; then
    NLR_GFF_ABS="$(readlink -f "${ANNOT_FILE}")"
fi

export HAS_ANNOTATION=false
if [[ -n $ANNOT_FILE ]]; then
    HAS_ANNOTATION=true
fi

log "INFO" "========================================"
log "INFO" "Workflow phase: $phase"
log "INFO" "========================================"
log "INFO" "Helixer enabled: ${RUN_HELIXER:-true}"
log "INFO" "Liftoff enabled: ${RUN_LIFTOFF:-true}"
log "INFO" "Resistify enabled: ${RUN_RESISTIFY:-true}"
log "INFO" "Original annotation available: ${HAS_ANNOTATION}"

run_stage helixer run_helixer
run_stage liftoff run_liftoff
run_stage resistify run_resistify
run_stage validation validate_results
if [[ $DRY_RUN == true ]]; then exit 0; fi

if [[ $phase_last == 10 ]]; then
    rm -f "${GENOME_FILE}" "${GENOME_FILE}.fai"
fi
log "INFO" "Workflow phase $phase completed; output directory: ${OUT_DIR}"

set +u
conda deactivate || true
set -u
exit 0
