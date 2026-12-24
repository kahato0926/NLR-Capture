#!/bin/bash
stages=(step1 step2 step3 step4 step5 step6 helixer liftoff resistify validation)
stage_number=0
dirty=false
active_stage=''
monitor_pid=''

start_tracking() {
    run_id="$(date +%Y%m%dT%H%M%S)-$$"
    cp "$CONFIG_FILE" "$OUT_DIR/logs/config-$run_id.txt"
    cat "$PIPELINE_ROOT/VERSION" > "$OUT_DIR/logs/version-$run_id.txt"
    "$CONDA_ROOT/bin/conda" list --prefix "$CONDA_ENV" --json > "$OUT_DIR/logs/packages-$run_id.json" || log WARNING 'Could not record package versions'
    times="$OUT_DIR/logs/stage_times.tsv"
    mkdir -p "$OUT_DIR/logs/resume"
    if [[ ! -s $times ]]; then
        printf 'run_id\tstage\tstatus\tstart_epoch\tend_epoch\telapsed_seconds\n' > "$times"
    fi
    trap 'finish_tracking $?' EXIT
    trap 'exit 130' INT
    trap 'exit 143' TERM
    if [[ ${MONITOR_RESOURCES:-false} == true ]]; then
        bash "$PIPELINE_ROOT/scripts/monitor_resources.sh" -p "$$" -i "${MONITOR_INTERVAL:-30}" \
            -o "$OUT_DIR/logs/resources-$run_id.tsv" 9<&- &
        monitor_pid=$!
    fi
}

record_time() {
    local end
    end=$(date +%s)
    printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$run_id" "$active_stage" "$1" "$start" "$end" "$((end-start))" >> "$times"
    active_stage=''
}

finish_tracking() {
    if [[ -n $monitor_pid ]]; then
        kill "$monitor_pid" 2>/dev/null || true
        wait "$monitor_pid" || true
    fi
    if [[ -n $active_stage ]]; then
        log ERROR "$active_stage failed (exit $1); see $OUT_DIR/logs"
        if [[ $active_stage == resistify && -f $OUT_DIR/logs/resistify.log ]]; then
            tail -30 "$OUT_DIR/logs/resistify.log" | tee -a "$LOG_FILE"
        fi
        record_time FAILED
    fi
    awk -F '\t' 'BEGIN {OFS="\t";print "stage","seconds","failures"}
        $3=="DONE" || $3=="FAILED" {total[$2]+=$6; failed[$2]+=($3=="FAILED")}
        END {for(stage in total) print stage,total[stage],failed[stage]}' "$times" > "$OUT_DIR/logs/cumulative_times.tsv"
    if [[ -s $OUT_DIR/logs/resources-$run_id.tsv ]]; then
        awk -F '\t' 'BEGIN {OFS="\t"; print "samples","peak_proc_cpu_percent","peak_proc_rss_gib"}
            $1 !~ /^#/ && $1!="timestamp" && NF>=14 {samples++; if($12+0>cpu)cpu=$12; if($13+0>rss)rss=$13}
            END {print samples+0,(samples?cpu+0:"NA"),(samples?rss+0:"NA")}' \
            "$OUT_DIR/logs/resources-$run_id.tsv" > "$OUT_DIR/logs/resource_summary-$run_id.tsv"
    fi
}

validate_results() {
    python -B "$PIPELINE_ROOT/scripts/qc.py" final "$OUT_DIR" "$HAS_ANNOTATION" "$PEP_FILE" 2>&1 | tee -a "$LOG_FILE"
}

stage_files() {
    outputs=()
    local helpers="$PIPELINE_ROOT/scripts" model_dir="${XDG_DATA_HOME:-$HOME/.local/share}/Helixer/models/$HELIXER_LINEAGE"
    case $1 in
        step1)
            sources=("$GENOME_FILE_first" "$SCRIPT_DIR/step1_gffread.sh")
            if [[ -n $SOURCE_GFF ]]; then sources+=("$SOURCE_GFF"); outputs+=("$PEP_FILE"); fi
            if [[ -n $PEP_INPUT ]]; then sources+=("$PEP_INPUT"); fi ;;
        step2)
            sources=("$SCRIPT_DIR/step2_nlr_annotator.sh" "$ANNOTATOR_DIR"/{NLR-Annotator-v2.1b.jar,mot.txt,store.txt})
            outputs=("$NLR_GFF_FILE" "$NLR_BED_FILE" "$NLR_SLOP_BED_FILE") ;;
        step3)
            sources=("$SCRIPT_DIR/step3_nlgenome_sweeper.sh" "$NLGS3_SCRIPT" "$NLGS3_CONSENSUS" "$NLGS3_PROFILE_REFERENCE")
            outputs=("$NLG_RAW_BED" "$NLG_FINAL_BED" "$NLG_OUTDIR"/NLGenomeSweeper/01_candidate_identification/genome_search/profiler/*consensus.txt.fa)
            if [[ ! -e ${outputs[2]} ]]; then outputs=("$NLG_RAW_BED" "$NLG_FINAL_BED"); fi ;;
        step4) sources=("$SCRIPT_DIR/step4_nhmmer.sh"); outputs=("$NHMMER_FINAL_BED") ;;
        step5) sources=("$SCRIPT_DIR/step5_merge_bed.sh"); outputs=("$MERGED_BED_FILE") ;;
        step6) sources=("$SCRIPT_DIR/step6_extract_fasta.sh"); outputs=("$MERGED_FASTA_FILE") ;;
        helixer)
            sources=("$SCRIPT_DIR/step7_helixer.sh" "$HELIXER_SCRIPT")
            if [[ $HELIXER_MODE == sif ]]; then sources+=("$HELIXER_SIF"); elif [[ -f $HELIXER_EXEC ]]; then sources+=("$HELIXER_EXEC"); fi
            if [[ $HELIXER_EXTRA_ARGS =~ --downloaded-model-path[[:space:]]+([^[:space:]]+) ]]; then model_dir=${BASH_REMATCH[1]}/$HELIXER_LINEAGE; fi
            if [[ $HELIXER_EXTRA_ARGS =~ --model-filepath[[:space:]]+([^[:space:]]+) ]]; then
                sources+=("${BASH_REMATCH[1]}")
            else
                for model in "$model_dir"/*.h5 "$model_dir/../model_list.csv"; do
                    if [[ -f $model ]]; then sources+=("$model"); fi
                done
            fi
            outputs=("$HELIXER_GFF") ;;
        liftoff) sources=("$SCRIPT_DIR/step8_liftoff.sh"); outputs=("$LIFTOFF_GFF" "$LIFTOFF_PEP") ;;
        resistify)
            sources=("$SCRIPT_DIR/step9_resistify.sh" "$EXTRACT_PY" "$(dirname "$EXTRACT_PY")"/{filter_valid_proteins,rename_add_nlr}.py)
            if [[ $HAS_ANNOTATION == true ]]; then
                outputs=("$OUT_DIR/final/"{combined_nlr.gff,combined_nlr.pep,origin_nlr.gff,helixer_add_nlr.gff,results.tsv,motifs.tsv,nbarc.fasta})
            else
                outputs=("$OUT_DIR/helixer/helixer_resistify/results.tsv")
            fi
            for report in "$OUT_DIR/resistify_work/"{*excluded_proteins.tsv,*valid*.pep}; do
                if [[ -f $report ]]; then outputs+=("$report"); fi
            done ;;
        validation) sources=("$helpers/qc.py"); outputs=("$OUT_DIR/summary.tsv" "$OUT_DIR/qc/"{final_validation,overlaps,protein_filter_summary,excluded_genes}.tsv) ;;
    esac
}

stage_digest() {
    printf '%s\n' "$1" "$CONDA_ENV" "$THREADS"
    case $1 in
        step2|step3|step4|step5) printf '%s\n' "$SLOP_BP" ;;
        helixer) printf '%s\n' "$HELIXER_MODE" "$HELIXER_CONDA_ENV" "$HELIXER_EXTRA_ARGS" "$HELIXER_LINEAGE" ;;
        liftoff) printf '%s\n' "$LIFTOFF_CONDA_ENV" ;;
        resistify) printf '%s\n' "$RESISTIFY_CONDA_ENV" ;;
    esac
    sha256sum -- "${sources[@]}" "${outputs[@]}"
}

run_stage() {
    local stage=$1 func=$2 marker="$OUT_DIR/logs/resume/$1.done" current action=RUN
    stage_number=$((stage_number+1))
    # A later Slurm job must verify its prerequisites, never silently rerun
    # CPU searches on the GPU node or Helixer on a CPU node.
    if (( stage_number > ${phase_last:-10} )); then
        LAST_ACTION=DEFER
        return 0
    fi
    if (( stage_number < ${phase_first:-1} )); then
        case $stage in
            helixer) [[ $RUN_HELIXER == true ]] || return 0 ;;
            liftoff) [[ $RUN_LIFTOFF == true ]] || return 0 ;;
        esac
        stage_files "$stage"
        if [[ ! -s $marker ]] || ! current=$(stage_digest "$stage" 2>/dev/null) ||
            [[ $current != "$(cat "$marker")" ]]; then
            log ERROR "Prerequisite $stage changed or is incomplete; resubmit the full Slurm chain with --resume"
            return 1
        fi
        LAST_ACTION=SKIP
        return 0
    fi
    if [[ $RERUN_FROM == step$stage_number ]]; then dirty=true; fi
    case $stage in
        helixer) [[ $RUN_HELIXER == true ]] || action=DISABLED ;;
        liftoff) [[ $RUN_LIFTOFF == true ]] || action=DISABLED ;;
        resistify|validation) [[ $RUN_RESISTIFY == true ]] || action=DISABLED ;;
    esac
    if [[ $action == RUN ]]; then
        stage_files "$stage"
        if [[ $RESUME == true && $dirty == false && -s $marker ]] &&
            current=$(stage_digest "$stage" 2>/dev/null) && [[ $current == "$(cat "$marker")" ]]; then
            action=SKIP
        else
            dirty=true
        fi
    fi
    LAST_ACTION=$action
    log INFO "[$stage_number/10] $stage $action"
    if [[ $DRY_RUN == true ]]; then return 0; fi
    active_stage=$stage
    start=$(date +%s)
    if [[ $action != RUN ]]; then record_time "$action"; return 0; fi
    for current in "${stages[@]:stage_number-1}"; do
        rm -f "$OUT_DIR/logs/resume/$current.done"
    done
    "$func"
    stage_files "$stage"
    stage_digest "$stage" > "$marker.tmp"
    mv "$marker.tmp" "$marker"
    record_time DONE
    log DONE "$stage completed in $(($(date +%s)-start)) s"
}
