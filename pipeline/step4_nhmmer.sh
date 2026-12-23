#!/bin/bash
# Step4: nhmmer 独立纯函数版 | 与Step3格式完全一致 | 含export -f | 保留原日志/tee/逻辑
# 依赖：主pipeline全局变量 GENOME_FILE/GENOME_NAME/OUT_DIR/LOG_FILE/THREADS/SLOP_BP
# 依赖：Step3导出的 NLG_OUTDIR + Step3的 export -f run_nlgenome_sweeper 格式
# 输出：export NHMMER_OUTDIR NHMMER_FINAL_BED + export -f run_nhmmer

#========================================[Step4: nhmmer 核心函数]======================================
run_nhmmer() {
    # 读取全局参数，无则赋默认值（与Step3保持一致）
    local THREADS="${THREADS:-8}"
    local SLOP_BP="${SLOP_BP:-20000}"
    
    # 定义Step4路径（与Step3目录命名风格统一）
    local nhmmer_outdir="${OUT_DIR}/step4_nhmmer"
    local work_dir="${NLG_OUTDIR}/NLGenomeSweeper/01_candidate_identification/genome_search/profiler/"
    local consensus_list="${nhmmer_outdir}/all_consensus.txt"
    local tmp_bed="${nhmmer_outdir}/${GENOME_NAME}_nhmmer_${SLOP_BP}bpflanking.bed"
    local fai_file="${GENOME_FILE}.fai"

    # 目录创建+残留清理（Step3同款操作）
    mkdir -p "${nhmmer_outdir}" || exit 1
    rm -f "${consensus_list}" "${tmp_bed}"
    touch "$tmp_bed"

    # 查找Step3生成的consensus文件
    find "${work_dir}" -type f -name "*consensus.txt.fa" | sort > "${consensus_list}"
    local total=$(wc -l < "${consensus_list}")
    if [ "${total}" -eq 0 ]; then
        log "WARNING" "No consensus files found; skipping nhmmer"
        return 0
    fi
    log "INFO" "Found ${total} consensus files; starting batch processing"
    local completed=0

    # 批量处理每个consensus（原逻辑+日志追加，保留tee兼容）
    while read -r FA; do
        [ ! -f "${FA}" ] && continue
        local NAME=$(basename "${FA}" .fa)
        local sto_file="${nhmmer_outdir}/${NAME}.sto"
        local hmm_file="${nhmmer_outdir}/${NAME}.hmm"
        local nhmmer_out="${nhmmer_outdir}/${NAME}.out"
        local bed_file="${nhmmer_outdir}/${NAME}.bed"
        local slop_bed="${nhmmer_outdir}/${NAME}_${SLOP_BP}bp.bed"
        local padded_bed="${nhmmer_outdir}/${NAME}_${SLOP_BP}bp.checked.bed"

        # mafft比对（每个样本单独保存错误/进度日志，避免污染主日志）
        local mafft_err="${nhmmer_outdir}/${NAME}.mafft.err"
        mafft --auto --anysymbol "${FA}" > "${sto_file}" 2> "${mafft_err}" || { log "WARNING" "mafft failed; skipping ${NAME}; error log: ${mafft_err}"; continue; }
        # 构建HMM
        local hmmbuild_err="${nhmmer_outdir}/${NAME}.hmmbuild.err"
        hmmbuild "${hmm_file}" "${sto_file}" 2> "${hmmbuild_err}" || { log "WARNING" "hmmbuild failed; skipping ${NAME}; error log: ${hmmbuild_err}"; continue; }
        # nhmmer扫描
        local nhmmer_err="${nhmmer_outdir}/${NAME}.nhmmer.err"
        nhmmer --dna --cpu "${THREADS}" --F1 0.0005 --F2 0.0005 --F3 0.0000005 "${hmm_file}" "${GENOME_FILE}" > "${nhmmer_out}" 2> "${nhmmer_err}" || { log "WARNING" "nhmmer failed; skipping ${NAME}; error log: ${nhmmer_err}"; continue; }
        # 摘要表的列是 E-value score bias chrom start end [Description]；
        # 无描述列时 NF=6，有描述时取前 6 列，不依赖描述内容。
        awk -v OFS='\t' '
            /^[[:space:]]*E-value[[:space:]]/ {in_summary = 1; next}
            /^ *------/ {next}
            /^  ------ inclusion threshold ------/{exit}
            in_summary && $1 ~ /^[0-9.]+([eE][-+]?[0-9]+)?$/ {
                if (NF >= 6 && $4 ~ /^[A-Za-z]/ && $5 ~ /^[0-9]+$/ && $6 ~ /^[0-9]+$/) {
                    chrom = $4; s = $5; e = $6
                } else {
                    next
                }
                strand = "+"; if (e < s) {strand = "-"; t = e; e = s; s = t}
                print chrom, s - 1, e, chrom, ".", strand
            }' "${nhmmer_out}" > "${bed_file}"
        # 侧翼扩展
        local slop_err="${nhmmer_outdir}/${NAME}.bedtools_slop.err"
        if [ "${SLOP_BP}" -eq 0 ]; then
            cp "${bed_file}" "${padded_bed}"
        else
            bedtools slop -b "${SLOP_BP}" -s -i "${bed_file}" -g "${fai_file}" > "${slop_bed}" 2> "${slop_err}" || { log "WARNING" "bedtools slop failed; skipping ${NAME}; error log: ${slop_err}"; continue; }
            awk -v OFS='\t' 'NR == FNR {len[$1] = $2; next} ($2 < 0 || $3 > len[$1]) {clipped = ($2 < 0 ? 0 : $2); $3 = (($3 > len[$1]) ? len[$1] : $3); if ($3 > clipped) print $1, clipped, $3, $4, $5, $6; next} {print}' "${fai_file}" "${slop_bed}" > "${padded_bed}"
        fi
        # 合并结果
        completed=$((completed+1))
        if [ -s "${padded_bed}" ]; then
            cat "${padded_bed}" >> "${tmp_bed}"
        fi
    done < "${consensus_list}"
    if (( completed != total )); then
        log ERROR "Only $completed of $total nhmmer profiles completed; inspect Step4 error logs"
        return 1
    fi

    # 导出Step4全局变量（与Step3 export形式完全一致）
    if [ -s "${tmp_bed}" ]; then
        export NHMMER_OUTDIR="${nhmmer_outdir}"
        export NHMMER_FINAL_BED="${tmp_bed}"
        log "INFO" "nhmmer completed; final BED: ${NHMMER_FINAL_BED}"
    else
        log "WARNING" "nhmmer produced no valid BED file"
        export NHMMER_FINAL_BED="$tmp_bed"
    fi
}

# 关键：与Step3一致，导出函数供主pipeline跨环境调用（必须加！）
export -f run_nhmmer
