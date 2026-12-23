#!/bin/bash
# validate_gff.sh - GFF/GTF 文件有效性校验模块
# 功能：在运行 gffread 前检查注释文件是否为有效 GFF/GTF
# 检查项：
#   1. 文件非空
#   2. 支持 gzip，自动解压检查
#   3. 至少包含一条非注释数据行
#   4. 数据行至少 9 列（GFF3/GTF 标准最低列数）
#   5. 第 4/5 列为正整数，且 start <= end
#   6. 第 7 列为 +、- 或 .
#   7. 至少存在一个 CDS feature；没有 CDS 时必须提供外部 --pep
#   8. GFF3 时检查 seqid 是否都在基因组 FASTA 中
#   9. GFF3 时检查 parent 属性是否都有对应 ID（孤儿 feature 检查）

validate_gff() {
    local gff_file="$1"
    local genome_file="$2"

    if [ ! -f "${gff_file}" ]; then
        log "ERROR" "GFF validation failed: annotation file not found: ${gff_file}"
        return 1
    fi
    if [ ! -s "${gff_file}" ]; then
        log "ERROR" "GFF validation failed: annotation file is empty: ${gff_file}"
        return 1
    fi

    # gzip 检测与解压
    local magic
    magic=$(head -c 2 "${gff_file}" 2>/dev/null | od -An -tx1 | tr -d ' \n')
    local tmp_gff=""
    if [ "${magic}" = "1f8b" ]; then
        tmp_gff="$(mktemp "${OUT_DIR}/validate_gff.XXXXXX")"
        if ! gzip -dc "${gff_file}" > "${tmp_gff}" 2>/dev/null; then
            log "ERROR" "GFF validation failed: gzip decompression failed: ${gff_file}"
            rm -f "${tmp_gff}"
            return 1
        fi
        log "INFO" "GFF validation: gzip detected; decompressing to temporary file ${tmp_gff}"
    fi
    local input_gff="${tmp_gff:-${gff_file}}"

    # 结构性检查（只读 GFF 文件，不继承调用方的标准输入）
    local bad_line
    bad_line=$(awk -F'\t' '
        /^[[:space:]]*$/ {next}
        /^#/ {next}
        {
            n++
            if (NF < 9) { print "line " NR " has fewer than 9 columns: " NF; bad=1; exit }
            if ($4 !~ /^[0-9]+$/ || $5 !~ /^[0-9]+$/) { print "line " NR " has non-integer coordinates: " $4 "-" $5; bad=1; exit }
            if ($4+0 > $5+0) { print "line " NR " has start > end: " $4 "-" $5; bad=1; exit }
            if ($7 != "+" && $7 != "-" && $7 != ".") { print "line " NR " has invalid strand: " $7; bad=1; exit }
        }
        END { if (!bad && n == 0) print "EMPTY" }
    ' "${input_gff}")
    if [ "${bad_line}" = "EMPTY" ]; then
        log "ERROR" "GFF validation failed: no data lines (comments only or empty file): ${gff_file}"
        [ -n "${tmp_gff}" ] && rm -f "${tmp_gff}"
        return 1
    fi
    if [ -n "${bad_line}" ]; then
        log "ERROR" "GFF validation failed: ${bad_line} | file: ${gff_file}"
        [ -n "${tmp_gff}" ] && rm -f "${tmp_gff}"
        return 1
    fi

    # CDS 检查：gffread 需要 CDS 才能可靠地生成蛋白序列。若没有 CDS，
    # 允许使用外部 --pep，但不允许在没有任何蛋白来源时继续。
    local cds_count
    cds_count=$(awk -F'\t' '!/^#/ && $0 !~ /^[[:space:]]*$/ && NF >= 9 && $3 == "CDS" {n++} END {print n + 0}' \
        "${input_gff}") || true
    if [ "${cds_count}" -eq 0 ]; then
        if [ -n "${PEP_INPUT:-}" ] && [ -s "${PEP_INPUT}" ]; then
            log "WARNING" "GFF validation: no CDS features found; using external protein FASTA: ${PEP_INPUT}"
        else
            log "ERROR" "GFF validation failed: no CDS features found; provide a GFF/GTF with CDS or pass --pep"
            [ -n "${tmp_gff}" ] && rm -f "${tmp_gff}"
            return 1
        fi
    else
        log "INFO" "GFF validation: found ${cds_count} CDS feature(s)"
    fi

    # GFF3 检查：seqid 是否在基因组中
    local version_line
    version_line=$(awk 'NF {print; exit}' "${input_gff}" || true)
    if [[ "${version_line}" == "##gff-version 3"* ]]; then
        if [ ! -f "${genome_file}" ]; then
            log "WARN" "Cannot validate seqids: genome file not found: ${genome_file}"
        else
            local mismatch_count
            mismatch_count=$(awk -F'\t' '!/^#/ && $0 !~ /^[[:space:]]*$/ && NF >= 9 {print $1}' "${input_gff}" \
                | sort -u \
                | comm -23 - <(grep '^>' "${genome_file}" | sed 's/^>//' | awk '{print $1}' | sort -u) \
                | wc -l) || true
            if [ "${mismatch_count}" -gt 0 ]; then
                log "ERROR" "GFF3 seqid validation failed: ${mismatch_count} seqid(s) not found in the genome FASTA"
                awk -F'\t' '!/^#/ && $0 !~ /^[[:space:]]*$/ && NF >= 9 {print $1}' "${input_gff}" \
                    | sort -u \
                    | comm -23 - <(grep '^>' "${genome_file}" | sed 's/^>//' | awk '{print $1}' | sort -u) \
                    | head -n 20 \
                    | while read -r id; do log "ERROR" "  Missing seqid: ${id}"; done
                [ -n "${tmp_gff}" ] && rm -f "${tmp_gff}"
                return 1
            fi
        fi
    fi

    # GFF3 检查：parent 引用完整性
    if [[ "${version_line}" == "##gff-version 3"* ]]; then
        local orphan_count
        orphan_count=$(awk -F'\t' '
                !/^#/ && $0 !~ /^[[:space:]]*$/ && NF >= 9 {
                    attrs = $9
                    if (match(attrs, /(^|;)ID=/)) {
                        id = substr(attrs, RSTART + RLENGTH)
                        sub(/;.*/, "", id)
                        ids[id] = 1
                        order[++count] = id
                    }
                    if (match(attrs, /(^|;)Parent=/)) {
                        par = substr(attrs, RSTART + RLENGTH)
                        sub(/;.*/, "", par)
                        n = split(par, arr, ",")
                        for (i = 1; i <= n; i++) parents[arr[i]] = 1
                    }
                }
                END {
                    c = 0
                    for (p in parents) if (!(p in ids)) {orphans[p] = 1; c++}
                    print c
                }
            ' "${input_gff}") || true
        if [ "${orphan_count}" -gt 0 ]; then
            log "ERROR" "GFF3 Parent validation failed: ${orphan_count} Parent value(s) have no matching ID"
            awk -F'\t' '
                    !/^#/ && $0 !~ /^[[:space:]]*$/ && NF >= 9 {
                        attrs = $9
                        if (match(attrs, /(^|;)ID=/)) {
                            id = substr(attrs, RSTART + RLENGTH)
                            sub(/;.*/, "", id)
                            ids[id] = 1
                        }
                        if (match(attrs, /(^|;)Parent=/)) {
                            par = substr(attrs, RSTART + RLENGTH)
                            sub(/;.*/, "", par)
                            n = split(par, arr, ",")
                            for (i = 1; i <= n; i++) parents[arr[i]] = 1
                        }
                    }
                    END {for (p in parents) if (!(p in ids)) print p}
                ' "${input_gff}" \
                | sort -u \
                | head -n 20 \
                | while read -r id; do log "ERROR" "  Orphan Parent: ${id}"; done
            [ -n "${tmp_gff}" ] && rm -f "${tmp_gff}"
            return 1
        fi
    fi

    [ -n "${tmp_gff}" ] && rm -f "${tmp_gff}"
    log "INFO" "GFF validation passed: ${gff_file}"
    return 0
}

export -f validate_gff
