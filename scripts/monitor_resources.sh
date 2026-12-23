#!/bin/bash
# Monitor system CPU, memory, load and NVIDIA GPU usage.
set -euo pipefail

usage() {
    cat <<'EOF'
Usage: monitor_resources.sh [options]

Options:
  -i, --interval SEC   Sampling interval in seconds (default: 5)
  -d, --duration SEC   Stop after SEC seconds (default: 0, run until Ctrl-C)
  -o, --output FILE    Log file (default: resource_monitor_<timestamp>.log)
  -p, --pid PIDS       Comma-separated root PIDs; also monitor their process trees
  -t, --tmux-session S Monitor process trees in an existing tmux session
  -h, --help           Show this help

Examples:
  bash scripts/monitor_resources.sh
  bash scripts/monitor_resources.sh -i 2 -o /path/to/resources.log
  bash scripts/monitor_resources.sh -i 5 -d 3600 -o resources.log
  bash scripts/monitor_resources.sh -t nlr_chr5_test -i 5 -o resources.log
EOF
}

interval=5
duration=0
output=""
pid_roots=""
tmux_session=""

while [ "$#" -gt 0 ]; do
    case "$1" in
        -i|--interval)
            [ "$#" -ge 2 ] || { usage >&2; exit 2; }
            interval="$2"
            shift 2
            ;;
        -d|--duration)
            [ "$#" -ge 2 ] || { usage >&2; exit 2; }
            duration="$2"
            shift 2
            ;;
        -o|--output)
            [ "$#" -ge 2 ] || { usage >&2; exit 2; }
            output="$2"
            shift 2
            ;;
        -p|--pid)
            [ "$#" -ge 2 ] || { usage >&2; exit 2; }
            pid_roots="$2"
            shift 2
            ;;
        -t|--tmux-session)
            [ "$#" -ge 2 ] || { usage >&2; exit 2; }
            tmux_session="$2"
            shift 2
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        *)
            echo "Unknown argument: $1" >&2
            usage >&2
            exit 2
            ;;
    esac
done

if ! [[ "${interval}" =~ ^[0-9]+$ ]] || [ "${interval}" -lt 1 ]; then
    echo "ERROR: --interval must be a positive integer" >&2
    exit 2
fi
if ! [[ "${duration}" =~ ^[0-9]+$ ]]; then
    echo "ERROR: --duration must be a non-negative integer" >&2
    exit 2
fi
if [ -n "${pid_roots}" ] && [ -n "${tmux_session}" ]; then
    echo "ERROR: --pid and --tmux-session are mutually exclusive" >&2
    exit 2
fi

resolve_process_roots() {
    local roots=""
    local pid
    local -a pids

    if [ -n "${pid_roots}" ]; then
        IFS=',' read -r -a pids <<< "${pid_roots}"
        for pid in "${pids[@]}"; do
            pid="${pid//[[:space:]]/}"
            [ -n "${pid}" ] || continue
            if ! [[ "${pid}" =~ ^[0-9]+$ ]]; then
                echo "ERROR: invalid PID: ${pid}" >&2
                return 1
            fi
            if ! kill -0 "${pid}" 2>/dev/null; then
                echo "ERROR: PID is not running: ${pid}" >&2
                return 1
            fi
            roots+="${roots:+,}${pid}"
        done
    elif [ -n "${tmux_session}" ]; then
        if ! command -v tmux >/dev/null 2>&1; then
            echo "ERROR: tmux not found" >&2
            return 1
        fi
        if ! tmux has-session -t "${tmux_session}" 2>/dev/null; then
            echo "ERROR: tmux session not found: ${tmux_session}" >&2
            return 1
        fi
        while IFS= read -r pid; do
            [[ "${pid}" =~ ^[0-9]+$ ]] || continue
            roots+="${roots:+,}${pid}"
        done < <(tmux list-panes -t "${tmux_session}" -F '#{pane_pid}')
    fi

    if [ -z "${roots}" ]; then
        echo "ERROR: no process roots resolved" >&2
        return 1
    fi
    printf '%s' "${roots}"
}

process_summary() {
    local roots="$1"
    if [ -z "${roots}" ]; then
        printf 'NA\tNA\tNA\n'
        return 0
    fi

    ps -eo pid=,ppid=,pcpu=,rss= | awk -v roots="${roots}" -v monitor="$$" '
        BEGIN {
            n = split(roots, items, ",")
            for (i = 1; i <= n; i++) {
                wanted[items[i] + 0] = 1
            }
        }
        {
            pid[NR] = $1 + 0
            ppid[NR] = $2 + 0
            pcpu[NR] = $3 + 0
            rss[NR] = $4 + 0
        }
        END {
            changed = 1
            while (changed) {
                changed = 0
                for (i = 1; i <= NR; i++) {
                    if (pid[i] != monitor && !(pid[i] in wanted) && (ppid[i] in wanted)) {
                        wanted[pid[i]] = 1
                        changed = 1
                    }
                }
            }
            count = 0
            cpu = 0
            rss_sum = 0
            for (i = 1; i <= NR; i++) {
                if (pid[i] in wanted) {
                    count++
                    cpu += pcpu[i]
                    rss_sum += rss[i]
                }
            }
            printf "%d\t%.1f\t%.2f\n", count, cpu, rss_sum / 1024 / 1024
        }
    '
}

process_roots=""
if [ -n "${pid_roots}" ] || [ -n "${tmux_session}" ]; then
    process_roots=$(resolve_process_roots)
fi

if [ -z "${output}" ]; then
    output="resource_monitor_$(date '+%Y%m%d_%H%M%S').log"
fi
mkdir -p "$(dirname "${output}")"

finish() {
    if [[ -n ${sleeper:-} ]]; then kill "$sleeper" 2>/dev/null || true; fi
    echo
    echo "Monitor stopped. Log: ${output}"
    exit 0
}
trap finish INT TERM

{
    printf '# host=%s\n' "$(hostname)"
    printf '# start=%s interval=%ss duration=%ss\n' \
        "$(date '+%Y-%m-%d %H:%M:%S')" "${interval}" "${duration}"
    printf '# process_roots=%s\n' "${process_roots:-system}"
    printf 'timestamp\tcpu_percent\tload1\tload5\tload15\t'
    printf 'mem_used_gib\tmem_total_gib\tmem_percent\t'
    printf 'swap_used_gib\tswap_total_gib\t'
    printf 'proc_count\tproc_cpu_sum\tproc_rss_gib\tgpus\n'
} > "${output}"

echo "Monitoring CPU/GPU/memory. Log: ${output}"
if [ -n "${process_roots}" ]; then
    echo "Process trees: ${process_roots}"
else
    echo "Process trees: not filtered (system-wide)"
fi
echo "Press Ctrl-C to stop."

read_cpu() {
    local _ user nice system idle iowait irq softirq steal _
    read -r _ user nice system idle iowait irq softirq steal _ < /proc/stat
    printf '%s %s\n' \
        "$((user + nice + system + idle + iowait + irq + softirq + steal))" \
        "$((idle + iowait))"
}

read_memory() {
    local total available swap_total swap_free
    total=$(awk '/^MemTotal:/ {print $2}' /proc/meminfo)
    available=$(awk '/^MemAvailable:/ {print $2}' /proc/meminfo)
    swap_total=$(awk '/^SwapTotal:/ {print $2}' /proc/meminfo)
    swap_free=$(awk '/^SwapFree:/ {print $2}' /proc/meminfo)
    printf '%s %s %s %s\n' "${total}" "${available}" "${swap_total}" "${swap_free}"
}

gpu_summary() {
    if ! command -v nvidia-smi >/dev/null 2>&1; then
        printf 'NA'
        return 0
    fi

    local summary
    summary=$(nvidia-smi \
        --query-gpu=index,utilization.gpu,memory.used,memory.total,temperature.gpu,power.draw \
        --format=csv,noheader,nounits 2>/dev/null \
        | awk -F',' '
            {
                for (i = 1; i <= NF; i++) {
                    gsub(/^[[:space:]]+|[[:space:]]+$/, "", $i)
                }
                if (sep != "") sep = "; "
                printf "%sgpu%s util=%s%% mem=%s/%sMiB temp=%sC power=%sW", \
                    sep, $1, $2, $3, $4, $5, $6
                sep = "; "
            }
        ' || true)

    printf '%s' "${summary:-NA}"
}

read -r cpu_total_prev cpu_idle_prev < <(read_cpu)
start_time=${SECONDS}

while :; do
    sleep "${interval}" &
    sleeper=$!
    wait "$sleeper"
    sleeper=''

    read -r cpu_total_now cpu_idle_now < <(read_cpu)
    cpu_total_delta=$((cpu_total_now - cpu_total_prev))
    cpu_idle_delta=$((cpu_idle_now - cpu_idle_prev))

    if [ "${cpu_total_delta}" -gt 0 ]; then
        cpu_percent=$(awk -v total="${cpu_total_delta}" -v idle="${cpu_idle_delta}" \
            'BEGIN { printf "%.1f", 100 * (total - idle) / total }')
    else
        cpu_percent="0.0"
    fi

    read -r load1 load5 load15 _ < /proc/loadavg
    read -r mem_total mem_available swap_total swap_free < <(read_memory)

    mem_used_kb=$((mem_total - mem_available))
    swap_used_kb=$((swap_total - swap_free))

    mem_used_gib=$(awk -v kb="${mem_used_kb}" 'BEGIN { printf "%.2f", kb / 1024 / 1024 }')
    mem_total_gib=$(awk -v kb="${mem_total}" 'BEGIN { printf "%.2f", kb / 1024 / 1024 }')
    mem_percent=$(awk -v used="${mem_used_kb}" -v total="${mem_total}" \
        'BEGIN { if (total > 0) printf "%.1f", 100 * used / total; else print "0.0" }')
    swap_used_gib=$(awk -v kb="${swap_used_kb}" 'BEGIN { printf "%.2f", kb / 1024 / 1024 }')
    swap_total_gib=$(awk -v kb="${swap_total}" 'BEGIN { printf "%.2f", kb / 1024 / 1024 }')

    gpus=$(gpu_summary)
    read -r proc_count proc_cpu proc_rss < <(process_summary "${process_roots}")
    row=$(printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s' \
        "$(date '+%Y-%m-%d %H:%M:%S')" \
        "${cpu_percent}" "${load1}" "${load5}" "${load15}" \
        "${mem_used_gib}" "${mem_total_gib}" "${mem_percent}" \
        "${swap_used_gib}" "${swap_total_gib}" \
        "${proc_count}" "${proc_cpu}" "${proc_rss}" "${gpus}")

    printf '%s\n' "${row}" >> "${output}"
    printf '%s\n' "${row}"

    cpu_total_prev=${cpu_total_now}
    cpu_idle_prev=${cpu_idle_now}

    if [ "${duration}" -gt 0 ] && [ $((SECONDS - start_time)) -ge "${duration}" ]; then
        finish
    fi
done
