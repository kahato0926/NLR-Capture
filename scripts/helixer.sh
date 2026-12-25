#!/bin/bash
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
source "$root/pipeline/conda_utils.sh"
check=false
if [[ ${1:-} == --check ]]; then
    check=true
elif (( $# < 2 )); then
    echo 'Usage: helixer.sh genome.fa output.gff [lineage] | --check' >&2
    exit 2
else
    genome=$(realpath -e "$1")
    outgff=$(realpath -m "$2")
    mkdir -p "$(dirname "$outgff")"
fi
lineage=${3:-${HELIXER_LINEAGE:-land_plant}}
slurm_mask=''
if [[ -n ${SLURM_JOB_ID:-} ]]; then
    slurm_mask=${CUDA_VISIBLE_DEVICES:-}
    case $slurm_mask in
        ''|-1|NoDevFiles|void|none)
            echo 'Slurm did not expose a GPU via CUDA_VISIBLE_DEVICES; request a GPU allocation' >&2; exit 2 ;;
    esac
    if [[ -n ${HELIXER_GPU:-} ]]; then
        echo 'Slurm allocation controls GPU selection; ignoring HELIXER_GPU'
    fi
    if (( ${GPU_MIN_FREE_MB:-0} > 0 )); then
        echo 'Slurm allocation controls GPU access; disabling host-index GPU memory waiting'
    fi
    GPU_MIN_FREE_MB=0
elif [[ -n ${HELIXER_GPU:-} ]]; then
    export CUDA_VISIBLE_DEVICES="$HELIXER_GPU"
fi
mode=${HELIXER_MODE:-sif}
if [[ $mode == auto ]]; then
    mode=sif
    if [[ -n ${HELIXER_EXEC:-}${HELIXER_CONDA_ENV:-} ]] || command -v Helixer.py >/dev/null; then mode=direct; fi
fi
prefix=()
executable=(Helixer.py)
extra=()
read -r -a extra <<< "${HELIXER_EXTRA_ARGS:-}"
cache=${XDG_DATA_HOME:-$HOME/.local/share}/Helixer/models
model=''
binds=()
for index in "${!extra[@]}"; do
    case ${extra[index]} in
        --model-filepath|--downloaded-model-path)
            path=$(realpath -e "${extra[index+1]:?missing model path}")
            extra[index+1]=$path
            if [[ ${extra[index]} == --model-filepath ]]; then model=$path; else cache=$path; fi
            binds+=(-B "$path:$path:ro") ;;
        --model-filepath=*|--downloaded-model-path=*) echo 'Separate model option and path with a space' >&2; exit 2 ;;
    esac
done
case $mode in
    direct)
        if [[ -n ${HELIXER_CONDA_ENV:-} ]]; then
            activate_env "${HELIXER_CONDA_ROOT:-${LIFTOFF_CONDA_ROOT:-}}" "$HELIXER_CONDA_ENV"
            # Some system libstdc++ versions are older than the C++ ABI needed
            # by Conda's libicui18n/sqlite stack. Keep this override local to
            # the direct Helixer process; SIF and the main pipeline environment
            # must retain their own dynamic-library search path.
            export LD_LIBRARY_PATH="$HELIXER_CONDA_ENV/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
        fi
        program=${HELIXER_EXEC:-$(command -v Helixer.py || command -v helixer)}
        executable=("$program")
        if [[ -f $program && ! -x $program ]]; then executable=(python "$program"); fi
        ;;
    sif)
        runtime=${CONTAINER_RUNTIME:-$(command -v singularity || command -v apptainer || true)}
        image=${HELIXER_SIF:-$root/external/helixer.sif}
        [[ -x $(command -v "$runtime" || true) && -f $image ]] || { echo 'Missing SIF image or runtime' >&2; exit 2; }
        parent=${APPTAINER_TMPDIR:-${SINGULARITY_TMPDIR:-${TMPDIR:-/tmp}}}
        private_tmp=$(mktemp -d "$parent/nlr-helixer.XXXXXXXX")
        trap 'rm -rf -- "$private_tmp"' EXIT
        export APPTAINER_TMPDIR="$private_tmp" SINGULARITY_TMPDIR="$private_tmp"
        if [[ $check == false ]]; then
            binds+=(-B "$(dirname "$outgff"):/output" -B "$genome:/input.fa:ro")
            genome=/input.fa
            outgff=/output/$(basename "$outgff")
        fi
        prefix=("$runtime" exec --nv "${binds[@]}" "$image") ;;
    *) echo "Invalid Helixer mode: $mode" >&2; exit 2 ;;
esac
if [[ -n $slurm_mask ]]; then
    # Activation hooks and inherited container overrides must not replace
    # the mask assigned by Slurm (which may contain GPU/MIG UUIDs).
    export CUDA_VISIBLE_DEVICES="$slurm_mask"
    export SINGULARITYENV_CUDA_VISIBLE_DEVICES="$slurm_mask"
    export APPTAINERENV_CUDA_VISIBLE_DEVICES="$slurm_mask"
fi
if [[ $check == true ]]; then
    "${prefix[@]}" "${executable[@]}" --help >/dev/null
    "${prefix[@]}" python3 -c '
import os, shutil, sys
from pathlib import Path
if not shutil.which("helixer_post_bin"): sys.exit("Missing helixer_post_bin on PATH")
model, cache, lineage = sys.argv[1:]
paths = [Path(model)] if model else (Path(cache) / lineage).glob("*.h5")
if not any(p.is_file() and p.stat().st_size and os.access(p, os.R_OK) for p in paths):
    sys.exit("Missing readable model: " + (model or cache + "/" + lineage))
import tensorflow as tf
devices = tf.config.list_physical_devices("GPU")
print("TensorFlow", tf.__version__, "GPU devices:", devices)
visible = os.environ.get("CUDA_VISIBLE_DEVICES", "")
if len(devices) < max(1, len(visible.split(","))): sys.exit("Requested GPU(s) not visible to TensorFlow")
' "$model" "$cache" "$lineage"
    exit 0
fi
if (( ${GPU_MIN_FREE_MB:-0} > 0 )); then
    deadline=$((SECONDS + ${GPU_WAIT_TIMEOUT:-3600}))
    IFS=, read -ra devices <<< "${HELIXER_GPU:?GPU wait requires explicit GPU indices}"
    while true; do
        ready=true
        for device in "${devices[@]}"; do
            free=$(nvidia-smi -i "$device" --query-gpu=memory.free --format=csv,noheader,nounits)
            [[ $free =~ ^[0-9]+$ ]] || exit 2
            if (( free < GPU_MIN_FREE_MB )); then ready=false; fi
        done
        if [[ $ready == true ]]; then break; fi
        remaining=$((deadline - SECONDS))
        (( remaining > 0 )) || { echo 'GPU wait timed out' >&2; exit 1; }
        echo "Waiting for $GPU_MIN_FREE_MB MiB on GPU $HELIXER_GPU"
        sleep "$((remaining < 30 ? remaining : 30))"
    done
fi
"${prefix[@]}" "${executable[@]}" --fasta-path "$genome" --lineage "$lineage" \
    --gff-output-path "$outgff" "${extra[@]}"
