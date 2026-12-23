#!/bin/bash
# Install Helixer, HelixerPost, TensorFlow GPU support and models in one
# Conda environment.
set -euo pipefail

usage() {
    cat <<'EOF'
Usage: install_helixer.sh [options]

Options:
  -e, --env NAME_OR_PATH     Conda environment (default: helixer)
  -w, --workdir DIR          Source checkout directory (default: $HOME)
  -l, --lineage LINEAGE      Model lineage (default: land_plant)
  -m, --model-dir DIR        Custom model download directory
  -c, --conda-root DIR       Conda installation root
      --pip-index-url URL    pip index URL, e.g. https://pypi.tuna.tsinghua.edu.cn/simple
      --pip-trusted-host H   pip trusted host for an HTTP(S) mirror
      --tf-version VERSION   GPU TensorFlow version (default: 2.15.1)
      --rust-version VER     Conda Rust version (default: 1.100.0)
      --cpu                  Skip the TensorFlow CUDA extra
      --skip-models          Do not download models
  -h, --help                 Show this help

Examples:
  bash scripts/install_helixer.sh
  bash scripts/install_helixer.sh -e /home/user/.conda/envs/helixer
  bash scripts/install_helixer.sh --pip-index-url https://pypi.tuna.tsinghua.edu.cn/simple
  bash scripts/install_helixer.sh --cpu --skip-models
EOF
}

log() {
    printf '[install_helixer] %s\n' "$*"
}

fail() {
    printf '[install_helixer] ERROR: %s\n' "$*" >&2
    exit 1
}

ENV_NAME="helixer"
WORKDIR="${HOME}"
LINEAGE="land_plant"
MODEL_DIR=""
CONDA_ROOT=""
PIP_INDEX_URL_ARG=""
PIP_TRUSTED_HOST_ARG=""
source "$(dirname "$0")/../config/versions.env"
INSTALL_GPU_TF=true
DOWNLOAD_MODELS=true

while [ "$#" -gt 0 ]; do
    case "$1" in
        -e|--env)
            [ "$#" -ge 2 ] || fail "$1 requires a value"
            ENV_NAME="$2"
            shift 2
            ;;
        -w|--workdir)
            [ "$#" -ge 2 ] || fail "$1 requires a value"
            WORKDIR="$2"
            shift 2
            ;;
        -l|--lineage)
            [ "$#" -ge 2 ] || fail "$1 requires a value"
            LINEAGE="$2"
            shift 2
            ;;
        -m|--model-dir)
            [ "$#" -ge 2 ] || fail "$1 requires a value"
            MODEL_DIR="$2"
            shift 2
            ;;
        -c|--conda-root)
            [ "$#" -ge 2 ] || fail "$1 requires a value"
            CONDA_ROOT="$2"
            shift 2
            ;;
        --pip-index-url)
            [ "$#" -ge 2 ] || fail "$1 requires a value"
            PIP_INDEX_URL_ARG="$2"
            shift 2
            ;;
        --pip-trusted-host)
            [ "$#" -ge 2 ] || fail "$1 requires a value"
            PIP_TRUSTED_HOST_ARG="$2"
            shift 2
            ;;
        --tf-version)
            [ "$#" -ge 2 ] || fail "$1 requires a value"
            TF_VERSION="$2"
            shift 2
            ;;
        --rust-version)
            [ "$#" -ge 2 ] || fail "$1 requires a value"
            RUST_VERSION="$2"
            shift 2
            ;;
        --cpu)
            INSTALL_GPU_TF=false
            shift
            ;;
        --skip-models)
            DOWNLOAD_MODELS=false
            shift
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        *)
            fail "unknown argument: $1"
            ;;
    esac
done

[ "$(uname -s)" = "Linux" ] || fail "Helixer manual installation is Linux-only"
command -v git >/dev/null 2>&1 || fail "git is required"

if [ -n "${PIP_INDEX_URL_ARG}" ]; then
    export PIP_INDEX_URL="${PIP_INDEX_URL_ARG}"
    log "Using custom pip index"
fi
if [ -n "${PIP_TRUSTED_HOST_ARG}" ]; then
    export PIP_TRUSTED_HOST="${PIP_TRUSTED_HOST_ARG}"
    log "Using pip trusted host: ${PIP_TRUSTED_HOST}"
fi

if [ -z "${CONDA_ROOT}" ]; then
    CONDA_EXE_PATH="${CONDA_EXE:-}"
    if [ -z "${CONDA_EXE_PATH}" ]; then
        CONDA_EXE_PATH="$(command -v conda || true)"
    fi
    if [ -z "${CONDA_EXE_PATH}" ]; then
        for candidate in \
            "/opt/conda/bin/conda" \
            "${HOME}/miniconda3/bin/conda" \
            "${HOME}/anaconda3/bin/conda" \
            "${HOME}/.conda/bin/conda"; do
            if [ -x "${candidate}" ]; then
                CONDA_EXE_PATH="${candidate}"
                break
            fi
        done
    fi
    [ -n "${CONDA_EXE_PATH}" ] || fail "conda was not found; pass --conda-root"
    CONDA_EXE_PATH="$(readlink -f "${CONDA_EXE_PATH}")"
    CONDA_ROOT="$(dirname "$(dirname "${CONDA_EXE_PATH}")")"
fi

CONDA_SH="${CONDA_ROOT}/etc/profile.d/conda.sh"
CONDA_CMD="${CONDA_ROOT}/bin/conda"
[ -f "${CONDA_SH}" ] || fail "conda.sh not found: ${CONDA_SH}"
[ -x "${CONDA_CMD}" ] || fail "conda executable not found: ${CONDA_CMD}"

mkdir -p "${WORKDIR}"
WORKDIR="$(readlink -f "${WORKDIR}")"

if [[ "${ENV_NAME}" == */* ]]; then
    ENV_PREFIX="$(readlink -f "${ENV_NAME}" 2>/dev/null || printf '%s' "${ENV_NAME}")"
    ENV_SPEC=(-p "${ENV_PREFIX}")
else
    ENV_PREFIX="$("${CONDA_CMD}" env list | awk -v name="${ENV_NAME}" '$1 == name {print $NF; exit}')"
    if [ -z "${ENV_PREFIX}" ]; then
        ENV_PREFIX="${CONDA_ROOT}/envs/${ENV_NAME}"
    fi
    ENV_SPEC=(-n "${ENV_NAME}")
fi

if [ ! -x "${ENV_PREFIX}/bin/python" ]; then
    log "Creating Conda environment: ${ENV_NAME}"
    "${CONDA_CMD}" create -y "${ENV_SPEC[@]}" -c conda-forge --override-channels \
        python=3.10 pip
fi

set +u
# shellcheck disable=SC1090
source "${CONDA_SH}"
if ! conda activate "${ENV_PREFIX}"; then
    set -u
    fail "failed to activate Conda environment: ${ENV_PREFIX}"
fi
set -u

ENV_PREFIX="${CONDA_PREFIX}"
log "Using Conda environment: ${ENV_PREFIX}"

python -m pip install --upgrade pip wheel

checkout_revision() {
    local repo=$1 revision=$2 dest="$WORKDIR/$1"
    if [[ ! -e $dest ]]; then
        git init -q "$dest"
        git -C "$dest" remote add origin "https://github.com/usadellab/$repo.git"
        git -C "$dest" fetch --depth 1 origin "$revision"
        git -C "$dest" checkout --detach FETCH_HEAD
    fi
    [[ $(git -C "$dest" rev-parse HEAD) == "$revision" ]] && git -C "$dest" diff --quiet HEAD -- ||
        fail "Different or modified checkout at $dest; use a fresh --workdir"
}
HELIXER_SRC="${WORKDIR}/Helixer"
checkout_revision Helixer "$HELIXER_REV"

log "Installing Helixer Python dependencies"
(
    cd "${HELIXER_SRC}"
    python -m pip install -r requirements.3.10.txt
    python -m pip install .
)
[ -x "${CONDA_PREFIX}/bin/Helixer.py" ] || fail "Helixer.py was not installed"

if [ "${INSTALL_GPU_TF}" = true ]; then
    log "Installing TensorFlow CUDA extra: tensorflow[and-cuda]==${TF_VERSION}"
    python -m pip install "tensorflow[and-cuda]==${TF_VERSION}"
fi

log "Installing HelixerPost build dependencies"
conda install -y -c conda-forge --override-channels \
    "hdf5=1.14.*" "rust=${RUST_VERSION}" pkg-config

HELIXERPOST_SRC="${WORKDIR}/HelixerPost"
checkout_revision HelixerPost "$HELIXERPOST_REV"

log "Building HelixerPost"
(
    cd "${HELIXERPOST_SRC}"
    export HDF5_DIR="${CONDA_PREFIX}"
    export PKG_CONFIG_PATH="${CONDA_PREFIX}/lib/pkgconfig:${PKG_CONFIG_PATH:-}"
    export LD_LIBRARY_PATH="${CONDA_PREFIX}/lib:${LD_LIBRARY_PATH:-}"
    export RUSTFLAGS="-C link-args=-Wl,-rpath,${CONDA_PREFIX}/lib"
    cargo build --release
    install -m 755 target/release/helixer_post_bin \
        "${CONDA_PREFIX}/bin/helixer_post_bin"
)

command -v helixer_post_bin >/dev/null 2>&1 \
    || fail "helixer_post_bin was not installed into PATH"
"${CONDA_PREFIX}/bin/helixer_post_bin" >/dev/null 2>&1 || true

if [ "${DOWNLOAD_MODELS}" = true ]; then
    if [ -n "${MODEL_DIR}" ]; then
        mkdir -p "${MODEL_DIR}"
        MODEL_DIR="$(readlink -f "${MODEL_DIR}")"
        log "Downloading ${LINEAGE} model into ${MODEL_DIR}"
        "${CONDA_PREFIX}/bin/fetch_helixer_models.py" \
            -l "${LINEAGE}" -c "${MODEL_DIR}"
    else
        log "Downloading ${LINEAGE} model into the default Helixer model directory"
        "${CONDA_PREFIX}/bin/fetch_helixer_models.py" -l "${LINEAGE}"
    fi
fi

log "Installation complete"
log "Helixer:        ${CONDA_PREFIX}/bin/Helixer.py"
log "HelixerPost:    ${CONDA_PREFIX}/bin/helixer_post_bin"
if [ -n "${MODEL_DIR}" ]; then
    log "Model directory: ${MODEL_DIR}"
else
    log "Model directory: ~/.local/share/Helixer/models"
fi
log ""
log "Configure NLR-Capture from the nlr_capture environment:"
log "  python set.py --force --helixer-mode direct \\"
log "    --helixer-conda-env ${CONDA_PREFIX}"
if [ "${INSTALL_GPU_TF}" = true ]; then
    log "Add --helixer-gpu 0 to pin Helixer to the first GPU."
fi
