#!/bin/bash
resolve_conda_root() {
    local root="${CONDA_ROOT:-${LIFTOFF_CONDA_ROOT:-}}"
    if [[ -z $root && -x ${CONDA_EXE:-} ]]; then
        root=$(dirname "$(dirname "$CONDA_EXE")")
    fi
    if [[ -z $root ]] && command -v conda >/dev/null; then
        root=$(conda info --base) || return 1
    fi
    if [[ -z $root || ! -f $root/etc/profile.d/conda.sh ]]; then
        echo "ERROR: conda.sh not found under '$root'; configure --conda-root" >&2
        return 1
    fi
    printf '%s\n' "$root"
}

activate_env() {
    local root=$1 prefix=$2
    if [[ ! -f $root/etc/profile.d/conda.sh || ! -d $prefix ]]; then
        echo "ERROR: invalid Conda root '$root' or environment '$prefix'" >&2
        return 1
    fi
    set +u
    source "$root/etc/profile.d/conda.sh" && conda activate "$prefix" || {
        set -u
        echo "ERROR: could not activate $prefix using $root" >&2
        return 1
    }
    set -u
}
