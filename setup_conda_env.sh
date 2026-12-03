#!/usr/bin/env bash
set -euo pipefail

project_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
workspace="$(cd -- "$project_dir/.." && pwd -P)"
case "${1:-}" in
    geo) kind=geo; prefix="${FLOMART_GEO_PREFIX:-$workspace/.conda/flomart-geo}"; setup_name=geo ;;
    model) kind=model; prefix="${FLOMART_MODEL_PREFIX:-$workspace/.conda/flomart-model}"; setup_name=model ;;
    aa) kind=aa; prefix="${FLOMART_AA_PREFIX:-$project_dir/.conda/flomart-aa}"; setup_name=assignement_areas ;;
    *) printf 'Select the geo, model, or aa environment.\n' >&2; exit 2 ;;
esac
shift
spec="$project_dir/environment_${kind}.yml"
update=false

while (( $# )); do
    case "$1" in
        --help|-h)
            printf 'Usage: setup_conda_flomart_%s.sh [--prefix PATH] [--update]\n' "$setup_name"
            printf 'Create the environment defined in %s.\n' "$spec"
            printf 'Default prefix: %s\nUse --update to refresh an existing environment.\n' "$prefix"
            exit 0
            ;;
        --prefix)
            if [[ -z "${2:-}" || "$2" == -* ]]; then
                printf '%s requires a directory path.\n' "$1" >&2
                exit 2
            fi
            prefix="$2"
            shift
            ;;
        --update) update=true ;;
        *) printf 'Unknown option: %s\n' "$1" >&2; exit 2 ;;
    esac
    shift
done
[[ "$prefix" == /* ]] || prefix="$PWD/$prefix"

if [[ -f "$prefix/conda-meta/history" && -x "$prefix/bin/python" && "$update" == false ]]; then
    printf 'Conda environment already exists at %s. Use --update to refresh it.\n' "$prefix"
    exit 0
fi

conda_dir="${FLOMART_CONDA_DIR:-$workspace/.conda}"
bootstrap="${conda_dir%/}/miniforge3"
find_conda() {
    local candidate
    for candidate in "${CONDA_EXE:-}" "$(type -P conda || true)" \
        "$conda_dir/miniforge3/bin/conda" "$conda_dir/conda/bin/conda" \
        "$workspace/.conda/miniforge3/bin/conda" "$workspace/.conda/conda/bin/conda" \
        "$HOME/miniforge3/bin/conda" "$HOME/miniconda3/bin/conda" "$HOME/anaconda3/bin/conda" /opt/conda/bin/conda; do
        if [[ -x "$candidate" ]] && "$candidate" info --base >/dev/null 2>&1; then
            printf '%s\n' "$candidate"
            return 0
        fi
    done
    return 1
}

install_miniforge() (
    local version=26.9.4-2 platform sha256 asset installer installing=false installed=false
    platform="$(uname -s)-$(uname -m)"
    case "$platform" in
        Linux-x86_64) sha256=bbaf16b3897da24c4be50315934ba74848f617b4495982841d6a0a60e0edbbdf ;;
        Linux-aarch64) sha256=1adf18b530e4ffb00886ce6d5bd2eb1fa6311d2f14709b13bd154d8cd98d94c8 ;;
        *)
            printf 'Automatic Miniforge installation is unavailable for %s. Install Conda for this platform and rerun.\n' "$platform" >&2
            exit 1
            ;;
    esac
    mkdir -p -- "$conda_dir"
    if command -v flock >/dev/null 2>&1; then
        exec 9>"$conda_dir/miniforge-install.lock"
        if ! flock -n 9; then
            printf 'Waiting for another Miniforge installation to finish\n' >&2
            flock 9
        fi
    fi
    if [[ -f "$bootstrap/etc/profile.d/conda.sh" ]] && "$bootstrap/bin/python" -m conda info --base >/dev/null 2>&1; then
        exit 0
    fi
    if [[ -e "$bootstrap" || -L "$bootstrap" ]]; then
        printf 'The Conda install location exists but is unusable: %s\n' "$bootstrap" >&2
        exit 1
    fi
    command -v curl >/dev/null || { echo "curl is required to download Miniforge." >&2; exit 1; }
    command -v sha256sum >/dev/null || { echo "sha256sum is required to verify Miniforge." >&2; exit 1; }
    asset="Miniforge3-$version-$platform.sh"
    installer="$(mktemp)"
    trap 'rm -f -- "$installer"; if [[ "$installing" == true && "$installed" == false ]]; then rm -rf -- "$bootstrap"; fi' EXIT
    printf 'Setting up Miniforge in %s\n' "$bootstrap" >&2
    printf 'Downloading %s from GitHub\n' "$asset" >&2
    curl --fail --progress-bar --show-error --location --connect-timeout 15 --max-time 300 \
        --speed-limit 1024 --speed-time 30 --retry 2 --proto '=https' --proto-redir '=https' \
        --output "$installer" "https://github.com/conda-forge/miniforge/releases/download/$version/$asset"
    printf 'Verifying the Miniforge installer checksum\n' >&2
    if ! printf '%s  %s\n' "$sha256" "$installer" | sha256sum --check --status; then
        printf 'Miniforge installer checksum failed for %s.\n' "$asset" >&2
        exit 1
    fi
    installing=true
    printf 'Installing the verified Miniforge download\n' >&2
    bash "$installer" -b -p "$bootstrap"
    "$bootstrap/bin/python" -m conda info --base >/dev/null
    [[ -f "$bootstrap/etc/profile.d/conda.sh" ]]
    installed=true
)

if ! conda_bin="$(find_conda)"; then
    install_miniforge
    conda_bin="$(find_conda)"
fi

mkdir -p -- "$(dirname -- "$prefix")"
if command -v flock >/dev/null 2>&1; then
    exec 9>"$prefix.setup.lock"
    flock 9
fi
if [[ -f "$prefix/conda-meta/history" ]]; then
    if [[ "$update" == true || ! -x "$prefix/bin/python" ]]; then
        "$conda_bin" env update --prefix "$prefix" --file "$spec"
    fi
else
    "$conda_bin" env create --yes --prefix "$prefix" --file "$spec"
fi
if [[ ! -x "$prefix/bin/python" ]]; then
    printf 'Conda did not install Python at %s.\n' "$prefix" >&2
    exit 1
fi
printf 'Conda environment ready at %s\n' "$prefix"
