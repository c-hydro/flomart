#!/bin/bash -e
set -euo pipefail

#-----------------------------------------------------------------------------------------
# Script information
script_name='APP - RUNNER FLOMART - ABACUS'
script_version='1.0.0'
script_date='2026/12/02'

# Execution example
# ./app_flomart_abacus_exec.sh --overwrite
#-----------------------------------------------------------------------------------------

#-----------------------------------------------------------------------------------------
# Get script, configuration, and environment paths
app_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
settings_dir="$app_dir"
workspace_dir="$(cd -- "$app_dir/../../.." && pwd -P)"
env_dir="${FLOMART_GEO_PREFIX:-$workspace_dir/.conda/flomart-geo}"

# define script_file and settings_file
script_file="$app_dir/app_flomart_abacus_main.py"
settings_file="$settings_dir/app_flomart_abacus_metauro.json"

# set python interpreter
python="$env_dir/bin/python"
#-----------------------------------------------------------------------------------------

#-----------------------------------------------------------------------------------------
# Info script start
printf ' ===================================================================================\n' >&2
printf ' ==> %s (Version: %s Release_Date: %s)\n' "$script_name" "$script_version" "$script_date" >&2
printf ' ==> START ...\n' >&2
#-----------------------------------------------------------------------------------------

#-----------------------------------------------------------------------------------------
# Check the Conda environment before starting the algorithm
printf ' ==> CHECK CONDA ENVIRONMENT ... %s\n' "$env_dir" >&2
if [[ ! -f "$env_dir/conda-meta/history" || ! -x "$python" ]]; then
    printf ' ==> STOP. The flomart-geo environment is missing or incomplete.\n' >&2
    printf ' ==> Run %q before starting abacus.\n' "$workspace_dir/setup_conda_flomart_geo.sh" >&2
    exit 1
fi
printf ' ==> CHECK CONDA ENVIRONMENT ... DONE\n' >&2
#-----------------------------------------------------------------------------------------

#-----------------------------------------------------------------------------------------
# Run the abacus algorithm
if [[ "${1:-}" == compare ]]; then
    script_file="$app_dir/app_flomart_abacus_compare.py"
    shift
fi
command_line=(env -u PROJ_LIB -u PROJ_DATA "$python" -B "$script_file" --config "$settings_file" "$@")
printf ' ==> COMPUTE ABACUS ...\n' >&2
printf ' ==> COMMAND LINE:' >&2
printf ' %q' "${command_line[@]}" >&2
printf '\n' >&2

if "${command_line[@]}"; then
    printf ' ==> COMPUTE ABACUS ... DONE\n' >&2
else
    status=$?
    printf ' ==> COMPUTE ABACUS ... FAILED (exit status %d)\n' "$status" >&2
    exit "$status"
fi
#-----------------------------------------------------------------------------------------

#-----------------------------------------------------------------------------------------
# Info script end
printf ' ==> %s (Version: %s Release_Date: %s)\n' "$script_name" "$script_version" "$script_date" >&2
printf ' ==> ... END\n' >&2
printf ' ==> Bye, Bye\n' >&2
printf ' ===================================================================================\n' >&2
#-----------------------------------------------------------------------------------------
