Operational launcher
====================

This Bash template follows the Metauro ECMWF0100 workflow. It selects
the latest available hourly discharge cycle for the current UTC day,
runs FloMart for that cycle, and passes the same timestamp to the
dataset-transfer tool when FloMart succeeds. The paths, domain and
forecast source come from your deployment and settings files.

Deployment settings
-------------------

Set these variables in the scheduler or service that launches the script.
Use absolute paths so the launcher can run from any working directory.

.. list-table::
   :header-rows: 1

   * - Variable
     - Value
   * - ``CONDA_ROOT`` and ``FLOMART_ENV``
     - Conda installation directory and the FloMart environment name or prefix.
   * - ``FLOMART_ROOT`` and ``FLOMART_SETTINGS``
     - FloMart checkout and the MAIN settings JSON for the domain and forecast source.
   * - ``FORECAST_ARCHIVE``
     - Discharge archive root. The template looks for ``YYYY/MM/DD/HH`` directories in UTC.
   * - ``TRANSFER_SCRIPT`` and ``TRANSFER_SETTINGS``
     - Dataset-transfer Python entry point and the settings JSON that maps FloMart outputs to their publication destinations.

Launcher template
-----------------

.. code-block:: bash

   #!/usr/bin/env bash
   set -eo pipefail

   # Script information
   script_name='FloMart operational runner'

   # Application and deployment paths
   : "${CONDA_ROOT:?Set the Conda installation directory}"
   : "${FLOMART_ENV:?Set the FloMart Conda environment}"
   : "${FLOMART_ROOT:?Set the FloMart checkout directory}"
   : "${FLOMART_SETTINGS:?Set the FloMart settings JSON}"
   : "${FORECAST_ARCHIVE:?Set the discharge archive root}"
   : "${TRANSFER_SCRIPT:?Set the dataset-transfer entry point}"
   : "${TRANSFER_SETTINGS:?Set the dataset-transfer settings JSON}"
   runner_script="$FLOMART_ROOT/app_flomart_main/app_flomart_main.py"

   # Activate the runtime environment
   source "$CONDA_ROOT/bin/activate" "$FLOMART_ENV"
   export PYTHONPATH="$FLOMART_ROOT${PYTHONPATH:+:$PYTHONPATH}"
   cd "$FLOMART_ROOT"

   printf '==> START %s\n' "$script_name"

   # Find the latest available UTC cycle for today
   cycle_day=$(date -u +%Y/%m/%d)
   cycle_day_path="$FORECAST_ARCHIVE/$cycle_day"
   time_run=''
   for hour in {23..00}; do
       if [[ -d "$cycle_day_path/$hour" ]]; then
           time_run="${cycle_day//\//-} $hour:00"
           break
       fi
   done

   if [[ -z "$time_run" ]]; then
       printf 'No UTC cycle directory found in %s\n' "$cycle_day_path" >&2
       exit 1
   fi

   # Compute flood scenarios
   printf '==> Compute flood scenarios for %s UTC\n' "$time_run"
   python "$runner_script" -settings_file "$FLOMART_SETTINGS" -time "$time_run"

   # Transfer the results for the same cycle
   printf '==> Transfer flood scenarios for %s UTC\n' "$time_run"
   python "$TRANSFER_SCRIPT" -settings_file "$TRANSFER_SETTINGS" -time "$time_run"

   printf '==> END %s\n' "$script_name"

In this example, the presence of an hour directory signals that the
discharge inputs are ready. If your producer creates directories before
the files are complete, trigger the launcher after the upstream job
succeeds or adapt the cycle check to its completion marker. Use the same
cycle naming conventions in the discharge settings and the transfer
settings. See :doc:`/examples/metauro` for the worked flood-scenario case
and :doc:`/application/index` for the model outputs.
