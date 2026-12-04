MAIN flood scenario execution
=============================

Use the aligned depth maps from :doc:`geo-abacus`, the static MAT from
:doc:`assignment-areas`, and the matching JSON from :doc:`section-info`.
Legacy MATLAB preprocessing is archived under
``old/app_flomart_preprocessing/``.

Configure the run
-----------------

1. Set the domain and scenario options under ``algorithm``. Select
   observed, simulated, or mixed discharge, peak-based ``max_period``
   or time-series ``all_period`` analysis, and ``rounded`` or
   ``weighted`` layers.
2. Point ``data.static.source.geo_data.generic`` to the MAT and
   ``geo_data.hydraulic`` to the hydraulic JSON. Set
   ``data.static.source.hazard_data`` to the abacus directory and
   filename template. Provide the full range from configured
   ``tr_min`` to ``tr_max``.
3. Configure the discharge files under ``data.dynamic.source``.
   Match the file path, time tags, parsing format, and timestamps to
   the archive. Continuum hydrograph JSON uses ``time_period`` and
   ``time_series_discharge_simulated`` for modelled discharge.
   Check the observation field mappings when using observations.
4. Choose ``method_regional`` for a validated regional relationship or
   ``method_q_t`` for supplied section curves. Use
   ``Q_<description>.csv`` with the header ``T;Q`` for the latter.
   Store T in years and Q in cubic metres per second. Validate each
   curve against its intended section and return-period range.
5. Set the destination paths to a new run directory. Review cache
   cleaning flags when source grids, abacus, or section definitions
   change. Check the analysis window, frequency, and rounding.

Run one cycle
-------------

.. code-block:: bash

   ./setup_conda_flomart_model.sh
   env -u PROJ_LIB -u PROJ_DATA ../.conda/flomart-model/bin/python \
     app_flomart_main/app_flomart_main.py \
     -settings_file /path/to/scenario.json -time "YYYY-MM-DD HH:MM"

Replace the settings path and cycle time for your case. Historical
hydrograph examples use UTC. Check that the selected timestamps resolve
to the intended input files. See :doc:`examples` for domain commands.

Inspect the result
------------------

Open the scenario depth GeoTIFF with the assignment areas and a
basemap. Check the summary JSON for simulated discharge, occurrence
time, and assigned return periods at the sections of interest. Review
the time-series JSON when diagnosing a missing or unexpected peak.
Look for missing hydrographs, section-description mismatches,
unavailable abacus periods, or grid alignment problems in the log.
