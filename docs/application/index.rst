Application
===========

Use the aligned depth maps from :doc:`/geo/hazard/abacus`, the static MAT from
:doc:`/areas/index`, and the matching JSON from :doc:`/geo/tools/manage_sections`.
Legacy MATLAB preprocessing is archived under
``old/app_flomart_preprocessing/``.

Arguments and settings
----------------------

Use ``-settings_file PATH`` to select the JSON and
``-time "YYYY-MM-DD HH:MM"`` to select the run time. The ``time`` block
controls the number and spacing of cycles. The discharge source
settings control the input window.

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
4. Choose the discharge calibration described below and check that
   the configured periods and filename padding match the abacus.
5. Set ``data.static.destination`` and ``data.dynamic.ancillary`` for
   caches and ``data.dynamic.destination`` for published products.
   Set ``log.folder_name`` and ``log.file_name``. Set
   ``algorithm.flags.cleaning_static_data`` to ``true`` for the first
   run after changing the static inputs, sections, or curves.

Algorithm
---------

MAIN reads the discharge series of each section. In ``max_period`` mode
it uses the peak in the analysis window. In ``all_period`` mode it
processes the series by time step. It converts discharge to a return
period, reads the corresponding depths from the abacus, and assigns
the depths to the section's area. ``rounded`` uses a single period and
``weighted`` combines the bounding layers.

.. _main-discharge-calibration:

Calibrate discharge to return period
------------------------------------

Set ``algorithm.ancillary.tr_method`` to ``method_regional`` to use
a regional relationship. Set ``tr_params_mode`` in the same section to
``default`` for the built-in curves or to ``csv`` for
``app_flomart_main/flomart_quantiles.csv``.
Set ``tr_params_file`` to use your own CSV. Relative override paths
resolve from the working directory. Sections missing from the selected
regional source use the regional formula, which requires a positive
Qindex and a valid regional calibration for the basin.

To turn a :doc:`Geo extraction </geo/quantiles>` into a regional CSV,
match each extraction name to the ``description`` of the same section
in the hydraulic JSON. Use those descriptions in the ``section_tag``
column and rename each return-period column to ``q:<period>``. For
example, a subset of the extracted FoceMetauro curve becomes:

.. code-block:: text

   section_tag,q:0,q:2,q:5,q:10
   Metauro_FoceMetauro,0,307.3,489.4,659.5

Use years for periods and m³/s for discharge. Add ``q:0`` only when
you have an appropriate baseline. Empty quantile cells are skipped.
Each matched section needs at least two finite values increasing with
period. MAIN interpolates between the supplied values and uses the
endpoint periods outside that range. The scenario then applies the
configured ``tr_min`` and ``tr_max``.

For ``method_q_t``, configure ``data.static.source.hydro_data.q_t``
with ``file_type: csv`` and a filename template such as
``Q_{section_name}.csv``. MAIN substitutes the hydraulic JSON
description for ``{section_name}``. Each file uses a ``T;Q`` header,
with years and m³/s in the respective columns.

Run one cycle
-------------

.. code-block:: bash

   ./setup_conda_flomart_model.sh
   env -u PROJ_LIB -u PROJ_DATA ../.conda/flomart-model/bin/python \
     app_flomart_main/app_flomart_main.py \
     -settings_file /path/to/scenario.json -time "YYYY-MM-DD HH:MM"

Replace the settings path and cycle time for your case. Historical
hydrograph examples use UTC. Check that the selected timestamps resolve
to the intended input files. See :doc:`/examples` for domain commands.
The ``time`` block controls the run cycles. The discharge source's
``time_period``, ``time_frequency``, and ``time_rounding`` control the
hydrograph selection and can differ between forecast and observations.

Operational example
-------------------

.. toctree::
   :maxdepth: 1

   operational

Inspect the result
------------------

The destination settings select each product with ``save_status``.
The Metauro examples write the following cycle-stamped outputs:

* ``scenario-<domain>_<timestamp>.tiff`` contains scenario water depth
  in metres. Open it with the assignment areas and check spatial
  coverage against the selected sections.
* ``summary-<domain>_<timestamp>.json`` reports the section discharges,
  occurrence times, and return periods used to produce the map.
* ``timeseries-<domain>_<timestamp>.json`` contains section series for
  tracing missing or unexpected peaks.

Each Metauro configuration writes under
``data_dynamic/opchain_marche/destination/metauro/<forcing>/`` in the
data workspace, with dated folders inside ``map`` and ``time_series``.
Use the log to check for missing hydrographs, mismatched section
descriptions, missing abacus layers, and grid alignment errors. A
scenario can have gaps where section discharge is unavailable.
