Metauro
*******

Prepare the Valle, Centro, and Monte hydraulic tiles in that order.
Use Q500 for the waterways extent. For an initial check, add Q0 and
Q2 to both the gaps and tiles settings.

.. code-block:: bash

   app_flomart_geo/waterways/app_flomart_waterways_exec.sh --time 500 --bbox-only
   app_flomart_geo/waterways/app_flomart_waterways_exec.sh --time 500
   app_flomart_geo/hazard_gaps/app_flomart_gaps_exec.sh --time 0 2
   app_flomart_geo/hazard_tiles/app_flomart_tiles_exec.sh --time 0 2

Then prepare every nominal mosaic listed in the abacus configuration
and run the abacus. Read the Q0 correction count in the log.

.. code-block:: bash

   app_flomart_geo/hazard_abacus/app_flomart_abacus_exec.sh

Build and inspect the static geography
--------------------------------------

Use the Metauro command in :doc:`../assignment-areas`. The merged Q500
layer defines the reference grid and HAND extends FoceMetauro. Registry
sections, two manual sections, and the automatic Calcinelli Laghi point
provide nine control sections.

.. figure:: ../images/metauro-crop.png
   :alt: Continuum crop around the Metauro sections

   Confirm the Continuum crop before delineating areas.

.. figure:: ../images/metauro-delineation.png
   :alt: Metauro contributing areas on the source grid

   Review the upstream catchments before the outlet adjustment.

.. figure:: ../images/metauro-outlet-overrides.png
   :alt: Metauro grid before and after the outlet adjustment

   Inspect the outlet adjustment near FoceMetauro.

.. figure:: ../images/metauro-hydraulic-grid.png
   :alt: Metauro labels projected onto the Q500 hydraulic extent

   Check coverage on the hydraulic grid.

Prepare the run configuration
-----------------------------

Generate the Metauro hydraulic JSON with :doc:`../section-info`. The
ECMWF0100 and ICON2I configurations use simulated discharge,
maximum-period analysis, and weighted tiles. Verify the return-period
calibration before selecting ``method_regional`` or switching to
``method_q_t`` with validated section curves. Both MAIN examples
currently request Q0 through Q20.

The checked ECMWF0100 cycle has six of the nine required hydrographs.
Supply archive series for Villa Furlo, Pian di Rose, and Calcinelli
Laghi for complete coverage. Set the archive path and cycle time
separately for ICON2I.

.. code-block:: bash

   env -u PROJ_LIB -u PROJ_DATA ../.conda/flomart-model/bin/python \
     app_flomart_main/app_flomart_main.py \
     -settings_file app_flomart_main/app_flomart_configuration_nwp_ecmwf0100_realtime_METAURO.json \
     -time "2024-11-27 13:00"

Follow :doc:`../flood-scenarios` to check the run log, map, and section
summary.
