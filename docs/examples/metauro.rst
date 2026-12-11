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

.. _metauro-tile-joins:

Inspect the hydraulic tile joins
--------------------------------

For each join, compare the fill zone and river line with the resulting
water-depth mosaic. Check that the patch follows the channel and stays
within the intended join. [#metauro-basemap]_

Valle–Centro
~~~~~~~~~~~~

.. container:: metauro-figure-pair

   .. figure:: /images/metauro-valle-centro-gap-filling.png
      :alt: Orange fill zone and blue river line at the Valle–Centro tile join

      The orange mask marks the cells eligible for filling at the join.

   .. figure:: /images/metauro-valle-centro-mosaic.png
      :alt: Grayscale water-depth mosaic across the Valle–Centro tile join

      Detail of the resulting water-depth mosaic across the same join.

Centro–Monte
~~~~~~~~~~~~

.. container:: metauro-figure-pair

   .. figure:: /images/metauro-centro-monte-gap-filling.png
      :alt: Green fill zone and blue river line at the Centro–Monte tile join

      The green mask follows the river crossing between the two tiles.

   .. figure:: /images/metauro-centro-monte-mosaic.png
      :alt: Grayscale water-depth mosaic across the Centro–Monte tile join

      Detail of the resulting water-depth mosaic across the same join.

.. [#metauro-basemap] Metauro case-study images. Basemap ©
   `OpenStreetMap contributors <https://www.openstreetmap.org/copyright>`_.


Build and inspect the static geography
--------------------------------------

Use the Metauro command in :doc:`/areas/index`. The merged Q500
layer defines the reference grid and HAND extends FoceMetauro. Registry
sections, two manual sections, and the automatic Calcinelli Laghi point
provide nine control sections.

.. figure:: /images/metauro-crop.png
   :alt: Continuum crop around the Metauro sections

   Confirm the Continuum crop before delineating areas.

.. figure:: /images/metauro-delineation.png
   :alt: Metauro contributing areas on the source grid

   Review the upstream catchments before the outlet adjustment.

.. figure:: /images/metauro-outlet-overrides.png
   :alt: Metauro grid before and after the outlet adjustment

   Inspect the outlet adjustment near FoceMetauro.

.. figure:: /images/metauro-hydraulic-grid.png
   :alt: Metauro labels projected onto the Q500 hydraulic extent

   Check coverage on the hydraulic grid.

Export geographic info and extract quantiles
--------------------------------------------

Use :doc:`/geo/tools/convert_info` to export the fine assignment raster and
section metadata to ``info_Metauro.nc``. Use the section CSV and the
Marche regional discharge rasters to extract the Q2 through Q200
quantiles used to calibrate MAIN.

.. code-block:: bash

   app_flomart_geo/tools/convert_info_mat2nc/app_flomart_info_exec.sh
   app_flomart_geo/quantiles/app_flomart_quantiles_exec.sh

The quantile run yields nine rows in ``quantiles_Metauro.csv``. The
Tavernelle dam's selected cell ``(130, 284)`` has NoData. The settings
sample all periods for ``Diga_Tavernelle`` at the upstream channel cell
``(130, 283)``, with approximately 1,248.8 km² of drainage area.
For example, the extract gives 802.0 m³/s at T20 for Tavernelle and
840.6 m³/s at T20 for FoceMetauro. The bundled MAIN CSV contains the
nine curves keyed by their hydraulic JSON descriptions, including
``Tavernelle_Diga`` and ``Metauro_FoceMetauro``.

Configure and run a forecast cycle
----------------------------------

Generate ``info_Metauro.json`` with :doc:`/geo/tools/manage_sections` alongside the
Assignment Areas MAT. Both MAIN examples use simulated discharge,
``max_period`` analysis, weighted depth maps, and the bundled regional
quantile CSV. Supply Q0 through Q20 in the configured abacus directory.
The two forecast settings use separate output and cache directories.

The checked ECMWF0100 cycle has six of the nine required hydrographs.
Supply archive series for Villa Furlo, Pian di Rose, and Calcinelli
Laghi for complete coverage. Set
``data.dynamic.source.discharge_data_simulated.folder_name`` to the
appropriate archive. The examples expect ``../hmc-ws`` beside the
repository and the ``collections`` directory for the selected cycle.
Set the archive path and cycle time separately for ICON2I.

.. code-block:: bash

   ./setup_conda_flomart_model.sh
   env -u PROJ_LIB -u PROJ_DATA ../.conda/flomart-model/bin/python \
     app_flomart_main/app_flomart_main.py \
     -settings_file app_flomart_main/app_flomart_configuration_nwp_ecmwf0100_realtime_METAURO.json \
     -time "2024-11-27 13:00"

For ICON2I, use
``app_flomart_configuration_nwp_icon2i_realtime_METAURO.json`` in the
same directory and pass a cycle available in that archive.

Check the output GeoTIFF, summary JSON, and time-series JSON as
described in :doc:`/application/index`. Compare the assigned return
periods to the available hydrograph peaks and use the section summary
to identify any assignment areas with missing discharge.

See the :doc:`/application/operational` for a deployment template that
selects the latest UTC cycle and hands its outputs to a transfer tool.
