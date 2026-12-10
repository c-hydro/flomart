Manage Sections
===============

Use hydraulic JSON generation to prepare inputs for MAIN. Use raster
analysis to inspect catchments and channel networks or update the
section registry with diagnostic metrics.

Arguments and settings
----------------------

* ``-settings_file PATH`` selects which operation to run. The hydraulic
  operation uses ``mode: "assignment_areas"``, ``source.sections``,
  ``source.pointers``, and ``destination.hydraulic_info``. These paths
  resolve from the settings file's directory. Map section descriptions
  to observation archive names in ``observed_sections`` when needed.
* ``--overwrite`` replaces an existing hydraulic JSON.
* For diagnostic settings, set ``data.source``, ``data.destination``,
  ``parameters.section_domain``, and ``parameters.acc_thr``. The
  example paths resolve from the repository root.

Algorithm
---------

Hydraulic JSON generation follows Continuum keypad D8 pointers from
each selected zero-based grid cell to the next control section. It
records the resulting upstream and downstream links, label, and
drainage area. Raster analysis snaps registry points to a channel
above the configured accumulation threshold, then traces upstream
catchments and computes channel diagnostics.

Create the hydraulic JSON
-------------------------

Run :doc:`/areas/index` in registry mode and use its selected sections CSV.

.. code-block:: bash

   env -u PROJ_LIB -u PROJ_DATA ../.conda/flomart-geo/bin/python \
     app_flomart_geo/tools/manage_sections/app_flomart_manage_sections_main.py \
     -settings_file app_flomart_geo/tools/manage_sections/app_flomart_info_assignment_metauro_example.json

The example uses ``sections_Metauro.csv`` and writes
``info_Metauro.json`` beside ``info_Metauro.mat``.

Check that each ``id_area`` matches a label in the MAT and that each
link points to a listed description. For Metauro,
``Metauro_FoceMetauro`` is the terminal outlet. The three locally named
sections are ``Metauro_FlomartVillaFurlo``, ``Metauro_FlomartPianDiRose``,
and ``Metauro_FlomartCalcinelliLaghi``. Match these descriptions in the
discharge mappings and curve filenames.

Generate catchment and channel diagnostics
------------------------------------------

The diagnostic settings supply the terrain and regional rasters, a
section registry, and separate destinations for CSV and GeoTIFFs.
Review duplicate snapped cells and large changes in drainage area
before using the diagnostics.

.. code-block:: bash

   conda create -p .conda/flomart-tools -c conda-forge \
     python=3.11 pandas gdal geopandas pysheds rasterio xarray matplotlib-base
   env -u PROJ_LIB -u PROJ_DATA .conda/flomart-tools/bin/python \
     app_flomart_geo/tools/manage_sections/app_flomart_manage_sections_main.py \
     -settings_file app_flomart_geo/tools/manage_sections/app_flomart_info_metauro_example.json

Select ``app_flomart_info_foglia_example.json`` for Foglia. In QGIS,
overlay the section mask with the binary and stream-order rasters, then
compare the snapped cells in the output CSV. Use the hydraulic JSON
procedure above to prepare the MAIN input.

.. figure:: /images/info-foglia-metauro.png
   :alt: Catchment masks and channel networks for Foglia3 and Fossombrone

   INFO diagnostic rasters for Foglia3 and Fossombrone.
