INFO hydraulic section information
==================================

Use hydraulic JSON generation to prepare inputs for MAIN. Use raster
analysis to inspect catchments and channel networks or update the
section registry with diagnostic metrics.

Create the hydraulic JSON
-------------------------

Run Assignment Areas in registry mode and use its selected sections CSV.
The ``mode: "assignment_areas"`` setting tells INFO to follow the
Continuum keypad D8 pointers from each section's zero-based row and
column to the next selected section. It writes the resulting upstream
and downstream references, and keeps the selected label and drainage
area for each section.

.. code-block:: bash

   env -u PROJ_LIB -u PROJ_DATA ../.conda/flomart-geo/bin/python \
     app_flomart_info/app_flomart_info_main.py \
     -settings_file app_flomart_info/app_flomart_info_assignment_metauro_example.json

The example uses ``sections_Metauro.csv`` and writes
``info_Metauro.json`` beside ``info_Metauro.mat``. Add ``--overwrite``
to replace an existing JSON. For observations, map section descriptions
to the archive's observation names in ``observed_sections``.

Check that each ``id_area`` matches a label in the MAT and that each
link points to a listed description. For Metauro,
``Metauro_FoceMetauro`` is the terminal outlet. The three locally named
sections are ``Metauro_FlomartVillaFurlo``, ``Metauro_FlomartPianDiRose``,
and ``Metauro_FlomartCalcinelliLaghi``. Match these descriptions in the
discharge mappings and curve filenames.

Generate catchment and channel diagnostics
------------------------------------------

The Foglia-style settings supply the terrain and regional rasters, a
section registry, and separate destinations for CSV and GeoTIFFs. Set
``parameters.section_domain`` to process a single basin. The analysis
snaps points to a channel above the configured ``acc_thr`` accumulation
threshold. Review duplicate snapped cells and large changes in drainage
area before using the diagnostics.

.. code-block:: bash

   conda create -p .conda/flomart-info -c conda-forge \
     python=3.11 pandas gdal geopandas pysheds rasterio xarray matplotlib-base
   env -u PROJ_LIB -u PROJ_DATA .conda/flomart-info/bin/python \
     app_flomart_info/app_flomart_info_main.py \
     -settings_file app_flomart_info/app_flomart_info_metauro_example.json

Select ``app_flomart_info_foglia_example.json`` for Foglia. In QGIS,
overlay the section mask with the binary and stream-order rasters, then
compare the snapped cells in the output CSV. Use the hydraulic JSON
procedure above to prepare the MAIN input.

.. figure:: images/info-foglia-metauro.png
   :alt: Catchment masks and channel networks for Foglia3 and Fossombrone

   INFO diagnostic rasters for Foglia3 and Fossombrone.
