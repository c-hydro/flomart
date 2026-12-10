Convert Info
============

The Geo converter exports geographic information from a classic or
v7.3 FloMart MAT file. Use the resulting NetCDF4 file to inspect the
assignment geography in QGIS or other NetCDF tools.

Arguments and settings
----------------------

Use ``--config PATH`` for a different JSON and ``--overwrite`` to replace
an existing NetCDF. The launcher's Python entry point is
``app_flomart_convert_info_mat2nc_main.py``.

Copy the Metauro settings from
``app_flomart_geo/tools/convert_info_mat2nc/`` and set ``domain``, the
input MAT under ``source``, and the output ``.nc``
under ``destination``. Both sections accept ``{domain}`` in
``file_directory`` and ``file_layers``. Relative paths resolve from the
settings file's directory. Set ``parameters.raster_row_order`` to
``north_to_south`` or ``south_to_north`` according to the MAT raster's
stored row order.

The default settings read ``info_Metauro.mat`` in the sibling workspace's
``data_static/opchain_marche/geo_data/info`` directory. To convert the
direct output of :doc:`/areas/index`, set the source directory to
``assignment_areas_data/Metauro`` under the Marche data root.

Algorithm
---------

The converter reads classic MAT files directly and reads the fine raster
in row blocks for v7.3 MAT files. It decodes MATLAB section cells and
derives projected pixel centres from the MAT bounds and EPSG code.
``raster_row_order`` determines the direction of the northing coordinates
while preserving the stored raster values.

Run and inspect
---------------

Use the Geo environment from :doc:`/getting-started`.

.. code-block:: bash

   app_flomart_geo/tools/convert_info_mat2nc/app_flomart_info_exec.sh
   app_flomart_geo/tools/convert_info_mat2nc/app_flomart_info_exec.sh \
     --config app_flomart_geo/tools/convert_info_mat2nc/app_flomart_info_misa.json

Open ``AreeCompetenza`` in QGIS and overlay it with the reference hazard
map. The file retains the fine assignment raster, coarse assignment
maps, and the section names and IDs from the MAT. MAIN uses the
geographic MAT and the hydraulic JSON prepared by
:doc:`/geo/tools/manage_sections`.
