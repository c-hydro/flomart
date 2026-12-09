Geographic info in NetCDF
=========================

The Geo converter exports geographic information from a classic or
v7.3 FloMart MAT file. Use the resulting NetCDF4 file to inspect the
assignment geography in QGIS or other NetCDF tools.

Configure and run
-----------------

Copy ``app_flomart_geo/info/app_flomart_info_metauro.json`` and set
``domain``, the input MAT under ``source``, and the output ``.nc``
under ``destination``. Both sections accept ``{domain}`` in
``file_directory`` and ``file_layers``. Relative paths resolve from the
settings file's directory. Set ``parameters.raster_row_order`` to
``north_to_south`` or ``south_to_north`` according to the MAT raster's
stored row order.

The default settings read ``info_Metauro.mat`` in the sibling workspace's
``data_static/opchain_marche/geo_data/info`` directory. To convert the
direct output of :doc:`assignment-areas`, set the source directory to
``assignment_areas_data/Metauro`` under the Marche data root.

.. code-block:: bash

   app_flomart_geo/info/app_flomart_info_exec.sh
   app_flomart_geo/info/app_flomart_info_exec.sh \
     --config app_flomart_geo/info/app_flomart_info_misa.json

Use the Geo environment from :doc:`getting-started`. Add
``--overwrite`` to replace an existing NetCDF.

Inspect the NetCDF
------------------

Open ``AreeCompetenza`` in QGIS and overlay it with the reference hazard
map. The file retains the fine assignment raster, coarse assignment
maps, and the section names and IDs from the MAT. It adds projected
pixel-centre coordinates from the MAT bounds and EPSG code. Row order
controls the direction of the northing coordinates and preserves the
stored raster values. MAIN uses the original geographic MAT and the
hydraulic JSON prepared by :doc:`section-info`.
