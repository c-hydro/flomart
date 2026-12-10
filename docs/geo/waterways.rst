Waterways
=========

Download the OpenStreetMap waterway lines consumed by
:doc:`/geo/hazard/gaps`.

Arguments and settings
----------------------

* ``--config PATH`` selects the JSON. Set ``domain``,
  ``source.file_directory``, ``source.file_layers``, ``source.order``,
  ``source.times``, and ``destination`` for the tile set.
* ``--time T [T ...]`` limits the rasters that contribute to the extent.
  Without it the app uses all periods in ``source.times``.
* ``--bbox-only`` prints the bounds and Overpass query. ``--output PATH``
  overrides the destination and ``--overwrite`` replaces an existing extract.
* ``parameters`` controls grid resolution, buffer size, and request
  timeout. ``geo.endpoints`` lists the Overpass endpoints.

Algorithm
---------

The app combines the coverage of the selected rasters on the target
grid, expands it by the configured buffer, and converts the bounds to
longitude and latitude. It queries Overpass for waterway geometries
within that area and validates the response before saving it.

Run and inspect
---------------

Preview the bounding box first. In the Metauro example Q500 supplies the
extent. The same extract can serve another period when its extent covers
the relevant reaches and gaps.

.. code-block:: bash

   app_flomart_geo/waterways/app_flomart_waterways_exec.sh --time 500 --bbox-only
   app_flomart_geo/waterways/app_flomart_waterways_exec.sh --time 500

Check that the coordinates fall in the intended basin and inspect
whether the river branches cross the boundaries you plan to repair.

`OpenStreetMap attribution <https://www.openstreetmap.org/copyright>`_
