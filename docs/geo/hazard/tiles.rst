Tiles
=====

Arguments and settings
----------------------

Set the source layer order from downstream to upstream. For a source-only
mosaic, omit ``auxiliary`` and run the tiles launcher directly. To
fill gaps, load the same period's prepared mask and manifest from
:doc:`/geo/hazard/gaps`. The app checks that they match the layers and grid.

Use ``--config PATH``, ``--time T [T ...]``, and ``--overwrite``
to select the configuration, select periods, and replace outputs.
Use ``--method METHOD`` to apply one fill method across every enabled gap.
For alternative mosaics, list multiple ``methods`` in a gap's settings.

Algorithm
---------

The first valid depth in the configured tile order wins in overlaps.
The gap patch applies only to eligible cells without a valid source
depth. ``linear`` interpolates between valid banks.
``values_from_upstream`` and
``values_from_downstream`` extend the respective reference values.
``filling_by_value`` uses a fixed depth, with a default of 0 m.

Run and inspect
---------------

.. code-block:: bash

   app_flomart_geo/hazard_tiles/app_flomart_tiles_exec.sh --time 2

Inspect the merged depth raster and the diagnostic ``filled_area``
raster. The latter marks cells that gained depths. Verify that blank
areas outside the intended river gaps remain unfilled and that the
fill follows the channel. Repeat for the required nominal periods
using the same grid and method, then run :doc:`/geo/hazard/abacus`.

For the Metauro Q0 and Q2 pair, add both to the tiles configuration's
``source.times`` and prepare both gap manifests before running
``--time 0 2``. Use the resulting Q0 mosaic as the abacus baseline.
See :ref:`metauro-tile-joins` for the fill masks and corresponding depth mosaics.
