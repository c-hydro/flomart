Geo hazard-map workflow
=======================

Run the launchers from the repository root. Each launcher accepts
``--config PATH`` for a custom JSON. For waterways, gaps, and tiles,
include the chosen return period in ``source.times`` before passing it
with ``--time``. The main commands below use Q500.

Get the waterways
-----------------

The waterways app queries OpenStreetMap through Overpass for the combined
extent of the source rasters. Preview the bounding box before downloading.

.. code-block:: bash

   app_flomart_geo/waterways/app_flomart_waterways_exec.sh --time 500 --bbox-only
   app_flomart_geo/waterways/app_flomart_waterways_exec.sh --time 500

Prepare gap geometry
--------------------

Point the gaps configuration at the waterways JSON. List tiles in
downstream-to-upstream order and set bank limits for the adjacent pairs
you want to fill. The app writes a labeled gap mask, a river network
raster, the reference points, and a geometry manifest.

.. code-block:: bash

   app_flomart_geo/hazard_gaps/app_flomart_gaps_exec.sh --time 500

The belt extends the mask onto the edges of the original tiles. Enable
``fill_inside_mask`` to close enclosed blanks that fit within both
``fill_pixels_rows`` and ``fill_pixels_cols``.

.. figure:: ../app_flomart_geo/images/metauro-gap-belt-and-holes.png
   :alt: Metauro gap mask showing the boundary belt and enclosed blanks

   Metauro gap mask with the boundary belt and enclosed blanks.

Mosaic the depth tiles
----------------------

Point the tiles configuration at the gap mask and manifest from the
same run. Choose ``linear``, ``values_from_upstream``,
``values_from_downstream``, or ``filling_by_value`` in the tiles JSON.
The constant method defaults to zero metres. Valid source depths take
precedence, including within the belt. The ``filled_area`` raster marks
the cells that gained a depth.

.. code-block:: bash

   app_flomart_geo/hazard_tiles/app_flomart_tiles_exec.sh --time 500

For a source-only mosaic, omit ``auxiliary`` from the tiles configuration
and run tiles directly. The first valid source depth in ``source.order``
takes precedence where tiles overlap.

Correct a downstream fill
~~~~~~~~~~~~~~~~~~~~~~~~~

Overlay the original depth tiles, the reference GeoJSON, and the
``filled_area`` raster. If a river reference lies too far into valid
coverage, move it to where the river enters the tile's valid-depth area.
If the reference is near the edge but a selected bank pixel is too far
downstream, reduce the search limit for that bank.

.. figure:: ../app_flomart_geo/images/metauro-downstream-anchor.png
   :alt: A downstream anchor falls inside the Metauro depth tile

   Downstream anchor placement in the Metauro example.

For Metauro Q2, set ``downstream_right_bank_m`` to ``70`` in gap
``1_2`` and keep the left bank at ``100`` m. This moved the selected
right-bank pixel from about 85 m to 12 m downstream of the reference in
the Q2 check. Regenerate gaps, rerun tiles, and inspect
``Metauro_Q2_filled_area.tif``.

.. code-block:: bash

   app_flomart_geo/hazard_gaps/app_flomart_gaps_exec.sh --time 2 --overwrite
   app_flomart_geo/hazard_tiles/app_flomart_tiles_exec.sh --time 2 --overwrite

Interpolate the hazard abacus
-----------------------------

Supply aligned nominal depth maps and list their increasing return
periods in ``source.times``. Set ``parameters.times.start``, ``end``,
and ``step`` for the export range. The Metauro configuration uses the
merged nominal maps and exports Q5 through Q20. At the requested nominal
periods, it preserves the source depths and masks. At intermediate
periods, it uses the legacy MATLAB virtual-lake method.

.. code-block:: bash

   app_flomart_geo/hazard_abacus/app_flomart_abacus_exec.sh
   app_flomart_geo/hazard_abacus/app_flomart_abacus_exec.sh --stage-matlab
   app_flomart_geo/hazard_abacus/app_flomart_abacus_exec.sh compare --run-matlab

The last two commands stage and run the MATLAB comparison for the
intermediate periods. Running MATLAB locally requires the Mapping Toolbox.
Use :doc:`assignment-areas` to prepare the static geography and the Q0
raster for execution.

`Geo configuration examples <https://github.com/c-hydro/flomart/tree/main/app_flomart_geo>`_

`OpenStreetMap attribution <https://www.openstreetmap.org/copyright>`_
