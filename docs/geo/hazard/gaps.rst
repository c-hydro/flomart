Gaps
====

Arguments and settings
----------------------

Point the gaps configuration at the local waterways JSON. List layers
from downstream to upstream. A key such as ``1_2`` identifies the gap
between downstream layer 1 and upstream layer 2. For each enabled gap,
set the two bank limits at each end, the maximum reach, and any manual
reference coordinates in longitude and latitude.

Use ``--config PATH`` for a different settings file, ``--time T [T ...]``
to select from ``source.times``, and ``--overwrite`` to replace existing
products. Set the raster resolution and optional belt, edge bridging,
and bounded hole-filling controls under ``parameters``.

Algorithm
---------

For each neighbouring tile pair, the app uses the source coverage and
the waterway crossing to pick a downstream and an upstream anchor.
It searches for valid bank cells within the configured limits and uses
the resulting geometry to label cells eligible for filling.

Run and inspect
---------------

.. code-block:: bash

   app_flomart_geo/hazard_gaps/app_flomart_gaps_exec.sh --time 0 2

The Metauro configuration can accept ``"times": [0, 2]``. Supply all
three input tiles for both periods. Q0 is the baseline layer and can
have positive depths. Gaps uses the available tile depths and coverage
to locate boundaries. The abacus checks the baseline depths later.

The app writes a labelled fill-zone GeoTIFF, a river network GeoTIFF, a
manifest and a reference-point GeoJSON for each period. In QGIS, overlay
them on the source tiles. The boundary belt extends the search at
tile edges. If enabled, ``fill_inside_mask`` closes enclosed blanks
within the configured row and column limits.

.. figure:: /images/metauro-gap-belt-and-holes.png
   :alt: Metauro gap zones and the cells added near the boundaries

   Metauro gap mask with the boundary belt and enclosed blanks.

If a point falls too far into valid coverage, move it toward the tile
edge along the river. Reduce a single bank limit if the point is
correctly placed and its selected bank pixel is still too far away.

.. figure:: /images/metauro-downstream-anchor.png
   :alt: Metauro downstream reference and adjacent hydraulic tile

   Inspect the downstream reference and bank pixels before rebuilding the mask.

For Metauro Q2, a 70 m downstream right-bank search in gap ``1_2``
moved the selected pixel nearer the river crossing. Rebuild the masks
after changes and continue with :doc:`/geo/hazard/tiles`.
See :ref:`metauro-tile-joins` for the resulting fill zones at both joins.
