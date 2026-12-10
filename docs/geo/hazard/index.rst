Hazard
======

The hazard apps turn hydraulic model depth rasters into an abacus that
MAIN can query by return period. If each period is split into adjacent
tiles, first get :doc:`/geo/waterways`, prepare the gaps, and mosaic the
tiles. If you already have aligned, basin-wide depth maps, start with
the abacus.

.. toctree::
   :maxdepth: 1

   gaps
   tiles
   abacus

Keep the same order, resolution, and period selection in Gaps and
Tiles. See :doc:`/examples/metauro` for the workflow from raw tiles to
forecasts and :doc:`/examples/chienti` for the archived abacus.

.. figure:: /images/hazard-abacus-concept.jpg
   :alt: A stack of hazard maps along increasing return periods

   Water-depth rasters for increasing return periods. Source: CIMA
   FloMart user manual (2022), figure 2.2.
