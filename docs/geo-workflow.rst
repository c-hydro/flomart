Geo hazard-map workflow
=======================

Geo prepares the abacus from hydraulic model outputs. When a basin
already has aligned, basin-wide nominal depth maps, go to
:doc:`geo-abacus`. When each return period is split into subdomains,
preview the waterways extent, prepare the gap geometry, and mosaic the
tiles before interpolation.

.. figure:: images/hazard-abacus-concept.jpg
   :alt: A stack of hazard maps along increasing return periods

   An abacus contains water-depth layers for increasing return periods.
   Source: CIMA FloMart user manual (2022), figure 2.2.

.. toctree::
   :maxdepth: 1

   geo-waterways
   geo-gaps
   geo-tiles
   geo-abacus
   geo-quantiles
   geo-info-netcdf

Run the launchers from the repository root after setting up the Geo
environment. Each launcher accepts ``--config PATH``. For waterways,
gaps, and tiles, add the periods you intend to run to the selected JSON's
``source.times`` before using ``--time``. Keep the same source tile
order and names in gaps and tiles. See :doc:`examples/metauro` for a
worked sequence and :doc:`examples/chienti` for the historical
three-subdomain workflow.

After defining control sections with :doc:`assignment-areas`, extract
section discharges from regional grids with :doc:`geo-quantiles`.
Use :doc:`geo-info-netcdf` to inspect the geographic MAT in NetCDF tools.
