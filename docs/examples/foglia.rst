Foglia
======

Foglia is the original worked example for the sequence from nominal
hazard rasters to a flood scenario. The historical case used the
November 2013 event, with discharge series at Bronzo, Montecchio,
and the river mouth near Pesaro.

.. figure:: ../images/foglia-q500.jpg
   :alt: Foglia Q500 hydraulic reference raster shown over a basemap

   Foglia Q500 nominal layer. CIMA FloMart user manual (2022), figure 2.3.

Build the static geography with the manual section configuration
below. When using the regional registry instead, review the exported
inventory and regenerate the companion hydraulic JSON to match it.
The historical MAT and newer INFO diagnostics can use different
section inventories.

.. code-block:: bash

   env -u PROJ_LIB -u PROJ_DATA .conda/flomart-aa/bin/python \
     app_flomart_assignment_areas/app_flomart_assignment_areas_main.py \
     --config app_flomart_assignment_areas/configs/foglia.json --check-plots

.. figure:: ../images/foglia-assignment-areas.jpg
   :alt: Original Foglia control sections and assignment areas

   Original Foglia assignment areas. CIMA FloMart user manual
   (2022), figure 5.1.

.. figure:: ../images/foglia-sections.png
   :alt: Foglia sections selected from the regional registry

   Later Foglia registry run with selected section locations.

.. figure:: ../images/foglia-hydraulic-grid.png
   :alt: Projected Foglia labels and hydraulic reference raster

   Hydraulic-grid coverage check for the Foglia registry run.

To inspect the catchment masks and channel networks separately, use
the Foglia settings in :doc:`../section-info`. Use the hydraulic MAT
and matching JSON for the historical MAIN run.

.. code-block:: bash

   env -u PROJ_LIB -u PROJ_DATA ../.conda/flomart-model/bin/python \
     app_flomart_main/app_flomart_main.py \
     -settings_file app_flomart_main/app_flomart_configuration_deterministic_example_simulated_foglia.json \
     -time "2013-11-10 05:00"

.. figure:: ../images/foglia-bronzo-hydrograph.jpg
   :alt: Forecast discharge series upstream at Bronzo

   Bronzo hydrograph for the 10 November 2013 cycle. CIMA FloMart
   user manual (2022), figure 5.5a.

.. figure:: ../images/foglia-2013-scenario.jpg
   :alt: Historic Foglia flood scenario displayed in MyDewetra

   Archived Foglia scenario displayed in MyDewetra. CIMA FloMart
   user manual (2022), figure 5.7.
