Chienti
*******

The original Chienti hydraulic study covered three subdomains. For a
new mosaic, follow :doc:`../geo-workflow` with Chienti tile paths and
the basin's downstream-to-upstream order. If the merged abacus already
exists, inspect the Q1 and Q500 layers and use it directly.

.. figure:: ../images/chienti-q1-q500.jpg
   :alt: Chienti water-depth grids at Q1 and Q500

   Low and high return-period inputs for Chienti. CIMA FloMart user
   manual (2022), figure 5.11.

Delineate the assignment areas using the eleven configured sections.

.. code-block:: bash

   env -u PROJ_LIB -u PROJ_DATA .conda/flomart-aa/bin/python \
     app_flomart_assignment_areas/app_flomart_assignment_areas_main.py \
     --config app_flomart_assignment_areas/configs/chienti.json --check-plots

.. figure:: ../images/chienti-assignment-areas.jpg
   :alt: Labelled Chienti control sections and their contributing areas

   Chienti assignment areas by section. CIMA FloMart user manual
   (2022), figure 5.9.

.. figure:: ../images/chienti-assignment-overlay.jpg
   :alt: Projected Chienti assignment labels shown over the valley

   Chienti labels after projection. CIMA FloMart user manual
   (2022), figure 5.10.

Match the hydraulic JSON to the selected MAT. The historical example
used simulated hydrographs at Polverina, Chienti1, and FoceChienti
among its input series. Configure the archive paths to replay a
November 2013 cycle.

.. code-block:: bash

   env -u PROJ_LIB -u PROJ_DATA ../.conda/flomart-model/bin/python \
     app_flomart_main/app_flomart_main.py \
     -settings_file app_flomart_main/app_flomart_configuration_deterministic_example_simulated_chienti.json \
     -time "2013-11-11 05:00"

.. figure:: ../images/chienti-polverina-hydrograph.jpg
   :alt: Simulated Polverina hydrograph for the November 2013 event

   Upstream discharge forcing for the 11 November cycle. CIMA FloMart
   user manual (2022), figure 5.14a.

.. figure:: ../images/chienti-2013-scenario.jpg
   :alt: Chienti map for the first archived November 2013 cycle

   First archived Chienti scenario. CIMA FloMart user manual
   (2022), figure 5.15.

.. figure:: ../images/chienti-2013-scenario-next-cycle.jpg
   :alt: Chienti map for the next archived November 2013 cycle

   Next Chienti simulation cycle. CIMA FloMart user manual
   (2022), figure 5.16.
