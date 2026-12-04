Misa
====

The Misa configuration uses Q1 as the reference hydraulic grid,
defines six manual control sections, and uses a fixed crop. Two
outlet rectangles extend the downstream area's label.

.. code-block:: bash

   env -u PROJ_LIB -u PROJ_DATA .conda/flomart-aa/bin/python \
     app_flomart_assignment_areas/app_flomart_assignment_areas_main.py \
     --config app_flomart_assignment_areas/configs/misa.json --check-plots

.. figure:: ../images/misa-flomart-inquadramento.jpeg
   :alt: Map showing the Misa case-study area

   Overview of the Misa case-study extent.

.. figure:: ../images/misa-area.jpeg
   :alt: Misa area map used for the case study

   Misa case-study area for locating the control sections.

.. figure:: ../images/misa-crop.png
   :alt: Misa Continuum crop and the six control sections

   Confirm the crop and section locations on the input grid.

.. figure:: ../images/misa-delineation.png
   :alt: Misa area labels before applying the outlet extensions

   Check the traced areas before the two downstream overrides.

.. figure:: ../images/misa-outlet-overrides.png
   :alt: Misa downstream cells added by configured rectangles

   Compare the original labels with the outlet overrides.

.. figure:: ../images/misa-hydraulic-grid.png
   :alt: Misa projected assignment areas on the reference hazard grid

   Inspect the final labels and wet-cell coverage on the target grid.

Use the matching Misa hydraulic JSON and the Q0–Q20 abacus configured
for ECMWF0100. Set the archive paths and scenario destination before
rerunning the archived cycle.

.. code-block:: bash

   env -u PROJ_LIB -u PROJ_DATA ../.conda/flomart-model/bin/python \
     app_flomart_main/app_flomart_main.py \
     -settings_file app_flomart_main/app_flomart_configuration_nwp_ecmwf0100_realtime_MISA.json \
     -time "2024-11-27 13:00"

.. figure:: ../images/misa-2024-scenario.png
   :alt: Water-depth map from the archived Misa forecast cycle

   Archived Misa depth raster for 27 November 2024 at 13:00.
