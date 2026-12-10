Entella
*******

This case follows the Entella from Carasco and Panesi to the river
mouth between Chiavari and Lavagna. It describes the static inputs,
discharge configurations, and an archived November 2014 flood map.

Prepare the static inputs
=========================

Use the Liguria Continuum rasters and the Entella hydraulic reference
depth raster with the configuration
``app_flomart_assignment_areas/configs/entella.json``. The template also
requires ``Data_LiguriaDomain.mat``. Review the ``geo``, ``source``,
and ``destination`` paths before running.

.. code-block:: bash

   env -u PROJ_LIB -u PROJ_DATA .conda/flomart-aa/bin/python \
     app_flomart_assignment_areas/app_flomart_assignment_areas_main.py \
     --config app_flomart_assignment_areas/configs/entella.json --check-plots

For MAIN, pair the geographic MAT with the hydraulic JSON for those
same sections, and point the hazard settings at the aligned Entella
abacus. The Liguria regional discharge relationship requires positive
section Qindex values. See :doc:`/application/index` for current MAIN
settings and output paths.

Choose a discharge source
=========================

The archived MAIN settings in ``app_flomart_main/`` document two
source layouts. Use them to configure the corresponding blocks of a
current MAIN settings file and replace the archive-specific paths.

* ``app_flomart_configuration_deterministic_example_mixed_ascii_entella.json``
  uses modelled and observed ARPAL ASCII discharge with
  ``scenario_type`` set to ``mixed``.
* ``app_flomart_configuration_deterministic_example_observed_matlab_entella.json``
  uses observed MATLAB hydrographs with ``scenario_type`` set to
  ``observed``.

Both use ``all_period`` analysis. Select a cycle with matching
hydrographs and an abacus that covers the configured range. Compare the
time series and section summary with the simulated depths on the
valley floor.

Archived results
================

The scenario output is labelled 12 November 2014 at 10:00. When reviewing
the section summary, check the selected discharge and its timestamp for
each section before comparing modelled depths along the lower valley.

.. figure:: /images/entella-2014-scenario.png
   :alt: Modelled Entella water depths from Carasco to Chiavari and Lavagna
   :align: center

   Archived Entella scenario labelled 12 November 2014 at 10:00.
   Basemap © `OpenStreetMap contributors
   <https://www.openstreetmap.org/copyright>`__.

The original FloMart manual also illustrates the lower valley over
aerial imagery and a street map.

.. figure:: /images/entella-scenario-google-earth.png
   :alt: Entella FloMart inundation overlay on Google Earth imagery
   :align: center

   Entella water-depth overlay on Google Earth. CIMA FloMart user
   manual (2022), figure 1.5a.

.. figure:: /images/entella-scenario-openstreetmap.png
   :alt: Entella flood depths from the inland valley to the coast
   :align: center

   Entella results over OpenStreetMap. CIMA FloMart user manual (2022),
   figure 1.5b. Basemap © `OpenStreetMap contributors
   <https://www.openstreetmap.org/copyright>`__.
