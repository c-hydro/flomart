Roja
****

This case follows the lower Roja and Bevera to Ventimiglia during Storm
Alex on 2–3 October 2020. It covers the hazard inputs, the forecast
cycles and the comparison with estimated inundation.

Prepare the inputs
==================

Use the archived ``info_RojaDomain.mat``, the hydraulic JSON matching
the discharge archive, and the Roja depth abacus with files such as
``Roia_v1_WD_max_T{tr}.tif``. The ARPAL settings point to
``info_Roja_ARPAL.json``. They use ``method_q_t`` with a
``Q_{section_name}.csv`` curve for each hydraulic section, and cap
the abacus selection at the configured 500-year maximum.

The 2023 ARPAL–CIMA report describes how DHI depth maps at selected
return periods were expanded to cover each year from 1 to 500. Monotone
Hermite interpolation provided the discharge-to-return-period tables.
Three assignment areas link the depth maps to modelled sections at Roja
Airole, Bevera at Ventimiglia, and Roja at Parco Roya.

.. figure:: /images/roja-assignment-areas.jpg
   :alt: Three assignment areas along the lower Roja and Bevera over the 100-year hazard map
   :align: center

   Assignment areas with the 100-year hazard map in transparency.
   ARPAL–CIMA 2023 report, figure 25. Basemap © `OpenStreetMap
   contributors <https://www.openstreetmap.org/copyright>`__.

Choose a run configuration
==========================

Use the archived settings in ``app_flomart_main/`` to identify the
file templates and source options for your data.

.. list-table::
   :header-rows: 1

   * - Source
     - Settings filename
   * - ARPAL observations
     - ``app_flomart_configuration_deterministic_example_observed_roja.json``
   * - Continuum simulation
     - ``app_flomart_configuration_deterministic_example_simulated_roja_continuum.json``
   * - DRIFT simulation
     - ``app_flomart_configuration_deterministic_example_simulated_roja_drift.json``

Port the source blocks to a current :doc:`MAIN configuration </application/index>`,
set the local archive and output folders, and choose a cycle containing
the event hydrographs. These settings use ``max_period`` analysis. Use
the section summary to confirm the discharge peak and selected return
period before inspecting the mapped depths.

Storm Alex forecast and comparison
==================================

The report uses archived Continuum runs from the NEPTUNE project. Each
forecast map represents the maximum predicted inundation over the nine
hours following its nominal cycle. On 2 October, the 16:00 UTC cycle was
the first shown in the report to indicate inundation near the river mouth.

.. figure:: /images/roja-alex-1600-forecast.jpg
   :alt: Water-depth forecast from the 16:00 UTC cycle showing inundation near the Roja mouth
   :align: center

   Nine-hour forecast from the 16:00 UTC Continuum cycle on 2 October
   2020. ARPAL–CIMA 2023 report, figure 27. Basemap © `OpenStreetMap
   contributors <https://www.openstreetmap.org/copyright>`__.

The report compares the 23:00 near-peak scenario with the estimated
flood extent. The red polygons mark the estimated inundation, which
can be compared visually with the modelled footprint.

.. figure:: /images/roja-alex-2300-comparison.jpg
   :alt: Modelled inundation near the flood peak with estimated flood extents outlined in red
   :align: center

   Near-peak scenario and estimated inundation on 2 October 2020.
   ARPAL–CIMA 2023 report, figure 30. Basemap © `OpenStreetMap
   contributors <https://www.openstreetmap.org/copyright>`__.

.. figure:: /images/roja-2020-scenario.png
   :alt: FloMart water-depth classes at the Roja mouth and around Ventimiglia
   :align: center
   :width: 100%

   Archived FloMart scenario for the October 2020 Roja event at
   Ventimiglia. Basemap © `OpenStreetMap contributors
   <https://www.openstreetmap.org/copyright>`__.

Report source
=============

ARPAL and Fondazione CIMA. *Piano attività 2023, Allegato alla
Relazione Finale, Attività A1, A2, A3, A4*. Section 5.1.3.1,
“Adattamento al bacino del torrente Roia,” pp. 20–25.
