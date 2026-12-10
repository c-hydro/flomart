Roja
****

The Roja case shows the October 2020 event at Ventimiglia. The archived
map displays modelled water depths in metres across both sides of the
lower river.

Prepare the inputs
==================

Use the archived ``info_RojaDomain.mat``, the hydraulic JSON matching
the discharge archive, and the Roja depth abacus with files such as
``Roia_v1_WD_max_T{tr}.tif``. The ARPAL settings point to
``info_Roja_ARPAL.json``. They use ``method_q_t`` with a
``Q_{section_name}.csv`` curve for each hydraulic section, and cap
the abacus selection at the configured 500-year maximum.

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

Archived result
===============

.. figure:: /images/roja-2020-scenario.png
   :alt: FloMart water-depth classes at the Roja mouth and around Ventimiglia
   :align: center
   :width: 100%

   Archived FloMart scenario for the October 2020 Roja event at
   Ventimiglia. Basemap © `OpenStreetMap contributors
   <https://www.openstreetmap.org/copyright>`_.
