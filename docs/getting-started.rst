Getting started
===============

Run the commands in this manual from the repository root on Linux.
Keep data and generated maps in a separate workspace. Several examples
assume the data root is a sibling directory named ``flomart-ws``.
Replace personal archive paths in the example JSON files with the paths
for your deployment.

.. code-block:: bash

   git clone https://github.com/c-hydro/flomart.git
   cd flomart

Choose the environment for the procedure
----------------------------------------

.. list-table::
   :header-rows: 1

   * - Procedure
     - Setup command
     - Default prefix
   * - Geo and hydraulic JSON generation
     - ``./setup_conda_flomart_geo.sh``
     - ``../.conda/flomart-geo``
   * - Assignment Areas
     - ``./setup_conda_flomart_assignement_areas.sh``
     - ``.conda/flomart-aa``
   * - MAIN
     - ``./setup_conda_flomart_model.sh``
     - ``../.conda/flomart-model``

Geo launchers resolve settings paths from the selected JSON file.
Assignment Areas and the Manage Sections hydraulic JSON mode also
resolve paths from their configuration file. Run MAIN and the Manage
Sections raster analysis from the repository root when their settings
use working-directory-relative paths. See
:doc:`/geo/tools/manage_sections` for the raster analysis environment.

Follow the files through the workflow
-------------------------------------

1. Use :doc:`/geo/index` with the original depth rasters to generate
   an aligned hazard abacus. An existing aligned abacus can enter the
   workflow at the next step.
2. Run :doc:`/areas/index` with the reference hazard raster,
   Continuum inputs, and control sections. Inspect the assigned areas
   and check that all hydraulic layers align.
3. Generate and review the hydraulic section graph with
   :doc:`/geo/tools/manage_sections`. Use the MAT and JSON from the same
   section selection.
4. If you have precomputed regional discharge maps, use
   :doc:`/geo/quantiles` to prepare section calibration values. Use
   :doc:`/geo/tools/convert_info` when you need the assignment geography in QGIS.
5. Configure :doc:`/application/index` with those products, the calibrated
   discharge-to-period method, and the discharge archive. Start with one
   cycle, then inspect the scenario and section summary.

The repository provides configurations and guides. The depth maps and
forecast archives used by these examples are supplied separately.
