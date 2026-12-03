Getting started
===============

Start with :doc:`geo-workflow` when you need to prepare water-depth maps,
then use :doc:`assignment-areas` to build the static geography. For a
domain that already has these inputs, go to :doc:`flood-scenarios`.

Set up the repository
---------------------

Run these commands from a terminal on Linux.

.. code-block:: bash

   git clone https://github.com/c-hydro/flomart.git
   cd flomart

Create the environment for the stage you plan to run. The paths in the
table are relative to the repository root.

.. list-table::
   :header-rows: 1
   :widths: 23 43 34

   * - Workflow
     - Setup script
     - Default prefix
   * - Geo
     - ``./setup_conda_flomart_geo.sh``
     - ``../.conda/flomart-geo``
   * - Assignment Areas
     - ``./setup_conda_flomart_assignement_areas.sh``
     - ``.conda/flomart-aa``
   * - Execution
     - ``./setup_conda_flomart_model.sh``
     - ``../.conda/flomart-model``

Provide the source data
-----------------------

The Metauro examples expect a sibling ``flomart-ws`` directory containing
the original depth GeoTIFFs. Edit the configuration paths to use your own
data. Relative paths in JSON resolve from the configuration file's
directory. Set the catchment ``domain``, filenames, tile order, and return
periods before following the :doc:`geo-workflow`.
