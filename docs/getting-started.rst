Getting started
===============

Use the Geo workflow to create a depth mosaic, fill gaps between tiles,
or interpolate intermediate return periods. To run a flood scenario with
existing maps and static inputs, see :doc:`flood-scenarios`.

Install the Geo environment
---------------------------

Run these commands from a terminal on Linux.

.. code-block:: bash

   git clone --branch geo/0.1.0 https://github.com/c-hydro/flomart.git
   cd flomart
   ./setup_conda_flomart_geo.sh

The setup uses ``environment_geo.yml`` and creates the environment at
``../.conda/flomart-geo``, relative to the repository root. Set
``FLOMART_GEO_PREFIX`` for setup and execution to use a different
location. Each Geo launcher checks the environment before running.

Provide the source data
-----------------------

The Metauro examples expect a sibling ``flomart-ws`` directory containing
the original depth GeoTIFFs. Edit the configuration paths to use your own
data. Relative paths in JSON resolve from the configuration file's
directory. Set the catchment ``domain``, filenames, tile order, and return
periods before following the :doc:`geo-workflow`.
