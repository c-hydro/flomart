Execution
=========

Prepare hydraulic inputs
------------------------

Use the hazard abacus from :doc:`geo-workflow` and the static geography
and Q0 raster from :doc:`assignment-areas`. The MATLAB preprocessing
application in ``app_flomart_preprocessing/`` can also prepare
domain-specific geography for the legacy workflow.

Run the flood scenario model
----------------------------

Choose an observed, modelled, or mixed discharge example in
``app_flomart_main/``. Set the following in a copy of the JSON.

* Point ``data.static.source.geo_data.generic`` at ``info_<domain>.mat``.
* Point ``data.static.source.geo_data.hydraulic`` at the matching hydraulic
  section JSON.
* Set ``data.static.source.hazard_data`` to the abacus directory and
  filename template. Place the matching Q0 GeoTIFF alongside the maps.
* Configure the discharge inputs under ``data.dynamic.source`` and the
  scenario outputs under ``data.dynamic.destination``.

.. code-block:: bash

   ./setup_conda_flomart_model.sh
   env -u PROJ_LIB -u PROJ_DATA ../.conda/flomart-model/bin/python \
     app_flomart_main/app_flomart_main.py \
     -settings_file /path/to/configuration.json -time "YYYY-MM-DD HH:MM"

Set ``FLOMART_MODEL_PREFIX`` to install at another path and use the Python
executable from that prefix.

`FloMart manual (PDF) <https://github.com/c-hydro/flomart/blob/geo/0.1.0/docs/Flomart_Manual_20221130.pdf>`_
