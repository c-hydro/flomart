Flood scenarios
===============

Prepare hydraulic inputs
------------------------

The MATLAB preprocessing application in ``app_flomart_preprocessing/``
prepares domain-specific geographic and hydraulic data. Configure the
case study, gridded geographic inputs, hazard maps, and output location in
``app_flomart_preprocessing.m``. Its domain information output can be
used by the flood scenario model.

Run the flood scenario model
----------------------------

Choose a configuration example in ``app_flomart_main/`` for observed,
modelled, or mixed discharge. Set the domain inputs, discharge sources,
and output paths in a copy of the JSON. With the model's Python
environment active, launch the application with the scenario time.

.. code-block:: bash

   python app_flomart_main/app_flomart_main.py \
     -settings_file /path/to/configuration.json -time "YYYY-MM-DD HH:MM"

The flood scenario model has its own environment setup script,
``setup_flomart_system_conda_python.sh``.

`FloMart manual (PDF) <https://github.com/c-hydro/flomart/blob/geo/0.1.0/docs/Flomart_Manual_20221130.pdf>`_
