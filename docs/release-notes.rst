Release notes
=============

0.1.0
-----

First Sphinx documentation release. It covers the four Geo applications,
the Metauro examples, and how the Geo workflow relates to hydraulic
preprocessing and the flood scenario model.

Build the documentation
-----------------------

From the repository root, install the documentation requirements in a
Python 3.11 environment and build the HTML site.

.. code-block:: bash

   python -m pip install -r docs/requirements.txt
   python -m sphinx -W --keep-going -b html docs docs/_build/html

Read the Docs uses ``.readthedocs.yaml`` from the repository root.
The ``docs`` branch contains this documentation release.
