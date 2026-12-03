Release notes
=============

0.2.0
-----

* Organised the guide around Geo, Assignment Areas, and Execution.
* Documented Assignment Areas 0.1.0, including Flood-PROOFS section
  selection, manual points, drainage-area candidates, configurable
  outlet extensions, and the optional updated registry CSV.
* Documented preservation of the supplied nominal depth maps and the
  legacy virtual-lake interpolation for intermediate periods.
* Added Conda setup instructions for all three stages and documented
  how to connect their outputs to the flood scenario model.

0.1.0
-----

First Sphinx guide for the Geo applications, Metauro examples, and flood
scenario modelling.

Build the documentation
-----------------------

From the repository root, install the documentation requirements in a
Python 3.11 environment and build the HTML site.

.. code-block:: bash

   python -m pip install -r docs/requirements.txt
   python -m sphinx -W --keep-going -b html docs docs/_build/html

Read the Docs builds the HTML guide using ``.readthedocs.yaml`` and
``docs/requirements.txt``. The Geo, Assignment Areas, and Execution
Conda specifications are used when running the applications.
