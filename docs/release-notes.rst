Release notes
=============

0.5.1
-----

* Added paired fill-zone and depth-mosaic views for the Valle–Centro
  and Centro–Monte joins in the Metauro case study.
* Linked the Gaps and Tiles guides to the Metauro inspection figures.

0.5.0
-----

* Adopted the CIMA palette from the SHYBOX documentation theme and added
  the institutional CIMA logo to the navigation sidebar.
* Updated the manual home page to feature the FloMart logo within the
  new theme. The expandable workflow and case study navigation is available
  across the manual.

0.4.1
-----

* Changed the navigation to an expandable tree for Geo, Areas, and
  Application. The Geo tree groups Waterways, Hazard, Quantiles, and
  Tools, with settings and algorithm sections for each procedure.
* Updated commands for the separate Convert Info and Manage Sections
  Python entry points and centred the logo on the home page.
* Added illustrated Entella and Roja walkthroughs with the November 2014
  Entella scenario and the October 2020 Storm Alex forecast and
  inundation comparison from the ARPAL–CIMA report.
* Added a generic operational launcher for selecting the latest UTC
  discharge cycle, running FloMart, and transferring the results.

0.4.0
-----

* Documented Geo quantile extraction, including grid alignment,
  NoData fallbacks, and preparation of a MAIN regional calibration CSV.
* Documented geographic MAT-to-NetCDF4 conversion and QGIS inspection
  for Metauro and Misa.
* Expanded MAIN setup, calibration, run commands, and output
  interpretation with a worked Metauro forecast configuration.

0.3.0
-----

* Organised the manual into Geo, Assignment Areas, INFO, and MAIN
  procedures. Geo has separate waterways, gaps, tiles, and abacus pages.
* Added illustrated Chienti, Misa, Foglia, and Metauro walkthroughs from
  archived scenarios, current workflow checkpoints, and the 2022 manual.
* Documented Q0 baseline correction, abacus progress messages, and the
  INFO handoff from the section registry and Assignment Areas to MAIN.
* Updated the repository README and application guides for FloMart 2.3.1.
* Added the FloMart logo, which depicts a discharge hydrograph flowing
  into a map with inundation zones, to the manual home page.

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
* Added the INFO handoff from Assignment Areas and documented the
  Metauro ECMWF0100 and ICON2I execution examples and their inputs.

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
