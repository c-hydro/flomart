Areas
=====

Arguments and settings
----------------------

* ``--config PATH`` is required. Set ``geo`` to the Continuum grids,
  ``source.hazard.hazard_time_reference`` to the reference raster, and
  ``source.sections`` to the registry, manual points, or selected
  drainage-area candidates. Choose the grid method and drainage-area
  units in ``parameters``.
* ``--output-dir PATH`` overrides the configured destination.
  ``--overwrite`` replaces existing products and ``--check-plots``
  saves review figures.

Algorithm
---------

The Assignment Areas app delineates upstream catchments from the
Continuum flow-direction grid, resolves overlaps in favour of the
smaller catchment, and assigns the labels to the hydraulic grid. The
reference hazard raster defines the output extent, resolution, and CRS.

Run Metauro
-----------

Metauro uses the merged Q500 map as the reference. The app selects
Flood-PROOFS sections whose registered locations fall within that
map's bounding box and uses their analysis cells to trace upstream.
When an analysis cell has no valid channel,
``source.sections.registry_points.max_snap_m`` sets the maximum search
distance. Add manual points under ``user_points.database_by_info``. The
``database_by_areas`` settings list channel cells within a drainage area
range. Use the candidate CSV's stable IDs in ``selected_ids`` to assign
areas to those points.

.. code-block:: bash

   ./setup_conda_flomart_assignement_areas.sh
   env -u PROJ_LIB -u PROJ_DATA .conda/flomart-aa/bin/python \
     app_flomart_assignment_areas/app_flomart_assignment_areas_main.py \
     --config app_flomart_assignment_areas/configs/metauro.json --check-plots

Set ``FLOMART_AA_PREFIX`` to install the environment elsewhere and run
the application with Python from that prefix. The other domain
configurations retain their original control sections. Select a domain
JSON from ``app_flomart_assignment_areas/configs/`` and adjust its
paths for your workspace.

Extend the outlet with HAND
---------------------------

Metauro enables ``outlet.area_by_hand.enabled`` for FoceMetauro. The extension
uses a terrain model and a configured OSM river reach to measure height
above connected drainage. It adds eligible, previously unassigned wet
cells near the outlet and keeps the existing labels. Set
``outlet.area_by_hand.enabled`` to ``false`` to turn HAND off.
Configured overrides take precedence if both outlet methods are enabled.

Outputs
-------

The application writes ``info_<domain>.mat`` for the scenario model,
``AreeCompetenza_<domain>.mat``, ``prova_area<domain>.tif``, and a
zero-depth Q0 GeoTIFF. Registry mode also writes the selected sections as
CSV and GeoJSON and reports wet-cell coverage as JSON. With
``--check-plots``, the checkpoint figures are saved in the same folder.
The filenames are listed under ``destination.assignment_areas.tags``.
Enable ``destination.registry_points.enabled`` to export the updated
registry CSV.
Use :doc:`/geo/tools/manage_sections` to generate the hydraulic JSON from the selected
sections, then see :doc:`/application/index` for the execution inputs.

Inspect the selected sections
-----------------------------

Open the exported section GeoJSON in QGIS, label the points by
``registry_name``, and use ``point_id`` to identify manual and
automatic points consistently. For a north-origin manual configuration,
row and column indices are one-based. The updated registry and selected
CSV use zero-based analysis indices. Set ``names_by_id`` in the
automatic-selection settings to assign a name and description to a
specific selected cell.

.. figure:: /images/metauro-sections.png
   :alt: Metauro control sections over the reference hydraulic grid

   Metauro section locations and hydraulic coverage.

.. figure:: /images/metauro-outlet-hand.png
   :alt: Terrain and added wet cells at the Metauro mouth

   HAND-based outlet extension at FoceMetauro.

Read the crop, delineation, outlet, and hydraulic-grid checkpoints in
sequence. Check that the selected section IDs map to the expected
areas, that the outlet has an assigned label, and that wet cells in the
reference raster have adequate coverage. Examples for other basins are
in :doc:`/examples`.

For the Metauro Manage Sections and MAIN examples, use
``--output-dir ../flomart-ws/data_static/opchain_marche/assignment_areas_data/Metauro``
when running Assignment Areas. The command-line output directory keeps
the selected CSV, GeoJSON, registry export, MAT, and diagnostics with
the files consumed by the next step.
