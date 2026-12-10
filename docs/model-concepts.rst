How FloMart builds a scenario
=============================

A two-dimensional hydraulic model supplies water depths for a set of
reference discharges. Each modelled discharge corresponds to a return
period for a control section. Flood-PROOFS or another hydrological source
supplies the discharge series for those same sections. FloMart selects
and combines precomputed depth maps, so the operational run does not
rerun the hydraulic solver for each forecast cycle.

.. figure:: /images/hydraulic-modelling.jpg
   :alt: Workflow from a hydraulic model to nominal water-depth maps

   Preparing nominal hazard maps with a two-dimensional hydraulic model.
   Source: CIMA FloMart user manual (2022), figure 2.1.

The static inputs
-----------------

* **Hazard abacus.** A stack of aligned GeoTIFFs, one per return period.
  Geo can merge hydraulic subdomain tiles and interpolate intermediate
  periods. The Q0 raster supplies the baseline at the low end.
* **Assignment areas.** Each cell on the hydraulic grid has a numeric
  assignment to a control section. Assignment Areas delineates the
  catchments on the Continuum grid, resolves nested areas, and writes the
  projected assignments and section metadata in ``info_<domain>.mat``.
* **Hydraulic section graph.** The matching ``info_<domain>.json`` ties
  each area ID to a section description and, where available, a gauging
  station and upstream or downstream sections.
* **Discharge-to-return-period relationship.** Supply a validated
  section curve or the inputs for the selected regional method. The
  rainfall or forecast cycle belongs to the dynamic inputs.

From a hydrograph to a map
--------------------------

MAIN reads the selected discharge series for each section, aligns it to
the analysis window, and converts the discharge to a return period. In
a maximum-period scenario there is one peak-based selection per
section. In an all-period scenario a sequence of selections follows the
analysis time grid. Rounding selects an abacus layer. Weighting combines
the depths from the neighbouring layers. The assignment-area labels
determine which section's result supplies each hydraulic pixel.

A section can peak at a different time from its neighbours. Use the
summary JSON to inspect the discharge and selected periods by section,
and the time-series JSON when the sequence of values matters. The
return-period relationship and forecast inputs remain case-specific.

See :doc:`/application/index` for operating settings and :doc:`/examples`
for the annotated case studies. The historical workflow and figures in
this guide are adapted from the 2022 CIMA FloMart manual by Matteo
Darienzo, Fabio Delogu, Simone Gabellani, Rocco Masi, Francesco
Silvestro, Lorenzo Campo, Flavio Pignone, Giacomo Fagugli, and Andrea
Libertino.
