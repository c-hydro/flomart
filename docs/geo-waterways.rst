Geo 1. Get waterways
====================

The waterways app queries OpenStreetMap through Overpass for the combined
extent of the source rasters. The input JSON specifies the domain,
directory and layer templates, order, and return periods. The configured
destination is the waterways JSON consumed by :doc:`geo-gaps`.

Preview the bounding box first. In the Metauro example Q500 supplies the
extent. The same extract can serve another period when its extent covers
the relevant reaches and gaps.

.. code-block:: bash

   app_flomart_geo/waterways/app_flomart_waterways_exec.sh --time 500 --bbox-only
   app_flomart_geo/waterways/app_flomart_waterways_exec.sh --time 500

Use ``--overwrite`` only when replacing an existing extract. Check
that the coordinates fall in the intended basin and inspect whether the
river branches cross the boundaries you plan to repair.

`OpenStreetMap attribution <https://www.openstreetmap.org/copyright>`_
