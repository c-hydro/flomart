Regional discharge quantiles
============================

The Geo quantiles app samples precomputed regional discharge grids at
the control sections selected by :doc:`assignment-areas`. Each source
raster represents discharge in m³/s for a return period in years.

Configure extraction
--------------------

Copy ``app_flomart_geo/quantiles/app_flomart_quantiles_metauro.json``
and set the following fields. Relative paths resolve from the settings
file's directory.

* ``domain`` supplies the value of the ``{domain}`` filename token.
* ``source.sections`` points to the Assignment Areas section CSV. Its
  ``name``, ``row``, and ``column`` fields identify each section and its
  zero-based cell counted from the north and west.
* ``source.choice`` points to the corresponding Continuum choice grid.
  The selected cells must have channel value 1.
* ``source.quantiles`` gives the directory, filename template containing
  ``{T}``, and the positive integer periods in ``times``. The app checks
  the raster shape and transform against the choice grid, and compares
  their CRS when both files specify one.
* ``parameters.quantile_grid_offset_cells`` gives the column and row
  offsets in cell units. The default is ``[0, 0]``. The Metauro example
  uses ``[0.5, -0.5]`` for the Marche raster headers. Sampling uses the
  original array indices.
* ``parameters.nodata_fallback_cells`` can give an alternate channel
  cell for a named section. If a selected period is missing at the
  primary cell, the app uses the alternate cell for the entire series
  and logs the substitution. Any remaining missing value stops export.
* ``destination`` gives the directory and filename for the output CSV.

Run and inspect
---------------

From the repository root, with the :doc:`Geo environment <getting-started>`
installed, run the Metauro settings for all periods or use a custom
configuration to sample a subset.

.. code-block:: bash

   app_flomart_geo/quantiles/app_flomart_quantiles_exec.sh
   app_flomart_geo/quantiles/app_flomart_quantiles_exec.sh \
     --config /path/to/quantiles.json --time 5 10 20

Use ``--overwrite`` when replacing a previous result. The full Metauro
run writes ``regionalizzazione/quantiles_Metauro.csv`` in the Marche data
workspace. The file has one row per section with the header
``section_name,2,5,10,20,50,100,150,200``. Values are rounded to one
decimal place.

To supply the extracted values to MAIN, map the extraction names to the
hydraulic JSON descriptions and format the values as described in
:ref:`main-discharge-calibration`.
