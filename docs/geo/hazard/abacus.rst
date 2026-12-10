Abacus
======

Arguments and settings
----------------------

Supply a single-band reference depth GeoTIFF for each nominal period on
the same north-up projected grid. Set ``source.times`` to the increasing
list of reference periods and ``parameters.times`` to the inclusive
output range and step. Use ``{T}`` for a return period in a filename,
or ``{T:03d}`` for a name such as ``Metauro_WD_max_T002.tif``.

To include Q0, list ``0`` in ``source.times`` and set
``parameters.times.start`` to ``0``. Use ``source.baseline_file``
when the baseline filename differs from the template. Use
``--config PATH`` to select the JSON or ``--overwrite`` to replace outputs. The
settings control the depth cap, invalid-depth threshold, and the random
seed used for reproducible interpolation.

Algorithm
---------

The virtual-lake method interpolates intermediate periods using the
reference depths and the volume curve. Q0 can have positive depths.
The app caps valid Q0 cells at the first positive
nominal period, logs the number of corrected cells, and uses the
bounded depths for interpolation. If there is no valid comparison
depth at a cell, the cap is 0 m. The Q0 validity mask is preserved.
Positive nominal exports preserve their original depths and masks.

Run and inspect
---------------

.. code-block:: bash

   app_flomart_geo/hazard_abacus/app_flomart_abacus_exec.sh

The app logs the inputs, calibration interval, current return period,
and when each file is being saved. Check the rasters under
``destination.file_directory/python/``. Compare the extent, resolution,
and a few representative depths, then check that every period MAIN can
request is present.

.. figure:: /images/foglia-q1-q500.jpg
   :alt: Foglia hazard maps at the low and high ends of the abacus

   Foglia Q1 and Q500 depth maps. Source: CIMA FloMart user manual
   (2022), figure 5.3.

MATLAB comparison
-----------------

To compare intermediate rasters with the original method, stage the
normalized inputs and run the reference on a machine with MATLAB and
the Mapping Toolbox. The MATLAB workflow loads the full raster stack
into memory.

.. code-block:: bash

   app_flomart_geo/hazard_abacus/app_flomart_abacus_exec.sh --stage-matlab
   app_flomart_geo/hazard_abacus/app_flomart_abacus_exec.sh compare --run-matlab

The comparator verifies the nominal output depths and masks, with the
same baseline correction applied to Q0. It uses the configured numerical
tolerances for comparisons of the interpolated rasters.
