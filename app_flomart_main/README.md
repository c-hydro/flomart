# FloMart MAIN

MAIN reads the static geography and hydraulic section metadata, converts
section discharge to return periods, and combines the corresponding
water-depth maps by assignment area. The Metauro examples use simulated
discharge, the maximum over the analysis period, and weighted hazard maps.

## Metauro settings

| Forecast forcing | MAIN settings | Checked inputs |
| --- | --- | --- |
| ECMWF0100 | [app_flomart_configuration_nwp_ecmwf0100_realtime_METAURO.json](app_flomart_configuration_nwp_ecmwf0100_realtime_METAURO.json) | Six of nine sections have hydrograph files in the local archive for `2024-11-27 13:00`. |
| ICON2I | [app_flomart_configuration_nwp_icon2i_realtime_METAURO.json](app_flomart_configuration_nwp_icon2i_realtime_METAURO.json) | Set the simulated discharge archive path, filename pattern, and cycle time for your ICON2I-driven hydrological products. |

Both settings use paths relative to the repository root for FloMart data.
The hydrological archive paths expect a sibling `hmc-ws` directory.
Set the source folders to match your ECMWF0100 or ICON2I archive.
Each model writes separate caches, maps, summaries, time series, and logs.

## Regional quantile sources

Both Metauro settings use `tr_params_mode: csv` with the bundled regional
curves. With `tr_method` set to `method_regional`, set
`algorithm.ancillary.tr_params_mode` to `default` for the Python curves in
`lib_utils_tr.py` or to `csv` for [flomart_quantiles.csv](flomart_quantiles.csv).
You can set `algorithm.ancillary.tr_params_file` to another CSV path.
Relative override paths resolve from the run's working directory.

`section_tag` is the operational section description used in the lookup.
Each `q:<period>` column holds a discharge quantile in cubic metres per
second. A blank cell indicates an unavailable quantile for that section.
Sections absent from the table use the regional formula coefficients.
See the [calibration guide](../docs/application/index.rst#calibrate-discharge-to-return-period)
to prepare this CSV from a [Geo quantile extraction](../docs/geo/quantiles.rst).

## Prepare the inputs

1. Generate `info_Metauro.json` with [Manage Sections](../app_flomart_geo/tools/manage_sections/README.md).
   Both examples read it alongside the matching Assignment Areas
   `info_Metauro.mat`.
2. Validate the configured regional discharge-to-return-period relationship
   for all nine sections. For the section-curve method, select ``method_q_t``
   and supply semicolon-separated ``Q_<description>.csv`` files with header
   ``T;Q``, periods in years, and discharges in cubic metres per second.
3. Populate every period from Q0 through Q20 in the configured abacus
   directory, including the Q0 baseline, on the same hydraulic grid.
4. Configure `data.dynamic.source.discharge_data_simulated` for the
   available run. MAIN expects section hydrograph JSON with `time_period`
   and `time_series_discharge_simulated`. For example, the ECMWF0100
   archive contains `hydrograph_FoceMetauro_Metauro_202411271300.json`.
   The checked cycle lacks the two manual Metauro points and the automatic
   `Metauro_FlomartCalcinelliLaghi` point. Supply their hydrographs for a
   complete run. The examples leave link-based discharge estimation disabled.

## Execute

Run from the repository root once the inputs above are available.

```bash
./setup_conda_flomart_model.sh
env -u PROJ_LIB -u PROJ_DATA ../.conda/flomart-model/bin/python \
  app_flomart_main/app_flomart_main.py \
  -settings_file app_flomart_main/app_flomart_configuration_nwp_ecmwf0100_realtime_METAURO.json \
  -time "2024-11-27 13:00"
```

For ICON2I, select the ICON2I JSON and use the time of an available cycle.
Set `algorithm.flags.cleaning_static_data` to `true` for the first run
after changing the static inputs or curves to rebuild the cached geography.

See the [MAIN manual](../docs/application/index.rst) and the [worked examples](../docs/examples.rst).
