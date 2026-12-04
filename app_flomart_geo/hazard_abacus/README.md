# FloMart hazard abacus

See the [illustrated manual](../../docs/geo-abacus.rst) for the full procedure and worked examples.

The abacus takes aligned water-depth rasters for known return periods and creates GeoTIFFs for the requested periods. A requested positive period that has a source raster keeps its original depths and valid-pixel mask. The app uses the original MATLAB virtual-lake method for the intermediate periods.

## 1. Set up the environment

Run the commands below from the repository root. Create the shared Conda environment if it is missing.

```bash
./setup_conda_flomart_geo.sh
```

The [Bash launcher](app_flomart_abacus_exec.sh) checks the Conda environment before starting Python. The app logs its progress and elapsed time.

## 2. Configure source and destination

Edit [app_flomart_abacus_metauro.json](app_flomart_abacus_metauro.json), or save the single-tile Monte example below in this app directory and select it with `--config PATH`. Relative paths resolve from the directory containing the selected JSON.

```json
{
  "domain": "Metauro",
  "source": {
    "file_directory": "../../../flomart-ws/data_static/opchain_marche/hazard_data/Abaco_{domain}/raw",
    "file_layers": "{domain}_Monte_Q{T}_WDmax.tif",
    "times": [
      2,
      5,
      10,
      20
    ]
  },
  "destination": {
    "file_directory": "output/monte",
    "file_layers": "{domain}_Monte_WD_max_T{T:03d}.tif"
  },
  "parameters": {
    "times": {
      "start": 5,
      "end": 20,
      "step": 1
    },
    "epsg": 32633,
    "invalid_above_m": 1000,
    "depth_cap_m": 8,
    "random_seed": 1
  },
  "comparison": {
    "absolute_tolerance_m": 0.0001,
    "relative_tolerance": 1e-05
  }
}
```

- `source.times` lists the nominal return periods in increasing order. Supply one single-band depth GeoTIFF per period. All inputs must share a north-up grid and the projected CRS in `parameters.epsg`.
- `source.file_layers` and `destination.file_layers` use `{T}` for the return period. Use `{T:03d}` for three-digit periods such as `T005`.
- To export the baseline, include `0` in `source.times` and set `parameters.times.start` to `0`. Use `source.baseline_file` when Q0 has a different filename from the positive periods. Q0 may contain positive depths. Where a valid Q0 cell exceeds the first positive-period depth, the abacus uses that period's depth and logs the correction count. It uses 0 m where the comparison raster has no valid depth and preserves the Q0 valid-pixel mask. The corrected baseline feeds interpolation as well as export.
- `parameters.times` defines the export range. `start: 5`, `end: 20`, and `step: 1` export 16 rasters. With `step: 2`, the same range exports Q5, Q7, and so on through Q19. The highest nominal period must cover the requested end.
- `parameters.depth_cap_m`, `invalid_above_m`, and `random_seed` control depth capping, invalid-depth handling, and tie-breaking in the calibration for intermediate periods.
- `comparison` sets the absolute tolerance in metres and the relative tolerance for the MATLAB comparison.

## 3. Run interpolation

```bash
app_flomart_geo/hazard_abacus/app_flomart_abacus_exec.sh
```

Python writes the rasters under `destination.file_directory/python/`. Add `--overwrite` when you intend to regenerate existing files.

To interpolate basin-wide layers, point `source.file_directory` at the merged products and set `source.file_layers` to match their filenames and merge method. Include the relevant nominal periods in `source.times`. See the [merged-layer example](../README.md#optional-interpolate-the-merged-layers).

## 4. Compare with MATLAB

The original [MATLAB script](interpolazione_hazardmaps_DEF.m) supplies the reference calculation. Stage the normalized inputs and a runner for the selected JSON, then run the comparison.

```bash
app_flomart_geo/hazard_abacus/app_flomart_abacus_exec.sh --stage-matlab
app_flomart_geo/hazard_abacus/app_flomart_abacus_exec.sh compare --run-matlab
```

The stage writes `run_legacy.m` and input GeoTIFFs under `destination.file_directory/matlab/`. The generated runner uses the full nominal range for calibration and exports only the periods selected by `start`, `end`, and `step`. The legacy calculation loads the complete raster stack in memory.

The `--run-matlab` flag requires MATLAB with the Mapping Toolbox on `PATH`. If MATLAB is on another machine, copy the staged directory and run the following command from that directory.

```bash
matlab -batch "run('run_legacy.m')"
```

Copy the MATLAB reference GeoTIFFs for the interpolated periods to `destination.file_directory/matlab/`, then compare them.

```bash
app_flomart_geo/hazard_abacus/app_flomart_abacus_exec.sh compare
```

Use the same `--config PATH` for generation, staging, and comparison. The comparator checks the grid, pixel values, and valid-pixel mask with zero tolerance for nominal periods, applying the same baseline correction for Q0. For interpolated periods, it compares against the MATLAB output using the configured tolerances. Both implementations normalize NoData, negative depths, nonfinite values, and values above the configured threshold to 0 m for interpolation. A mismatch returns exit status 1.
