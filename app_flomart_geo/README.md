# FloMart geo workflow

See the [illustrated manual](../docs/geo/index.rst) for the full procedure and worked examples.

Use **waterways → gaps → tiles** to build a basin-wide water-depth raster from the original GeoTIFFs.

| Folder | Application | Output |
| --- | --- | --- |
| [waterways](waterways/README.md) | Download the OpenStreetMap waterways for the extent of the selected tiles | Waterways JSON |
| [hazard_gaps](hazard_gaps/README.md) | Prepare gap masks and geometry for each nominal return period | Labeled mask, river raster, reference points, and manifest |
| [hazard_tiles](hazard_tiles/README.md) | Merge the original tiles and fill missing depths inside the gap mask | Water-depth mosaic, fill patch, and filled-area mask |
| [hazard_abacus](hazard_abacus/README.md) | Interpolate depth maps between nominal return periods | GeoTIFF per requested return period |
| [Convert Info](tools/convert_info_mat2nc/README.md) | Convert geographic info MAT files | NetCDF4 with assignment maps and section metadata |
| [Manage Sections](tools/manage_sections/README.md) | Trace section links and analyse catchments | Hydraulic JSON or section diagnostics |
| [quantiles](quantiles/README.md) | Sample regional discharge quantile maps at the chosen section cells | CSV with one row per section |
| [utils](utils/) | Shared Python code and launcher helpers called by the applications | Grid, configuration, OpenStreetMap, and gap-processing utilities |

## 1. Set up the environment

Run the following examples from the repository root. Create the shared Conda environment once.

```bash
./setup_conda_flomart_geo.sh
```

By default, the setup script and launchers use `../.conda/flomart-geo`, relative to the repository root. The launchers check this path and stop before Python starts if it is missing. Set `FLOMART_GEO_PREFIX` to use a different installation directory. The environment is defined in [environment_geo.yml](../environment_geo.yml).

Run `./setup_conda_flomart_geo.sh --update` if an existing environment is missing NetCDF4.

The Metauro examples read data from a sibling `flomart-ws` directory. Supply the original water-depth GeoTIFFs or edit the JSON paths for your data. Include each return period you plan to run in `source.times` of the relevant configurations. The main example below uses Q500.

## 2. Download waterways

In [the waterways JSON](waterways/app_flomart_waterways_metauro.json), set the catchment `domain`, original raster paths and return periods under `source`, and the extract directory and filename under `destination`. Preview the bounding box using the actual tile extents.

```bash
app_flomart_geo/waterways/app_flomart_waterways_exec.sh --time 500 --bbox-only
```

For a new extract, run the launcher without `--bbox-only`. The Metauro example writes `flomart-ws/data_static/opchain_marche/network_data/metauro.osm.waterways.json`. If that file already covers the selected tiles, continue to gaps.

```bash
app_flomart_geo/waterways/app_flomart_waterways_exec.sh --time 500
```

## 3. Prepare the gaps

In [the gaps JSON](hazard_gaps/app_flomart_gaps_metauro.json), set `waterways` to the extract from step 2. Under `source`, give the original tiles in downstream-to-upstream order. For Metauro that order is Valle, Centro, Monte. Define the bank widths and optional reference points for each adjacent pair under `gaps`. Set the grid resolution, belt width, and optional interior hole filling under `parameters`.

```bash
app_flomart_geo/hazard_gaps/app_flomart_gaps_exec.sh --time 500
```

The Metauro example writes to `flomart-ws/data_static/opchain_marche/gaps_data/`. For the next step, use the matching `Metauro_Q500_fill_zones.tif` and `Metauro_Q500_OSM_river_network.json` from the same run.

If the fill extends too far into a downstream tile, follow the [Metauro Q2 bank correction](hazard_gaps/README.md#correct-a-fill-that-extends-too-far-downstream). The shared [images folder](../docs/images/) contains the downstream anchor and mask examples.

## 4. Merge the tiles

For a plain mosaic of the source layers, use the [source-only tiles example](hazard_tiles/README.md#mosaic-the-source-layers-only) and skip the waterways and gaps stages.

In [the tiles JSON](hazard_tiles/app_flomart_tiles_metauro.json), match the source tile order and grid resolution used for gaps. Point `auxiliary.fill_zones` and `auxiliary.river_network_manifest` to the outputs from step 3. Select a fallback fill method under `parameters`, or set `method` or `methods` for individual gaps. The manifest supplies the gap geometry.

```bash
app_flomart_geo/hazard_tiles/app_flomart_tiles_exec.sh --time 500
```

The Metauro configuration uses `values_from_downstream`. Under `flomart-ws/data_static/opchain_marche/hazard_data/Abaco_Metauro/`, the depth mosaic goes in `merged/` and the patch and binary filled-area mask go in `patch/`.

The supported methods are `linear`, `values_from_upstream`, `values_from_downstream`, and `filling_by_value`. The constant method uses the gap's `filling_by_value` in metres, with a fallback of `0` m. A `methods` list generates variants from the combinations of the selected methods.

## Run options

- Pass `--config PATH` to use a different JSON. Relative paths in JSON resolve from the configuration file's directory.
- Pass the same `--time` selection through the stages. Without it, each app uses all periods in its own `source.times`. The `{T}` token expands to the nominal period in source and destination filenames.
- Add `--overwrite` when you intend to rebuild existing products. If a gap manifest predates the standalone tiles format, rerun gaps with `--overwrite` before merging.
- Changing only the fill method can reuse the same gap mask and manifest. To try one method across all gaps, pass `--method linear` or another supported method to the tiles launcher.

## Optional: Interpolate the merged layers

The [abacus](hazard_abacus/README.md) interpolates additional periods between aligned nominal maps. To use the merged Metauro example below, add Q5 and Q10 to the `source.times` of the waterways, gaps, and tiles configurations, then prepare and merge those periods with the same fill method. Copy the abacus configuration alongside the original.

```bash
cp -n app_flomart_geo/hazard_abacus/app_flomart_abacus_metauro.json \
  app_flomart_geo/hazard_abacus/app_flomart_abacus_metauro_merged.json
```

Set the following fields in the copied JSON and retain the other settings, including the remaining entries under `parameters`.

```json
{
  "domain": "Metauro",
  "source": {
    "file_directory": "../../../flomart-ws/data_static/opchain_marche/hazard_data/Abaco_{domain}/merged",
    "file_layers": "{domain}_Q{T}_WDmax_values_from_downstream.tif",
    "times": [0, 5, 10]
  },
  "destination": {
    "file_directory": "output/merged/{domain}",
    "file_layers": "{domain}_WD_max_T{T:03d}.tif"
  },
  "parameters": {
    "times": {"start": 5, "end": 10, "step": 1}
  }
}
```

```bash
app_flomart_geo/hazard_abacus/app_flomart_abacus_exec.sh \
  --config app_flomart_geo/hazard_abacus/app_flomart_abacus_metauro_merged.json
```

The [abacus README](hazard_abacus/README.md) also explains the Q0 baseline and the MATLAB comparison.

## Extract section quantiles and export geography

After running Assignment Areas, use the [quantiles launcher](quantiles/README.md)
to sample discharge grids at the selected sections. Use the
[geographic info converter](tools/convert_info_mat2nc/README.md) to inspect the assignment
geography and section metadata in NetCDF4.
