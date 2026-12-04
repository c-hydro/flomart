# FloMart tiles merge

See the [illustrated manual](../../docs/geo-tiles.rst) for the full procedure and worked examples.

The tiles app mosaics the original water-depth GeoTIFFs in downstream-to-upstream order and fills missing depths inside the gap mask. It writes the merged depth raster, a gap-only patch, and a binary filled-area mask. Existing depth values, including those covered by the prepared belt, are preserved.

## 1. Set up the environment and gap inputs

Run the commands below from the repository root. Create the shared Conda environment if it is missing.

```bash
./setup_conda_flomart_geo.sh
```

The [gaps app](../hazard_gaps/README.md) produces the two auxiliary inputs for each return period. Use the same source tile order and grid resolution in both apps. The gap manifest contains the geometry and identifies the original tiles.

Add Q500 to `source.times` in the gaps and tiles configurations before running the Q500 commands.

For an existing manifest that predates the standalone tiles configuration, regenerate it with the matching gaps settings.

```bash
app_flomart_geo/hazard_gaps/app_flomart_gaps_exec.sh --time 500 --overwrite
```

## 2. Configure the tiles app

Edit [app_flomart_tiles_metauro.json](app_flomart_tiles_metauro.json) or save the example below as a separate JSON in this app directory. Paths are relative to the selected JSON. Use `--config PATH` to select an alternate file.

```json
{
  "__comment__": "Use method for one choice or methods for alternatives per gap. Supported methods: linear, values_from_upstream, values_from_downstream, filling_by_value. For filling_by_value, set a depth in metres on the gap or use parameters.filling_by_value (default 0 m).",
  "domain": "Metauro",
  "source": {
    "file_directory": "../../../flomart-ws/data_static/opchain_marche/hazard_data/Abaco_Metauro/raw",
    "file_layers": {
      "1": "Metauro_Valle_Q{T}_WDmax.tif",
      "2": "Metauro_Centro_Q{T}_WDmax.tif",
      "3": "Metauro_Monte_Q{T}_WDmax.tif"
    },
    "order": [
      1,
      2,
      3
    ],
    "times": [
      500
    ]
  },
  "auxiliary": {
    "fill_zones": {
      "file_directory": "../../../flomart-ws/data_static/opchain_marche/gaps_data",
      "file_layers": "Metauro_Q{T}_fill_zones.tif"
    },
    "river_network_manifest": {
      "file_directory": "../../../flomart-ws/data_static/opchain_marche/gaps_data",
      "file_layers": "Metauro_Q{T}_OSM_river_network.json"
    }
  },
  "destination": {
    "water_depth": {
      "file_directory": "../../../flomart-ws/data_static/opchain_marche/hazard_data/Abaco_Metauro/merged",
      "file_layers": "Metauro_Q{T}_WDmax_{method}.tif"
    },
    "filled_patch": {
      "file_directory": "../../../flomart-ws/data_static/opchain_marche/hazard_data/Abaco_Metauro/patch",
      "file_layers": "Metauro_Q{T}_filled_patch_{method}.tif"
    },
    "filled_area": {
      "file_directory": "../../../flomart-ws/data_static/opchain_marche/hazard_data/Abaco_Metauro/patch",
      "file_layers": "Metauro_Q{T}_filled_area.tif"
    }
  },
  "parameters": {
    "resolution_m": 1,
    "fill_method": "values_from_downstream",
    "filling_by_value": 0
  },
  "gaps": {
    "1_2": {
      "method": "values_from_downstream",
      "filling_by_value": 0
    },
    "2_3": {
      "method": "values_from_downstream",
      "filling_by_value": 0
    }
  }
}
```

- `source` gives the original tile directory, filename templates, downstream-to-upstream order, and return periods. `{T}` expands to the selected period.
- `auxiliary` points to the gap mask and its matching manifest.
- `destination` defines a directory and filename for `water_depth`, `filled_patch`, and `filled_area`. `{method}` expands to the method or combination name.
- `parameters.fill_method` supplies the method for gaps without an override. `parameters.filling_by_value` supplies the fallback constant depth in metres.
- `gaps` is optional and contains only fill-method overrides. The app reads gap geometry from the manifest.

### Fill methods

| Method | Depth assigned to missing cells |
| --- | --- |
| `linear` | Interpolated from upstream and downstream depths along the river |
| `values_from_upstream` | Values from the upstream source |
| `values_from_downstream` | Values from the downstream source |
| `filling_by_value` | A constant depth in metres. The default is `0` m |

Use `method` for one choice or `methods` for a list. A gap's `filling_by_value` overrides the global constant for that gap whenever the constant method is selected. Omit the gap-level value to use the global fallback.

For example, replace the `gaps` section with the following to make two variants for Q500. Gap `1_2` uses either linear interpolation or a constant of 0.25 m, while gap `2_3` uses 0 m in both variants.

```json
{
  "gaps": {
    "1_2": {
      "methods": ["linear", "filling_by_value"],
      "filling_by_value": 0.25
    },
    "2_3": {
      "method": "filling_by_value",
      "filling_by_value": 0
    }
  }
}
```

Lists on several gaps generate every combination of their choices. The products share a filled-area mask when its filename omits `{method}`. Mixed choices use names such as `configured_001`. The output raster's `GAPS` metadata records the actual methods and any constant depths.

## 3. Run the merge

```bash
app_flomart_geo/hazard_tiles/app_flomart_tiles_exec.sh --time 500
```

Omit `--time` to use all periods in `source.times`. Add `--overwrite` when you intend to rebuild existing files. To use one method across all gaps for a run, pass `--method`.

```bash
app_flomart_geo/hazard_tiles/app_flomart_tiles_exec.sh --time 500 --method linear
```

The Metauro configuration writes these Q500 files relative to `flomart-ws/data_static/opchain_marche/hazard_data/Abaco_Metauro/`.

| File | Contents |
| --- | --- |
| `merged/Metauro_Q500_WDmax_values_from_downstream.tif` | Merged maximum water depth |
| `patch/Metauro_Q500_filled_patch_values_from_downstream.tif` | New depths inside the gap mask |
| `patch/Metauro_Q500_filled_area.tif` | Value `1` where a missing depth was filled |

If the filled-area mask extends too far along a bank, use the illustrated [Metauro Q2 bank correction](../hazard_gaps/README.md#correct-a-fill-that-extends-too-far-downstream) to update the gap geometry before rebuilding the tiles.

## Mosaic the source layers only

Use this mode when you only need to join the source rasters. Omit `auxiliary` and configure only the source tiles, output water-depth raster, and grid resolution. This mode skips the waterways and gaps stages and writes one depth GeoTIFF per selected period.

Save this example as `app_flomart_tiles_mosaic.json` in the tiles app directory.

```json
{
  "domain": "Metauro",
  "source": {
    "file_directory": "../../../flomart-ws/data_static/opchain_marche/hazard_data/Abaco_{domain}/raw",
    "file_layers": {
      "1": "{domain}_Valle_Q{T}_WDmax.tif",
      "2": "{domain}_Centro_Q{T}_WDmax.tif",
      "3": "{domain}_Monte_Q{T}_WDmax.tif"
    },
    "order": [1, 2, 3],
    "times": [500]
  },
  "destination": {
    "water_depth": {
      "file_directory": "../../../flomart-ws/data_static/opchain_marche/tiles_data",
      "file_layers": "{domain}_Q{T}_WDmax_mosaic.tif"
    }
  },
  "parameters": {
    "resolution_m": 1
  }
}
```

```bash
app_flomart_geo/hazard_tiles/app_flomart_tiles_exec.sh \
  --config app_flomart_geo/hazard_tiles/app_flomart_tiles_mosaic.json --time 500
```

In overlapping tiles, the first valid depth in `source.order` takes precedence. Pixels that every tile leaves uncovered remain NoData. Add `--overwrite` when you intend to replace an existing mosaic.

[Complete hazard-map workflow](../README.md)
