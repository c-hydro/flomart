# FloMart gap preparation

See the [illustrated manual](../../docs/geo-gaps.rst) for the full procedure and worked examples.

The gaps app uses the OpenStreetMap waterways extract and the original water-depth GeoTIFFs to build a labeled mask between adjacent tiles. It also writes the clipped river network, reference points, and a manifest for merge.

## 1. Set up the geo environment

Run the commands below from the repository root. Create the shared Conda environment if it is missing.

```bash
./setup_conda_flomart_geo.sh
```

The [Bash launcher](app_flomart_gaps_exec.sh) checks the Conda environment before starting Python. The app logs its progress and elapsed time.

## 2. Configure the domain and gaps

Edit [app_flomart_gaps_metauro.json](app_flomart_gaps_metauro.json), or save the example below as a separate JSON in this app directory and pass it with `--config PATH`. Relative paths are resolved from the directory containing the selected JSON.

```json
{
  "domain": "Metauro",
  "waterways": {
    "file_directory": "../../../flomart-ws/data_static/opchain_marche/network_data",
    "file_layers": "metauro.osm.waterways.json"
  },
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
  "destination": {
    "fill_zones": {
      "file_directory": "../../../flomart-ws/data_static/opchain_marche/gaps_data",
      "file_layers": "Metauro_Q{T}_fill_zones.tif"
    },
    "river_network_map": {
      "file_directory": "../../../flomart-ws/data_static/opchain_marche/gaps_data",
      "file_layers": "Metauro_Q{T}_OSM_river_network.tif"
    },
    "river_network_manifest": {
      "file_directory": "../../../flomart-ws/data_static/opchain_marche/gaps_data",
      "file_layers": "Metauro_Q{T}_OSM_river_network.json"
    },
    "references": {
      "file_directory": "../../../flomart-ws/data_static/opchain_marche/gaps_data",
      "file_layers": "Metauro_Q{T}_fill_references.geojson"
    }
  },
  "parameters": {
    "resolution_m": 1,
    "belt_pixels": 3,
    "fill_edge_gaps": true,
    "fill_inside_mask": true,
    "fill_pixels_rows": 2,
    "fill_pixels_cols": 3
  },
  "gaps": {
    "1_2": {
      "fill": true,
      "reference": "waterways_by_osm",
      "downstream_right_bank_m": 100,
      "downstream_left_bank_m": 100,
      "upstream_right_bank_m": 50,
      "upstream_left_bank_m": 50,
      "upstream_point": {
        "lon": 12.894125,
        "lat": 43.734366
      },
      "downstream_point": {
        "lon": 12.897329,
        "lat": 43.732568
      },
      "max_gap_m": 800
    },
    "2_3": {
      "fill": true,
      "reference": "waterways_by_osm",
      "downstream_right_bank_m": 100,
      "downstream_left_bank_m": 100,
      "upstream_right_bank_m": 50,
      "upstream_left_bank_m": 50,
      "max_gap_m": 800
    }
  }
}
```

- `waterways` points to the JSON produced by the [waterways app](../waterways/README.md).
- `source.order` lists the layer IDs from downstream to upstream. The example uses Valle, Centro, and Monte. `{T}` expands to the selected return period. Include `0` in `source.times` to process the Q0 baseline. Gaps reads the configured Q0 tiles as supplied. Each selected period needs all its configured tiles on the same projected CRS.
- Keys under `gaps` identify adjacent layers in that order. Set `fill` to enable a gap and use `waterways_by_osm` as its reference. Bank widths and `max_gap_m` are in metres. Left and right face downstream. If a WGS84 reference point is omitted, the app finds the river crossing at that tile.
- Each entry under `destination` has its own output directory and filename template.

### Belt and interior blanks

`parameters.resolution_m` sets the mask grid resolution. `belt_pixels` extends the outer gap mask onto the adjacent depth tiles. Merge preserves valid source depths in the overlap. `fill_edge_gaps` controls the river-aligned bridges at the ends of the mask.

Enable `fill_inside_mask` to close enclosed blanks. A whole connected blank must fit within both limits. In this example, the maximum is **2 rows by 3 columns**. Blanks connected to the outside, including diagonal openings, stay open.

![Metauro gap mask with the boundary belt and interior blanks](../../docs/images/metauro-gap-belt-and-holes.png)

## 3. Run gap preparation

Add Q500 to `source.times` in the gaps and tiles configurations before running the Q500 commands.

```bash
app_flomart_geo/hazard_gaps/app_flomart_gaps_exec.sh --time 500
```

Omit `--time` to use every period in `source.times`. Add `--config PATH` to use a different gaps JSON. Add `--overwrite` when you intend to rebuild existing files.

The example writes these four files to `flomart-ws/data_static/opchain_marche/gaps_data/`.

| File | Contents |
| --- | --- |
| `Metauro_Q500_fill_zones.tif` | Labeled gap mask, including the belt overlap |
| `Metauro_Q500_OSM_river_network.tif` | OpenStreetMap river and stream raster |
| `Metauro_Q500_OSM_river_network.json` | Grid, gap geometry, and pixel counts for merge |
| `Metauro_Q500_fill_references.geojson` | Upstream and downstream reference points |

The manifest counts missing depth cells in `gap_counts` and valid source cells covered by the mask in `gap_overlap_counts`.

## 4. Run merge

Use the same return-period selection. If you used a custom gaps JSON, match its `source` and grid resolution in the [tiles configuration](../hazard_tiles/app_flomart_tiles_metauro.json). Point its `auxiliary` paths to the gap mask and manifest. The manifest supplies the gap geometry. The tiles JSON uses `gaps` only for fill-method overrides.

```bash
app_flomart_geo/hazard_tiles/app_flomart_tiles_exec.sh --time 500
```

## Correct a fill that extends too far downstream

Overlay the original depth tiles, `Metauro_Q2_fill_references.geojson`, and `Metauro_Q2_filled_area.tif` in your GIS. Compare the downstream river reference with the edge of valid depths on the downstream tile. If the reference is near the edge but a bank extends too far along the river, reduce the search limit for that bank. If the reference itself is too far into valid coverage, move `downstream_point` to where the river enters that coverage.

![Metauro example showing a downstream anchor inside the depth tile](../../docs/images/metauro-downstream-anchor.png)

For **Metauro Q2, gap `1_2` (Valle–Centro)**, the river reference was about **1.5 m** inside valid Valle coverage. The `100` m search limit selected a right-bank pixel **85 m** farther downstream. In the [Metauro gaps JSON](app_flomart_gaps_metauro.json), set `gaps["1_2"].downstream_right_bank_m` to `70`. Keep the left bank at `100` and retain the upstream widths and both reference points. In the Q2 bank-selection check, `70` moved the right-bank pixel to **12 m** downstream of the reference. The bank limit bounds the search both across and along the river.

Include `2` in `source.times` in both configurations. From the repository root, regenerate the gap geometry first, then rebuild the filled tiles with the same period.

```bash
app_flomart_geo/hazard_gaps/app_flomart_gaps_exec.sh --time 2 --overwrite
app_flomart_geo/hazard_tiles/app_flomart_tiles_exec.sh --time 2 --overwrite
```

Check `Metauro_Q2_fill_zones.tif` for the updated gap geometry and `Metauro_Q2_filled_area.tif` in the tiles configuration's `destination.filled_area.file_directory` for the pixels that gained a depth. The gap mask includes the boundary belt, while the filled-area raster counts only newly filled source NoData cells.

See the [complete workflow](../README.md). [OpenStreetMap attribution](https://www.openstreetmap.org/copyright)
