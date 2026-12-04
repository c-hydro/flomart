# Flomart OSM waterways

See the [illustrated manual](../../docs/geo-waterways.rst) for the full procedure and worked examples.

The app combines the grid extents of the selected depth tiles, converts the resulting bounding box to WGS84, and downloads OpenStreetMap rivers and streams with their geometries. The prepare stage reads the exported waterways JSON. [Overpass bounding-box documentation](https://dev.overpass-api.de/overpass-doc/en/full_data/bbox.html)

## 1. Set up the geo environment

Run the commands below from the repository root. Create the shared Conda environment if it is missing.

```bash
./setup_conda_flomart_geo.sh
```

The launcher checks the Conda installation at its configured `env_dir` and stops before starting Python if the environment is unavailable.

## 2. Configure the domain and source tiles

Edit [app_flomart_waterways_metauro.json](app_flomart_waterways_metauro.json), or save the following example as another JSON in the same app directory and select it with `--config PATH`. Relative paths are resolved from the directory containing the selected JSON.

```json
{
  "domain": "Metauro",
  "geo": {
    "endpoints": [
      "https://overpass-api.de/api/interpreter",
      "https://overpass.private.coffee/api/interpreter"
    ]
  },
  "source": {
    "file_directory": "../../../flomart-ws/data_static/opchain_marche/hazard_data/Abaco_Metauro/raw",
    "file_layers": {
      "1": "Metauro_Valle_Q{T}_WDmax.tif",
      "2": "Metauro_Centro_Q{T}_WDmax.tif",
      "3": "Metauro_Monte_Q{T}_WDmax.tif"
    },
    "order": [1, 2, 3],
    "times": [500]
  },
  "destination": {
    "file_directory": "../../../flomart-ws/data_static/opchain_marche/network_data",
    "file_layers": "metauro.osm.waterways.json"
  },
  "parameters": {
    "resolution_m": 1,
    "buffer_m": 0,
    "timeout_s": 35
  }
}
```

- `domain` is the catchment name and the name used to match an OSM river when validating the extract.
- `source.order` lists the layer IDs used for every selected period. `{T}` in each filename expands to the return period. Q500 uses one Valle, Centro, and Monte tile. If you add another period to `source.times`, ensure that all its configured tiles exist and share the projected CRS.
- `destination.file_directory` and `destination.file_layers` together form the output path. Use that same directory and filename under `waterways` in the gaps JSON.
- `parameters.resolution_m` sets the grid resolution used to calculate the extent. `buffer_m` adds a margin in metres, and `timeout_s` sets the Overpass query timeout. `geo.endpoints` lists the servers in fallback order.

## 3. Preview and download

Preview the Q500 extent, query, and destination. The preview prints JSON to stdout and launcher messages to stderr.

```bash
app_flomart_geo/waterways/app_flomart_waterways_exec.sh --time 500 --bbox-only
```

For a new output file, run the launcher without `--bbox-only`. The workspace already has the Metauro extract, so use `--overwrite` if you intend to refresh it.

```bash
app_flomart_geo/waterways/app_flomart_waterways_exec.sh --time 500 --overwrite
```

Use `--output PATH` to save a separate copy. Omitting `--time` uses every period in `source.times`. To pass a different JSON, add `--config PATH` to either command.

## 4. Run prepare

With the waterways JSON saved at the path configured in gaps, add Q500 to `source.times` in the gaps configuration and run the same return period.

```bash
app_flomart_geo/hazard_gaps/app_flomart_gaps_exec.sh --time 500
```

[OpenStreetMap attribution](https://www.openstreetmap.org/copyright)

## Bash launcher template

Use [app_flomart_waterways_exec.sh](app_flomart_waterways_exec.sh) as the reference when adapting another launcher. It contains the naming convention, comment separators, environment check, command log, and start and end messages.
