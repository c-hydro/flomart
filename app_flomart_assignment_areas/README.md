# FloMart Assignment Areas

See the [illustrated manual](../docs/assignment-areas.rst) for the full procedure and worked examples.

Build the static geography and return-period-zero raster used by `app_flomart_main`. This app reads a Continuum pointer grid, a drainage-area grid, latitude and longitude grids, control sections, and a reference hydraulic GeoTIFF. It delineates the areas upstream of each section, gives smaller basins priority where they overlap, expands the outer edges, and maps the labels onto the hydraulic grid.

## Run Misa

From the `flomart-dev` repository root, create the Assignment Areas environment and run preprocessing.

```bash
./setup_conda_flomart_assignement_areas.sh
env -u PROJ_LIB -u PROJ_DATA .conda/flomart-aa/bin/python \
  app_flomart_assignment_areas/app_flomart_assignment_areas_main.py --config app_flomart_assignment_areas/configs/misa.json
```

The [Conda specification](../environment_aa.yml) is in the repository root. To activate the environment from there, run `conda activate ./.conda/flomart-aa` in a Conda-enabled shell. Use `FLOMART_AA_PREFIX` or the setup script's `--prefix` flag to choose another installation path and use that environment's Python for the commands below.

The original [Misa configuration](configs/misa.json) uses the Q1 hydraulic raster, six manually configured sections, and a fixed crop. Two configured rectangles extend the downstream section. Outputs go to `flomart-ws/preprocessing_python/Misa/`. Use `--output-dir` to choose another destination. Existing files in the output directory require `--overwrite`.

| Output | Contents |
| --- | --- |
| `info_Misa.mat` | FloMart’s geography and section metadata |
| `mappa_aree_allargata_Misa.mat` | Expanded competence area labels on the source grid |
| `AreeCompetenza_Misa.mat` | Competence area labels on the hydraulic grid |
| `prova_areaMisa.tif` | The hydraulic-grid labels as a GeoTIFF |
| `Misa_MS_hazmap_T000.tif` | Zero-depth raster on the reference hydraulic grid |

To use the outputs in FloMart, point the main app’s generic geography input at the generated `info_Misa.mat`. The return-period-zero raster belongs alongside the nonzero hazard rasters when the main app uses it. The main app also needs its existing hydraulic section JSON and discharge inputs.

The main app’s MAT v7.3 reader was verified with NumPy 2.2. Its character decoder raises a scalar-conversion error with NumPy 2.4. The preprocessing command can generate the MAT files with either version.

## Run Metauro with Flood-PROOFS sections

The [Metauro configuration](configs/metauro.json) uses the merged Q500 map as the hydraulic reference and enables HAND for FoceMetauro. Run from the repository root.

The Metauro paths assume a sibling `flomart-ws` dataset. Place the Copernicus elevation tile named in `outlet.area_by_hand.dem.file_layer` under the configured `geo_data/terrain/` directory, or set the DEM path to your copy.

```bash
env -u PROJ_LIB -u PROJ_DATA .conda/flomart-aa/bin/python \
  app_flomart_assignment_areas/app_flomart_assignment_areas_main.py \
  --config app_flomart_assignment_areas/configs/metauro.json --check-plots
```

In registry mode, `source.hazard.hazard_time_reference` defines the bounding box and the output grid. Set `parameters.regrid_method` to `projected`, supply `parameters.epsg.source` and the Continuum grids under `geo`, and enable `source.sections.registry_points` with the Flood-PROOFS CSV. The app selects every registry entry inside the hydraulic bounding box. It uses the registry's zero-based `analysis_idx_j` and `analysis_idx_i` for the Continuum cells. When that cell is off the valid channel network, `registry_points.max_snap_m` limits the search for a replacement. Upstream delineation runs on the full Continuum grid before cropping and projection.

Configure manual sections under `source.sections.user_points.database_by_info` with entries such as `point:1`. Metauro defines **FlomartVillaFurlo** at row 154, column 237 and **FlomartPianDiRose** at row 139, column 274. Both use 1-based, north-origin indices.

Enable `source.sections.user_points.database_by_areas` to list eligible channel cells within the hydraulic bounding box and the inclusive `min_drainage_area_km2` and `max_drainage_area_km2` limits. When `area_units` is `cells`, the finder estimates km² from upstream cell counts and the local cell area. The candidate CSV contains `id`, 1-based north-origin row and column, coordinates, estimated drainage area, and the suggested name. Add IDs to `selected_ids` to use those sections. An empty list produces the candidate inventory while keeping the other enabled sections. `name_template` and `description_template` accept `{id}` and `{domain}`. Use `names_by_id` to set the `name` and `description` for an individual selected ID. Metauro uses it to name `r121c301` **FlomartCalcinelliLaghi**.

### Select the outlet extension

Use `outlet.area_by_overrides` for configured rectangles. It is the default when rectangles are supplied without an `enabled` flag. If both outlet methods are enabled, the app logs a warning and applies the overrides. When both are disabled, the app logs that outlet extension is off. Override rectangles can target a numeric `label` or a section `description` via the `section` key, which follows that section if its raster label changes.

Enable `outlet.area_by_hand` to add eligible wet pixels to a selected outlet's monitoring section zone. Set `section` to its registry description, `dem` to the elevation raster, and `waterways` to the OSM extract with the river way `ids`. `radius_m` sets the half-width of the outlet window, `resolution_m` sets the terrain processing grid, and `max_height_m` sets the maximum height above connected drainage.

HAND routes local terrain to the configured river on a depression-filled grid. It adds previously unassigned wet pixels that meet the height threshold. Metauro uses a 30 m terrain grid and a 3 m test threshold. The 1 m addition mask follows the hydraulic grid. [HAND terrain model](https://www.sciencedirect.com/science/article/pii/S0022169411002599)

### Configure output filenames

`destination.assignment_areas.tags` lists the MAT, GeoTIFF, report, and optional figure filenames. Each entry can be a complete filename template or a tag expanded by `destination.assignment_areas.file_layer` using `{domain}`, `{tag}`, and `{extension}`. Use `--check-plots` to save figures alongside the other assignment-area outputs. `coverage_<domain>.json` counts assigned and unassigned wet pixels at full resolution.

`source.hazard.hazard_time_zero` specifies where the Q0 raster is saved. Enable `destination.registry_points.enabled` to write the updated registry CSV. The app retains the original registry records, updates the analysis fields for relocated points, and appends the chosen manual and automatic sections. It logs whether this export is enabled. The original registry CSV remains the source file.

## Visual checkpoints

```bash
env -u PROJ_LIB -u PROJ_DATA .conda/flomart-aa/bin/python \
  app_flomart_assignment_areas/app_flomart_assignment_areas_main.py --config app_flomart_assignment_areas/configs/misa.json --check-plots
```

The output directory includes four PNGs. The crop view shows contributing drainage area and control sections. The delineation view shows the initial section labels. The outlet view compares the expanded labels before and after the configured boxes and marks the cells that changed. The hydraulic-grid view shows the final labels alongside sampled wet cells in the reference hazard raster, highlighting any outside all sections. Open the GeoTIFFs in QGIS for full-resolution inspection.

The outlet boxes assign cells to the downstream control section using their grid coordinates. The assigned section then determines which hydraulic scenario supplies water depth for those cells. The boxes can therefore recover areas covered by an existing hydraulic scenario where the upstream delineation left them unassigned.

## Optional DEM outlet evaluation

`evaluate_outlet_dem.py` runs only with `--enable`. It provides a standalone estimate for a flat water-surface elevation. Starting from a cell in the outlet channel, it selects valid DEM cells at or below that elevation that connect to the seed through shared cell edges. The bounding box limits the calculation and snaps outward to whole DEM pixels.

Use a north-up DEM in a projected CRS with metre units. Set the water-surface elevation in the same vertical datum as the DEM elevations. Use the DEM's projected coordinates for both the box and the seed. The values in this example are placeholders.

```bash
env -u PROJ_LIB -u PROJ_DATA .conda/flomart-aa/bin/python \
  app_flomart_assignment_areas/evaluate_outlet_dem.py --enable --dem outlet_dem.tif \
  --bbox 350000 4840000 355000 4844000 \
  --seed 352000 4842000 --water-level 3.5
```

The JSON result reports the number of low cells, the number connected to the outlet, the connected area in square kilometres, and whether the result reaches the edge of the search box. Add `--output outlet_mask.tif` to inspect the selection in QGIS. The mask uses `1` for connected cells, `0` for other valid cells, and NoData for missing DEM cells. Compare the estimate against the hydraulic scenarios before using it to revise an outlet box.

## Configure a domain

Copy a case configuration and adjust the input paths. Relative paths in the JSON resolve from the configuration file. The Foglia template requires its regional drained-area raster. The Chienti template requires its Qindex grid and reference hazard raster. The Entella and Scrivia templates require the Liguria source rasters, `Data_LiguriaDomain.mat`, and their reference hazard rasters.

- Supply aligned single-band source grids. The latitude and longitude can also come from MAT variables `Latdem` and `Londem`. The source rows run north to south.
- Use `file_directory` and `file_layer` for aligned inputs under `geo`. In manual mode, set `parameters.bounds` to `[west, south, east, north]` in degrees and `parameters.epsg.destination` to the hydraulic CRS. `parameters.projected_bounds` can preserve the original source-grid corners for legacy mapping, as in Misa.
- For a manual run without a reference GeoTIFF, set `parameters.geometry_only` to `true`, supply both EPSG codes, and omit `source.hazard`.
- Each manual section needs a unique `name` and `description`. The description matches the hydraulic JSON. Use 1-based `row` and `column` indices with `origin` set to `north` or `south`, or supply `lon` and `lat` to snap to a channel cell. Snapping requires `geo.choice` with channel cells coded as `1`.
- Set `parameters.area_units` to `cells` or `km2`. Supply `geo.cell_area` in square metres to use the aligned cell-size grid for drainage-based selection.
- Under `source.q_index`, set `path` to an aligned raster or a MAT file containing `a2dQindice`. Use `variable` for a different MAT variable. For regionalisation, supply `drained_area`, `coefficient`, and `exponent`. An empty `q_index` uses FloMart’s `-9999` sentinel.
- An override rectangle uses inclusive, 1-based crop `rows` and `columns`. Labels follow increasing upstream basin size. In `info_<domain>.mat`, `indici` lists the raster labels and Qindex follows the same order as the section names. Label `0` denotes unassigned cells.
- Set `parameters.expanded_shape` to `[rows, columns]` when the legacy geometry extends past the source crop. Chienti uses it for the MATLAB river-mouth override.
- Set `source.discharge_quantiles` to a mapping of return periods to aligned raster inputs to write `section_quantiles_<domain>.csv`.

## Compute Qindex from historical grids

The Conda environment includes `netCDF4` for this step. The command accepts daily Continuum grids named `hmc.output-grid.YYYYMMDDHH00.nc` or `.nc.gz` in `YYYY/MM/DD` folders.

```bash
env -u PROJ_LIB -u PROJ_DATA .conda/flomart-aa/bin/python \
  app_flomart_assignment_areas/compute_qindex.py --grid path/to/marche.choice.txt \
  --archive path/to/discharge --first-year 2011 --last-year 2020 \
  --output path/to/Qindex_Chienti.mat
```

The default snapshot hour is 23 and the default NetCDF variable is `Discharge`. Snapshots default to south-first row order as in the MATLAB helper. The command reports missing days, requires a valid snapshot in every requested year, and averages the available annual maxima at each cell. Use the output as `source.q_index.path` in the preprocessing configuration.
