# Changelog

## Version 2.3.5

### Documentation 0.5.1

- Illustrated the Valle–Centro and Centro–Monte hydraulic tile joins in
  the Metauro case study with fill-zone and depth-mosaic views.
- Linked the Geo Gaps and Tiles guides to those comparisons.

## Version 2.3.4

### Documentation 0.5.0

- Adapted the SHYBOX documentation theme for FloMart with the CIMA colour
  palette, the CIMA sidebar logo, and the FloMart logo on the home page.
- Removed the legacy preprocessing archive and duplicate Geo screenshots.
  The published Metauro figures are available in `docs/images/`.

## Version 2.3.3

### Documentation 0.4.1

- Grouped the Read the Docs manual under Geo, Areas, and Application.
  Added expandable Waterways, Hazard, Quantiles, and Tools pages with
  arguments, settings, algorithms, and outputs.
- Gave the relocated MAT-to-NetCDF converter and section manager
  distinct Python entry points under `app_flomart_geo/tools/` and
  updated their example paths.
- Used the centred FloMart logo as the README heading and centred it on
  the manual home page.
- Added illustrated Entella and Roja case studies. They cover the
  November 2014 Entella scenario and the October 2020 Storm Alex
  forecast and inundation comparison from the ARPAL–CIMA report.
  The figures are stored under `docs/images/`.
- Documented a generic operational launcher for UTC cycle selection,
  FloMart execution, and transfer of the resulting flood scenarios.

## Version 2.3.2

- Added the Geo quantiles app. It validates the regional rasters against
  the Continuum choice grid, samples discharge at Assignment Areas
  sections, and exports a CSV by return period. The Metauro example
  includes an upstream fallback cell for the Tavernelle dam.
- Added the Geo geographic INFO converter for classic and v7.3 MAT files.
  The Metauro and Misa examples export georeferenced assignment areas,
  coarse maps, and section metadata to NetCDF4.
- Added an optional regional quantile CSV source for MAIN, with built-in
  and bundled CSV curves for all nine Metauro sections. Regional curve
  interpolation uses endpoint periods outside the calibrated range.
  Corrected the second coefficient used with the regional formula and
  fixed MATLAB v7.3 section text decoding with NumPy 2.
- Updated the Metauro ECMWF0100 and ICON2I settings and expanded manual
  0.4.0 with the quantile, NetCDF, and MAIN workflows.

## Version 2.3.1

- Added the Python Assignment Areas and INFO workflows to the main branch.
  Assignment Areas supports stable automatic point names and the updated
  Metauro section names. INFO provides separate hydraulic JSON and catchment
  diagnostics settings, accepts the current regional registry headers, and
  can filter the registry by basin.
- Geo accepts Q0 in waterways, gaps, and tiles settings. The abacus can
  export a supplied Q0 baseline and use it for interpolation. It caps Q0
  at the first positive nominal raster and logs the affected cell count.
- Added abacus progress messages for reading layers, checking Q0,
  calibrating interpolation intervals, and writing period rasters.
- Added the Metauro MAIN forecast examples and updated MAIN's static and
  discharge input handling for the new Assignment Areas outputs.
- Expanded documentation 0.3.0 into an illustrated manual for Geo,
  Assignment Areas, INFO, and MAIN, with Chienti, Misa, Foglia, and
  Metauro walkthroughs.
- Added the FloMart logo to the repository README and the Read the Docs
  manual home page in the 2.3.1 documentation follow-up. The logo shows
  a discharge hydrograph flowing into a map with blue inundation zones.

## Version 2.3.0

### Geo hazard-map workflow

- Added four standalone Geo applications under `app_flomart_geo/`.
  Each has a Python entry point, JSON configuration, Bash launcher, and
  usage guide.
- Added a waterways downloader that computes the combined raster extent,
  previews the query bounds, and retrieves OpenStreetMap waterways through
  configurable Overpass endpoints.
- Added gap preparation for adjacent depth tiles. It accepts optional
  upstream and downstream reference coordinates, supports automatic river
  crossings and per-bank search limits, and writes the gap mask, reference
  points, river raster, and geometry manifest.
- Added a configurable boundary belt and river-edge bridging, with optional
  filling of enclosed mask holes up to a configured row and column size.
- Added tile mosaicking with configurable downstream-to-upstream order and
  first-valid source priority. Tiles can run on their own or use prepared
  gap geometry to fill missing depths. The merge preserves valid source
  depths and can write the fill patch and filled-area mask.
- Added per-gap linear interpolation, upstream and downstream depth
  copying, and constant-depth filling. The constant defaults to zero
  metres. Per-gap method lists generate alternative output variants.
- Added Python abacus interpolation with a configurable start, end, and
  step. It preserves requested nominal rasters and uses the legacy
  MATLAB virtual-lake method for the intermediate periods. The comparison
  checks nominal rasters against their sources and intermediate maps
  against the MATLAB output.

### Assignment Areas 0.1.0

- Added the Assignment Areas application and dedicated `flomart-aa` Conda
  environment. The application maps Continuum upstream areas onto the
  hydraulic grid and writes the FloMart geography, assignment-area
  GeoTIFFs, Q0 raster, and optional checkpoint figures.
- Added Flood-PROOFS section selection inside the reference raster's
  bounding box, manual section points, and automatic channel candidates
  filtered by drainage area and selected by stable grid IDs.
- Added the Metauro example using the merged Q500 map, six registry
  sections, two manual sections, and one selected drainage-area candidate.
  The existing settings for other catchments are preserved in the common
  JSON structure.
- Added configurable outlet overrides and an optional HAND extension.
  Overrides take precedence if both methods are enabled. Reports and
  figures show outlet additions and wet-pixel coverage.
- Added configurable output tags, selected-section CSV and GeoJSON, a
  candidate inventory, and an optional updated Flood-PROOFS registry CSV.

### Flood scenario execution

- Added the Metauro INFO example to build the hydraulic section JSON with
  Assignment Areas IDs and Continuum downstream links.
- Added Metauro ECMWF0100 and ICON2I execution settings with separate
  output paths and a common configuration for the hazard abacus and
  section-specific discharge-to-return-period curves.
- Preserved underscores in section names when resolving hydrograph files
  for automatically selected points.

### Setup and examples

- Added the shared `flomart-geo` Conda setup and launchers that check the
  environment before running.
- Added Metauro configurations, command examples, and shared screenshots
  showing the mask belt and how to correct a downstream bank that extends
  too far.

### Documentation and citation

- Added the first Sphinx user guide, version 0.1.0, with a Read the Docs
  build configuration.
- Updated the Sphinx guide to 0.2.0 with Geo, Assignment Areas, and
  Execution pages and their separate Conda setups.
- Added the INFO and MAIN handoff, execution commands, and Metauro
  archive and abacus requirements to the Read the Docs guide.
- Converted the root README to Markdown and added links for the
  application and documentation versions, Read the Docs, the citation,
  and the EUPL 1.2 license.
- Added `CITATION.cff` for citing FloMart and `AGENTS.md` for repository
  settings and workflow conventions.

## Previous releases

### Version 2.2.1 [2024-12-15]

- APP: app_flomart_main.py

  - add method to dump the reference area mask
  - fix bugs in geographical ancillary and destination boundaries (due to update of preprocessing tool)

### Version 2.2.0 [2024-11-29]

- APP: app_flomart_main.py

  - add safe memory mode to manage the ram memory usage (big domain case)
  - extend codes to manage the info domain file
  - fix bugs in applyng regional_mode (using the q/t points)

- PREPROCESSING:

  - update and modify the matlab preprocessing main script (app_flomart_preprocessing.m) to manage the big domain case

### Version 2.1.1 [2024-05-30]

- APP: app_flomart_main.py

  - fix the case of missing data in the observed dataset (no links mode)

- DOCS: Flomart_Manual_20221130.pdf

- DOCS: Flomart_Training_20221121.pdf

- PALETTE: palette_water_level.qml (QGIS application)

### Version 2.1.0 [2023-11-06]

- APP: app_flomart_main.py

  - improve and refactor codes, methods and classes to adapt code to expected new cases and formats
  - add method and classes to compute tr (method_regional, method_q_t)
  - add q(t) file to extract the value of tr as function of q
  - add discharge sources file (drift, hmc) and different formats and the sections file reader (for continuum txt data)
  - fix "tr_left" boundary lower and "tr_right" boundary upper; add function to check the array of tr to try the
    new settings in all cases and configurations
  - fix weights for tr greater than tr_max
  - fix numpy errors about int and float deprecated methods

### Version 2.0.5 [2022-12-15]

- APP: app_flomart_main.py

  - add time settings for both simulated and observed datasets
  - add datasets fields "time_period_search", "time_period_left" and "time_period_right" to define
    the time periods for simulated and observed datasets
  - add tr methods parameters in the section workspace
  - add tr methods selection in the scenario definition
  - add checking for no data case in simulated and observed discharge methods

### Version 2.0.4 [2022-12-12]

- APP: app_flomart_main.py

  - Modification of the function computing the relation between Q and T for the selection of the hazard map.
    One unique function is used (cmp_tr_general), instead of the two functions of previous versions (one for linear and one for exponential relation).
    added of package scipy.interpolate for function interp1d. For instance, each case study has its own relation (and hard-coded defined parameters):
    Foglia, Chienti (Marche) and Entella (Liguria) are implemented. For Liguria domain the variables section_discharge_idx and self.correction_discharge_factor
    are still used, while for Marche domains they are not. Im the future versions this self.correction_discharge_factor (which is hardcoded now) must be put
    on the input configuration files.
  - Managed the problem of maps with 0 and NaN. In particular to linearly interpolate the values of the null map and the minimum map of the abacus.

- PREPROCESSING:

  - final version of matlab preprocessing main script (app_flomart_preprocessing.m)
  - added python script (merging_and_compress_rasters.py) for merging and compress the rasters of the abacus, when needed.
  - added matlab script (test_sections_indexes_continuum.m) for testing the correct sections indexes of continuum.

- CONFIGURATION FILES:

  - added configuration and bash files for operational use in Marche domain (Chienti river) with ECMWF forecasting chain:
    app_flomart_configuration_nwp_ecmwf0100_realtime_CHIENTI.json,
    app_flomart_manager_nwp_ecmwf0100_realtime_CHIENTI.sh,
    app_flomart_transfer_nwp_ecmwf0100_realtime_CHIENTI.json,

### Version 2.0.3 [2022-08-01]

- APP: app_flomart_main.py

  - Bugs fixing for reading geographical file in different type and format (mat, hdf5).
  - Bugs fixing for managing settings parameters.
  - Bugs fixing for reading dynamic files in json and mat format.

### Version 2.0.2 [2022-07-28]

- APP: app_flomart_preprocessing.m

  - updated preprocessing matlab script (new save of info_{domainname}.mat)
  - computation of drainage areas (in km2) and epsg code
  - add of possibility to generate Qindex variable from continuum outputs.

- APP: example_generation_flood_map.m

  - add preprocessing script matlab to test flomart (the operational generation of realtime flood map from the abacus)

- APP: Continuum_getMap_NC.m

  - add preprocessing script matlab to read netcf continuum outputs (for the computation of Qindex).

- APP: driver_data_io_destination.py

  - bug corrected in inputs of function self.compute_scenario_discharge() and self.compute_scenario_tr()

### Version 2.0.1 [2022-07-15]

- APP: app_flomart_configuration_deterministic_example_simulated_FOGLIA.json

  - Add of configuration file for Foglia River case study.

- APP: driver_data_io_destination.py

  - Modification to read all epsg through domain_epsg_code (info passed directly from .mat file) in order to plot png and tiff.

- APP: app_flomart_main/driver_data_io_source.py, app_flomart_main/driver_type_io.py

  - (DriverType class) modification in order to add variables_names=self.variables_obs or self.variables_sim

### Version 2.0.0 [2022-07-05]

- APP: app_flomart_main.py

  - Operational release and refactoring of scripts and procedures

- APP: app_flomart_preprocessing.m

  - Preprocessing tools to prepare data

### Version 1.9.1 [2022-02-28]

- APP: app_flood_scenario_main.py

  - Bugs fixing for the weighted scenarios part

### Version 1.9.0 [2022-02-23]

- APP: app_flood_scenario_main.py

  - Bugs fixing and code updating based on pre-operational release

### Version 1.8.0 [2022-02-01]

- APP: app_flood_scenario_main.py

  - Pre-operational release

### Version 1.7.0 [2021-10-05]

- APP: app_flood_scenario_main.py

  - Generic release for correcting bugs and managing the empty datasets for obs/mod discharges

### Version 1.6.0 [2021-05-15]

- APP: app_flood_scenario_main.py

  - Generic release for updating the tools and the modules

### Version 1.5.0 [2021-04-12]

- APP: app_flood_scenario_main.py

  - Generic release for fixing unexpected bugs

### Version 1.4.0 [2021-03-19]

- APP: app_flood_scenario_main.py

  - Generic release for fixing unexpected bugs

### Version 1.3.0 [2021-02-02]

- APP: app_flood_scenario_main.py

  - Generic release for fixing unexpected bugs

### Version 1.2.0 [2020-12-14]

- APP: app_flood_scenario_main.py

  - Test release for testing the tools and the modules

### Version 1.1.0 [2020-11-25]

- APP: app_flood_scenario_main.py

  - Generic release for including methods, apps and tools of the previous experimental library (from MatLab scripts)

### Version 1.0.0 [2020-05-22]

- APP: app_flood_scenario_main.py

  - Start development and configuration of flood scenario application
  - Python 3
