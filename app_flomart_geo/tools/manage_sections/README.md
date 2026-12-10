# Manage Sections

Choose the settings for the result you need. Run the following commands
from the repository root.

## Hydraulic JSON for MAIN

Run [Assignment Areas](../../../app_flomart_assignment_areas/README.md) to
prepare the selected sections and matching MAT. Use the Geo environment
to follow the Continuum pointers and write upstream and downstream
links in the hydraulic JSON.

```bash
env -u PROJ_LIB -u PROJ_DATA ../.conda/flomart-geo/bin/python \
  app_flomart_geo/tools/manage_sections/app_flomart_manage_sections_main.py \
  -settings_file app_flomart_geo/tools/manage_sections/app_flomart_info_assignment_metauro_example.json
```

The Metauro settings write ``info_Metauro.json`` beside
``info_Metauro.mat`` under ``assignment_areas_data/Metauro``. Add
``--overwrite`` to rebuild it. Paths in this settings mode are relative
to the JSON. Configure ``observed_sections`` when using observations.

## Catchment and channel diagnostics

Use the [Metauro raster settings](app_flomart_info_metauro_example.json)
or the [Foglia settings](app_flomart_info_foglia_example.json) to
calculate catchment masks, channel networks, and an updated diagnostic
CSV from the terrain and section registry. The selected basin is set
by ``parameters.section_domain``.

```bash
conda create -p .conda/flomart-tools -c conda-forge \
  python=3.11 pandas gdal geopandas pysheds rasterio xarray matplotlib-base
env -u PROJ_LIB -u PROJ_DATA .conda/flomart-tools/bin/python \
  app_flomart_geo/tools/manage_sections/app_flomart_manage_sections_main.py \
  -settings_file app_flomart_geo/tools/manage_sections/app_flomart_info_metauro_example.json
```

See the [Manage Sections manual](../../../docs/geo/tools/manage_sections.rst) for QGIS checks and
the input requirements for both procedures.
