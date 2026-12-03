# FloMart

[![FloMart version 2.3.0](.github/badges/flomart-version.svg)](CHANGELOG.md)
[![Assignment Areas version 0.1.0](.github/badges/assignment-areas-version.svg)](https://github.com/c-hydro/flomart/tree/assignment_area/0.1.0)
[![Documentation version 0.2.0](.github/badges/docs-version.svg)](docs/release-notes.rst)
[![Read the Docs](.github/badges/read-the-docs.svg)](https://flomart.readthedocs.io/en/latest/)
[![Cite FloMart](.github/badges/citation.svg)](CITATION.cff)
[![EUPL 1.2 license](.github/badges/license.svg)](LICENSE.md)

FloMart (FLOod MAp in Real Time) generates flood scenarios from discharge data
and precomputed flood hazard maps. It is part of the CIMA Hydrology and
Hydraulics Flood-PROOFS modelling system.

Run the following commands from the repository root.

## flomart-geo

Prepare the water-depth maps used by the flood scenario model.

1. [Waterways](app_flomart_geo/waterways/README.md) downloads OpenStreetMap
   waterways for the extent of the original depth tiles.
2. [Hazard gaps](app_flomart_geo/hazard_gaps/README.md) prepares gap masks
   and river references between neighbouring tiles.
3. [Hazard tiles](app_flomart_geo/hazard_tiles/README.md) merges the depth tiles
   and optionally fills gaps. A source-only mosaic can run directly.
4. [Hazard abacus](app_flomart_geo/hazard_abacus/README.md) keeps the supplied
   nominal maps and generates intermediate periods with the MATLAB-style
   virtual-lake method.

```bash
./setup_conda_flomart_geo.sh
```

The [Geo environment specification](environment_geo.yml) installs to
`../.conda/flomart-geo` by default. Set `FLOMART_GEO_PREFIX` for a custom
path. See the [Geo workflow guide](app_flomart_geo/README.md) for the JSON
settings and commands.

## flomart-assignment_areas

Build monitoring section zones on the hydraulic grid from the Continuum
flow-direction grid, control sections, and a reference hazard raster. The
application writes `info_<domain>.mat`, `AreeCompetenza_<domain>.mat`, the
assignment-area GeoTIFF, and the Q0 depth raster. Use `--check-plots` to save
the figures alongside those files.

```bash
./setup_conda_flomart_assignement_areas.sh
env -u PROJ_LIB -u PROJ_DATA .conda/flomart-aa/bin/python \
  app_flomart_assignment_areas/app_flomart_assignment_areas_main.py \
  --config app_flomart_assignment_areas/configs/metauro.json --check-plots
```

The [Assignment Areas environment specification](environment_aa.yml) installs
to `.conda/flomart-aa` inside the repository by default. Set
`FLOMART_AA_PREFIX` for a custom path. Metauro uses the merged Q500 map,
selects Flood-PROOFS sections within its bounds, and enables HAND for
FoceMetauro. The Metauro configuration can also add manual points and
select automatic channel candidates by drainage area and stable point ID.
The other domains use their original section configurations.
See the [Assignment Areas guide](app_flomart_assignment_areas/README.md).

## flomart-execution

Run the [flood scenario model](app_flomart_main/) using observed, modelled,
or mixed discharge. For your domain, configure the Assignment Areas
`info_<domain>.mat`, the hydraulic section JSON, the hazard abacus and Q0
raster, the discharge sources, and the output paths.

```bash
./setup_conda_flomart_model.sh
env -u PROJ_LIB -u PROJ_DATA ../.conda/flomart-model/bin/python \
  app_flomart_main/app_flomart_main.py \
  -settings_file /path/to/scenario.json -time "YYYY-MM-DD HH:MM"
```

The [model environment specification](environment_model.yml) installs to
`../.conda/flomart-model` by default. Set `FLOMART_MODEL_PREFIX` for a custom
path. The [MATLAB preprocessing tools](app_flomart_preprocessing/) are
available for domains that use the legacy workflow.

## Build the documentation

The [Sphinx guide](docs/index.rst) covers the three workflows. Read the Docs
uses the [build configuration](.readthedocs.yaml) and the separate
[documentation requirements](docs/requirements.txt).

## Project information

See the [authors](AUTHORS.md), [changelog](CHANGELOG.md),
[license](LICENSE.md), and [code owners](CODEOWNERS.md).
