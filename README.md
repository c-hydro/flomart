# FloMart

[![FloMart version 2.3.0](https://img.shields.io/badge/FloMart-2.3.0-blue)](CHANGELOG.md)
[![Documentation version 0.1.0](https://img.shields.io/badge/docs%20version-0.1.0-blue)](docs/release-notes.rst)
[![Read the Docs build status](https://app.readthedocs.org/projects/flomart/badge/?version=latest)](https://flomart.readthedocs.io/en/latest/)
[![Cite FloMart](https://img.shields.io/badge/citation-CFF-informational)](CITATION.cff)
[![EUPL 1.2 license](https://img.shields.io/badge/license-EUPL--1.2-blue)](LICENSE.md)

FloMart (FLOod MAp in Real Time) generates flood scenarios from discharge data
and precomputed flood hazard maps. It is part of the CIMA Hydrology and
Hydraulics Flood-PROOFS modelling system.

The [FloMart documentation on Read the Docs](https://flomart.readthedocs.io/en/latest/) covers installation, the
Geo hazard-map workflow, and the flood scenario model.

## Applications

* [Flood scenario model](app_flomart_main/) uses observed, modelled, or mixed
  discharge inputs to produce flood scenarios from configured hazard data.
* [Hydraulic preprocessing](app_flomart_preprocessing/) contains the MATLAB
  tools for preparing the inputs used by the flood scenario model.
* [Geo workflow](app_flomart_geo/README.md) prepares water-depth maps and
  interpolates the flood hazard abacus.

## Geo workflow

1. [Waterways](app_flomart_geo/waterways/README.md) downloads OpenStreetMap
   waterways for the extent of the original depth tiles.
2. [Hazard gaps](app_flomart_geo/hazard_gaps/README.md) prepares gap masks
   and river references between neighbouring tiles.
3. [Hazard tiles](app_flomart_geo/hazard_tiles/README.md) mosaics the
   original GeoTIFFs and optionally fills gaps. For a plain mosaic, run tiles
   directly with the source-only configuration.
4. [Hazard abacus](app_flomart_geo/hazard_abacus/README.md) interpolates
   depth maps for return periods between the supplied nominal maps. It also
   includes a workflow for comparing Python and MATLAB outputs.

From the repository root, create the shared Conda environment.

```bash
./setup_conda_flomart_geo.sh
```

The setup script uses [environment_geo.yml](environment_geo.yml) and places
the environment in `../.conda/flomart-geo` by default. To use a custom
location, set `FLOMART_GEO_PREFIX` for setup and for the launchers.
The Geo workflow README explains how to set up the Metauro example, select
the return periods in JSON, and run each stage.

The flood scenario model has its own
[environment setup script](setup_flomart_system_conda_python.sh) and input
configuration examples in its application directory.

## Project information

See the [authors](AUTHORS.md), [changelog](CHANGELOG.md),
[license](LICENSE.md), and [code owners](CODEOWNERS.md).
