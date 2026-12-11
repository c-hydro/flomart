<h1 align="center">
  <img src="docs/logo/logo.png" alt="FloMart, a discharge hydrograph flowing into a flood map" width="460">
</h1>

[![FloMart version 2.3.5](.github/badges/flomart-version.svg)](CHANGELOG.md)
[![Assignment Areas version 0.1.0](.github/badges/assignment-areas-version.svg)](https://github.com/c-hydro/flomart/tree/assignment_area/0.1.0)
[![Documentation version 0.5.1](.github/badges/docs-version.svg)](docs/release-notes.rst)
[![Read the Docs](.github/badges/read-the-docs.svg)](https://flomart.readthedocs.io/en/latest/index.html)
[![Cite FloMart](.github/badges/citation.svg)](CITATION.cff)
[![EUPL 1.2 license](.github/badges/license.svg)](LICENSE.md)

FloMart generates flood scenarios by combining forecast or observed
discharge with precomputed water-depth maps. It is part of the CIMA
Hydrology and Hydraulics Flood-PROOFS modelling system.

## Run the workflow

Run the commands from the repository root. Several examples refer to
a sibling data directory named ``flomart-ws``. Adjust archive and raster
paths for your installation.

| Procedure | What it produces | Guide |
| --- | --- | --- |
| Geo / Waterways | OpenStreetMap waterway lines | [Waterways guide](docs/geo/waterways.rst) |
| Geo / Hazard | Gap geometry, merged depth tiles, and the abacus | [Hazard guides](docs/geo/hazard/index.rst) |
| Geo / Quantiles | Regional discharge CSV sampled at the selected control sections | [Quantiles guide](docs/geo/quantiles.rst) |
| Geo / Tools / Convert Info | Georeferenced assignment-area raster and section metadata in NetCDF4 | [Conversion guide](docs/geo/tools/convert_info.rst) |
| Geo / Tools / Manage Sections | Hydraulic section JSON for MAIN, or section masks and channel diagnostics | [Section guide](docs/geo/tools/manage_sections.rst) |
| Assignment Areas | Hydraulic assignment grid, ``info_<domain>.mat``, and selected-section metadata | [Assignment Areas](app_flomart_assignment_areas/README.md), [manual](docs/areas/index.rst) |
| Application | Flood scenario GeoTIFF, section summary, and time series | [MAIN](app_flomart_main/README.md), [application guide](docs/application/index.rst) |

Set up the environment for the stage you plan to run.

```bash
./setup_conda_flomart_geo.sh
./setup_conda_flomart_assignement_areas.sh
./setup_conda_flomart_model.sh
```

See [Getting started](docs/getting-started.rst) for install locations
and the handoff between procedures.

The [operational launcher example](docs/application/operational.rst)
shows how to select a UTC forecast cycle, run FloMart, and transfer the
resulting flood scenarios.

## Worked examples

- [Chienti](docs/examples/chienti.rst) shows the archived three-subdomain abacus, control sections, and November 2013 scenarios.
- [Misa](docs/examples/misa.rst) follows manual section selection, outlet rectangles, and an archived ECMWF0100 run.
- [Foglia](docs/examples/foglia.rst) follows the reference hazard layers, section diagnostics, and the November 2013 hydrographs and scenario.
- [Metauro](docs/examples/metauro.rst) follows the hydraulic tile joins, hazard abacus, HAND and assignment areas, NetCDF export, regional discharge quantiles, and forecast execution.
- [Entella](docs/examples/entella.rst) covers mixed and observed discharge inputs and the November 2014 flood scenario from Carasco to Chiavari and Lavagna.
- [Roja](docs/examples/roja.rst) covers section-specific discharge curves and the October 2020 Storm Alex forecasts at Ventimiglia, including the comparison with estimated flood extents.

## Build the manual

Read the [manual on Read the Docs](https://flomart.readthedocs.io/en/latest/index.html)
or build it locally with the pinned Sphinx version.

```bash
python -m pip install -r docs/requirements.txt
python -m sphinx -W --keep-going -b html docs docs/_build/html
```

The guide includes the workflow and relevant figures from the original
manual. Its images are stored in [docs/images](docs/images/).

## Project information

[Authors](AUTHORS.md) · [Citation](CITATION.cff) · [Changelog](CHANGELOG.md) ·
[License](LICENSE.md) · [Code owners](CODEOWNERS.md)
