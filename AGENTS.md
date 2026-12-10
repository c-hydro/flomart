# FloMart repository guide

## Repository layout

- `app_flomart_main/` contains the operational flood scenario model.
- `app_flomart_preprocessing/` contains the hydraulic preprocessing tools.
- `app_flomart_assignment_areas/` builds the Python assignment areas with its dedicated
  `flomart-aa` Conda environment. Create it from the repository root with
  `./setup_conda_flomart_assignement_areas.sh`.
- `app_flomart_geo/` contains waterways, hazard gaps, hazard tiles, hazard
  abacus, and quantiles. The tools for geographic conversion and section
  management live in `app_flomart_geo/tools/`. Shared Geo code belongs in
  `app_flomart_geo/utils/`. Published workflow figures live in `docs/images/`.
- `docs/` contains the Sphinx user guide. `.readthedocs.yaml` configures the
  hosted build.

## Geo settings and launchers

- Keep each application's JSON self-contained. Set `domain`, file locations,
  layer order, return periods, and application parameters in JSON. Resolve
  relative paths from the selected JSON file's directory.
- For gap filling, use downstream-to-upstream tile order and select matching
  return periods in waterways, gaps, and tiles. Keep gap geometry and bank
  limits in the gaps settings. Configure fill methods in the tiles settings.
  A source-only mosaic runs tiles without the `auxiliary` settings.
- Use the waterways launcher as the template for new Geo launchers. Preserve
  its script metadata, comment separators, environment check, command log,
  and start and end messages.
- Run Geo applications with the shared `flomart-geo` Conda environment from
  `setup_conda_flomart_geo.sh`. Set `FLOMART_GEO_PREFIX` for a custom prefix.
  Keep local datasets, generated rasters, and environment directories out of
  commits.

## Documentation and checks

- Run the documented launcher commands from the repository root. Start with
  `--help` or the waterways `--bbox-only` preview when checking configuration.
  Use temporary destinations for processing checks that would overwrite maps.
- Build the docs with `python -m sphinx -W --keep-going -b html docs docs/_build/html`
  after installing `docs/requirements.txt`.
- Track the FloMart application release in `CHANGELOG.md` and the Sphinx
  documentation release in `docs/conf.py` and `docs/release-notes.rst`. Keep
  their README badges aligned with those files.
