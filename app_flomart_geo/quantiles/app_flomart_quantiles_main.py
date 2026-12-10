#!/usr/bin/env python3
"""FLOMART - FLOod MAp in Real Time - Extract regional discharge quantiles at sections."""

# ----------------------------------------------------------------------------------------------------------------------
# libraries
import argparse
import csv
import json
import logging
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np
import rasterio
from rasterio.errors import RasterioError
from rasterio.transform import Affine

if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from app_flomart_geo.utils.project import domain_fields, output_path, publish, relative_path

DEFAULT_CONFIG = Path(__file__).with_name("app_flomart_quantiles_metauro.json")
LOG = logging.getLogger(__name__)
# ----------------------------------------------------------------------------------------------------------------------


def read_sections(path):
    """Read the north-origin, zero-based cells from the assignment-area section list."""
    sections = {}
    with path.open(encoding="utf-8-sig", newline="") as source:
        reader = csv.DictReader(source)
        if not {"name", "row", "column"}.issubset(reader.fieldnames or ()):
            raise ValueError(f"{path} must have name, row and column fields")
        for record in reader:
            name = (record["name"] or "").strip()
            if not name or name in sections:
                raise ValueError(f"{path}: missing or duplicate section name on line {reader.line_num}")
            try:
                sections[name] = (int(record["row"]), int(record["column"]))
            except (TypeError, ValueError) as error:
                raise ValueError(f"{path}: invalid choice-grid cell for {name}") from error
    if not sections:
        raise ValueError(f"No sections in {path}")
    return sections


def extract_quantiles(sections_path, choice_path, maps, *, grid_offset, fallback_cells):
    sections = read_sections(sections_path)
    if fallback_cells.keys() - sections.keys():
        raise ValueError("NoData fallback entries must name sections in the input CSV")
    if (len(grid_offset) != 2 or not all(type(value) in (int, float) and np.isfinite(value)
                                        for value in grid_offset)):
        raise ValueError("quantile_grid_offset_cells must contain a column and row offset")

    locations = [(name, cell) for name, cell in sections.items()]
    for name, fallback in fallback_cells.items():
        cell = (fallback["row"], fallback["column"])
        if any(type(index) is not int for index in cell):
            raise ValueError(f"{name}: fallback row and column must be integers")
        locations.append((name, cell))

    with rasterio.open(choice_path) as choice:
        choice_values = choice.read(1, masked=True).filled(0)
        shape, crs = choice.shape, choice.crs
        # The Marche quantile headers shift the origin by half a cell in each
        # direction. Validate that convention and keep the original array indices.
        transform = choice.transform * Affine.translation(*grid_offset)
    for name, (row, column) in locations:
        if not (0 <= row < shape[0] and 0 <= column < shape[1]) or choice_values[row, column] != 1:
            raise ValueError(f"{name}: ({row}, {column}) is not a channel cell on the choice map")

    samples = {cell: [] for _, cell in locations}
    # Esri ASCII quantiles contain decimal values that should survive CSV export.
    with rasterio.Env(AAIGRID_DATATYPE="Float64"):
        for time, path in maps.items():
            with rasterio.open(path) as quantile:
                if (quantile.count != 1 or quantile.shape != shape
                        or not quantile.transform.almost_equals(transform, precision=1e-8)
                        or (quantile.crs is not None and crs is not None and quantile.crs != crs)):
                    raise ValueError(f"T{time}: {path} does not match the configured choice-grid layout")
                values = quantile.read(1, masked=True)
                for cell, series in samples.items():
                    sample = values[cell]
                    series.append(None if np.ma.is_masked(sample) or not np.isfinite(sample) else float(sample))

    for name, cell in sections.items():
        series = samples[cell]
        if None in series and name in fallback_cells:
            fallback = fallback_cells[name]
            alternate = (fallback["row"], fallback["column"])
            series = samples[alternate]
            LOG.warning("%s: selected cell %s has NoData. Used fallback cell %s for the full series.",
                        name, cell, alternate)
        if None in series:
            missing = ", ".join(str(time) for time, value in zip(maps, series) if value is None)
            raise ValueError(f"{name}: no quantile values for return periods {missing}")
        yield (name, *series)


def source_path(config_path, source, fields):
    directory = relative_path(config_path, source["file_directory"], fields)
    return (directory / source["file_layers"].format(**fields)).resolve()


def run(config_path, *, times=None, overwrite=False):
    settings = json.loads(config_path.read_text(encoding="utf-8"))
    fields = domain_fields(settings)
    source = settings["source"]
    quantiles = source["quantiles"]
    available = quantiles["times"]
    if (not isinstance(available, list) or not available
            or any(type(time) is not int or time <= 0 for time in available)
            or len(set(available)) != len(available)):
        raise ValueError("source.quantiles.times must list distinct positive return periods")
    periods = available if times is None else times
    if len(set(periods)) != len(periods) or any(time not in available for time in periods):
        raise ValueError("Select distinct return periods listed in the JSON file")

    sections = source_path(config_path, source["sections"], fields)
    choice = source_path(config_path, source["choice"], fields)
    maps = {time: source_path(config_path, quantiles, dict(fields, T=time)) for time in periods}
    destination = settings["destination"]
    directory = relative_path(config_path, destination["file_directory"], fields)
    output = output_path(directory, destination["file_layers"], (".csv",), **fields)
    if output in (sections, choice, *maps.values()):
        raise ValueError(f"CSV output also names an input file: {output}")
    if output.exists() and not overwrite:
        raise FileExistsError(f"Output already exists: {output}. Use --overwrite to replace it.")

    parameters = settings.get("parameters", {})
    LOG.info(" --> Extract T%s from %d maps for sections in %s",
             ", T".join(map(str, periods)), len(maps), sections)
    rows = list(extract_quantiles(sections, choice, maps,
                                 grid_offset=parameters.get("quantile_grid_offset_cells", (0, 0)),
                                 fallback_cells=parameters.get("nodata_fallback_cells", {})))
    directory.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".quantiles-", dir=directory) as work:
        staged = Path(work) / output.name
        with staged.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(("section_name", *periods))
            for name, *values in rows:
                writer.writerow((name, *(f"{value:.1f}" for value in values)))
        publish(staged, output, overwrite)
    LOG.info(" --> Wrote %d sections to %s", len(rows), output)


# ----------------------------------------------------------------------------------------------------------------------
# main
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG, help="Path to application settings JSON")
    parser.add_argument("--time", type=int, nargs="+", help="Return periods to extract (default: all configured times)")
    parser.add_argument("--overwrite", action="store_true", help="Replace the existing quantile CSV")
    args = parser.parse_args()

    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    start = perf_counter()
    LOG.info("FLOMART - Extract regional discharge quantiles")
    LOG.info("START ...")
    try:
        run(args.config, times=args.time, overwrite=args.overwrite)
    except (OSError, KeyError, TypeError, ValueError, RasterioError) as error:
        parser.exit(1, f"Quantile extraction failed: {error}\n")
    finally:
        LOG.info("Elapsed time for quantile extraction ... %.2f seconds", perf_counter() - start)
    LOG.info(" ... END")
# ----------------------------------------------------------------------------------------------------------------------


if __name__ == "__main__":
    main()
