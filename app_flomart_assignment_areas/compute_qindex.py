"""Compute a Qindex MAT grid from daily Continuum discharge snapshots."""

import argparse
import gzip
import logging
import os
import shutil
import tempfile
from datetime import date, timedelta
from pathlib import Path

import numpy as np
from scipy.io import savemat

from lib_utils_grid import SourceGrid

LOG = logging.getLogger(__name__)


def read_discharge(dataset_type, path, variable, shape, row_origin):
    if path.suffix == ".gz":
        with tempfile.NamedTemporaryFile(suffix=".nc") as uncompressed, gzip.open(path, "rb") as source:
            shutil.copyfileobj(source, uncompressed)
            uncompressed.flush()
            with dataset_type(uncompressed.name) as dataset:
                values = discharge_grid(dataset, variable, shape)
    else:
        with dataset_type(path) as dataset:
            values = discharge_grid(dataset, variable, shape)
    return values[::-1] if row_origin == "south" else values


def discharge_grid(dataset, variable, shape):
    values = np.ma.asarray(dataset[variable][:], dtype=float)
    if values.shape == (1, *shape):
        values = values[0]
    if values.shape != shape:
        raise ValueError(f"{variable} shape {values.shape} does not match the source grid {shape}")
    result = values.filled(np.nan)
    result[(result == -9999) | ~np.isfinite(result)] = np.nan
    return result


def compute_qindex(grid, archive, first_year, last_year, hour, variable, row_origin):
    from netCDF4 import Dataset

    if not 1 <= first_year <= last_year <= 9998:
        raise ValueError("Provide an inclusive, ascending range of calendar years")
    if not 0 <= hour <= 23:
        raise ValueError("Snapshot hour must be between 0 and 23")
    shape = SourceGrid.read_raster(grid)[0].shape
    total = np.zeros(shape)
    years = np.zeros(shape, dtype=np.uint16)
    day = timedelta(days=1)
    for year in range(first_year, last_year + 1):
        timestamp = date(year, 1, 1)
        annual_max = np.full(shape, np.nan)
        found = 0
        missing = 0
        while timestamp.year == year:
            folder = archive / f"{timestamp:%Y/%m/%d}"
            filename = folder / f"hmc.output-grid.{timestamp:%Y%m%d}{hour:02d}00.nc"
            compressed = filename.with_suffix(".nc.gz")
            if filename.is_file() or compressed.is_file():
                path = filename if filename.is_file() else compressed
                try:
                    discharge = read_discharge(Dataset, path, variable, shape, row_origin)
                except (OSError, KeyError, ValueError) as error:
                    raise ValueError(f"{path}: {error}") from error
                np.fmax(annual_max, discharge, out=annual_max)
                found += 1
            else:
                missing += 1
            timestamp += day
        LOG.info("%d: %d snapshots read, %d missing", year, found, missing)
        if not np.any(np.isfinite(annual_max)):
            raise ValueError(f"No valid discharge grids found for {year}")
        valid = np.isfinite(annual_max)
        total[valid] += annual_max[valid]
        years += valid
    return np.divide(total, years, out=np.full(shape, np.nan), where=years > 0)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grid", type=Path, required=True, help="Source-grid raster used for dimensions")
    parser.add_argument("--archive", type=Path, required=True, help="Continuum YYYY/MM/DD archive")
    parser.add_argument("--first-year", type=int, required=True)
    parser.add_argument("--last-year", type=int, required=True)
    parser.add_argument("--hour", type=int, default=23)
    parser.add_argument("--variable", default="Discharge")
    parser.add_argument("--row-origin", choices=("south", "north"), default="south",
                        help="Row origin in the NetCDF variables")
    parser.add_argument("--output", type=Path, required=True, help="Destination MAT filename")
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    try:
        if args.output.suffix.lower() != ".mat":
            raise ValueError("--output must end in .mat")
        if args.output.exists():
            raise FileExistsError(f"{args.output} already exists")
        result = compute_qindex(args.grid, args.archive, args.first_year, args.last_year,
                                args.hour, args.variable, args.row_origin)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(dir=args.output.parent) as staged:
            savemat(staged.file, {"a2dQindice": result}, do_compression=True)
            staged.flush()
            os.link(staged.name, args.output)
    except (ImportError, OSError, ValueError) as error:
        parser.exit(1, f"Qindex failed: {error}\n")
    LOG.info("Wrote %s", args.output)


if __name__ == "__main__":
    main()
