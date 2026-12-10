#!/usr/bin/env python3
"""FLOMART - FLOod MAp in Real Time - Convert geographic info MAT files to NetCDF4."""

# ----------------------------------------------------------------------------------------------------------------------
# libraries
import argparse
import json
import logging
from pathlib import Path
import sys
from time import perf_counter

if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[3]))

from app_flomart_geo.utils.info_netcdf import convert_mat_to_netcdf
from app_flomart_geo.utils.project import domain_fields, output_path, relative_path
from rasterio.errors import RasterioError

DEFAULT_CONFIG = Path(__file__).with_name("app_flomart_info_metauro.json")
LOG = logging.getLogger(__name__)
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# read the domain and file locations from the application settings
def run(config_path, *, overwrite=False):
    config = json.loads(config_path.read_text(encoding="utf-8"))
    fields = domain_fields(config)
    if "domain" not in fields:
        raise ValueError("The settings must define a domain")
    source = config["source"]
    source_directory = relative_path(config_path, source["file_directory"], fields)
    source_path = (source_directory / source["file_layers"].format(**fields)).resolve()
    destination = config["destination"]
    destination_directory = relative_path(config_path, destination["file_directory"], fields)
    destination_path = output_path(destination_directory, destination["file_layers"], (".nc",), **fields)

    LOG.info(" --> Convert %s to %s", source_path, destination_path)
    convert_mat_to_netcdf(
        source_path, destination_path, domain=fields["domain"],
        row_order=config.get("parameters", {}).get("raster_row_order", "north_to_south"),
        overwrite=overwrite,
    )
    LOG.info(" --> Convert geographic info ... DONE")
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# main
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG, help="Path to application settings JSON")
    parser.add_argument("--overwrite", action="store_true", help="Replace the existing NetCDF output")
    args = parser.parse_args()

    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    time_start = perf_counter()
    LOG.info("FLOMART - Convert geographic info from MATLAB to NetCDF4")
    LOG.info("START ...")
    try:
        run(args.config, overwrite=args.overwrite)
    except (OSError, KeyError, TypeError, ValueError, NotImplementedError, RasterioError) as error:
        parser.exit(1, f"Info conversion failed: {error}\n")
    finally:
        LOG.info("Elapsed time for tools conversion ... %.2f seconds", perf_counter() - time_start)
    LOG.info(" ... END")
# ----------------------------------------------------------------------------------------------------------------------


if __name__ == "__main__":
    main()
