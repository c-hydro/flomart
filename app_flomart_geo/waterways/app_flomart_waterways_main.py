#!/usr/bin/env python3
"""
FLOMART - FLOod MAp in Real Time - Download the OSM waterways needed by the hazard prepare application

__date__ = '20261202'
__version__ = '1.0.0'
__author__ =
        'Fabio Delogu (fabio.delogu@cimafoundation.org)'

__library__ = 'flomart'

General command line:
python app_flomart_main.py --config configuration.json -

Version(s):
20261202 (1.0.0) --> Beta release of creating waterways layer
"""

# ----------------------------------------------------------------------------------------------------------------------
# libraries
import argparse
from datetime import datetime, timezone
import json
import logging
import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from urllib.parse import urlsplit
from time import perf_counter

import rasterio
from rasterio.transform import array_bounds
from rasterio.warp import transform_bounds

if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from app_flomart_geo.utils.depth_grid import output_grid
from app_flomart_geo.utils.overpass import ENDPOINTS, fetch_waterways, waterway_query
from app_flomart_geo.utils.project import domain_fields, positive, publish, read_cases, relative_path, require_source_files
from app_flomart_geo.utils.river_network import ATTRIBUTION, clip_line, load_osm_network

# default configuration
DEFAULT_CONFIG = Path(__file__).with_name("app_flomart_waterways_metauro.json")
LOG = logging.getLogger(__name__)
# ----------------------------------------------------------------------------------------------------------------------

# ----------------------------------------------------------------------------------------------------------------------
# method to build datasets
def build(config_path, selected_times, output, bbox_only, overwrite):

    # ------------------------------------------------------------------------------------------------------------------
    ## COMMON SECTION
    # message start
    LOG.info(" --> Get settings ... ")
    # get settings
    settings = json.loads(config_path.read_text(encoding="utf-8"))

    # get main fields
    domain = settings["domain"]
    geo = settings["geo"]
    source = settings["source"]
    destination = settings["destination"]
    parameters = settings["parameters"]

    # message end
    LOG.info(" --> Get settings ... DONE")
    # ------------------------------------------------------------------------------------------------------------------


    fields = domain_fields(settings)
    # ------------------------------------------------------------------------------------------------------------------
    # SOURCE SECTION
    # message start
    LOG.info(" --> Define source datasets ... ")

    # organize cases
    sources_cases = read_cases(config_path, {
        "domain": domain,
        "input_directory": source["file_directory"],
        "layers": source["file_layers"], "order": source["order"], "times": source["times"],
    }, selected_times)
    if not sources_cases:
        raise ValueError("Configure at least one nominal return period")

    # check if all cases are available
    require_source_files(sources_cases)
    # define source case
    source_files = {path for _, _, files in sources_cases for path in files}

    # message end
    LOG.info(" --> Define source datasets ... DONE")
    # ------------------------------------------------------------------------------------------------------------------

    # ------------------------------------------------------------------------------------------------------------------
    ## DESTINATION SECTION
    # message start
    LOG.info(" --> Define destination datasets ... ")

    # define destination file(s)
    destination_directory = relative_path(config_path, destination["file_directory"], fields)
    destination_layers = destination["file_layers"].format(**fields)
    destination_files = (destination_directory / destination_layers if output is None else output.expanduser()).resolve()

    # check destination files
    if destination_files.suffix.lower() != ".json" or destination_files in {config_path.resolve(), *source_files}:
        raise ValueError("Choose a JSON output path distinct from the input rasters and configuration")
    if not bbox_only and destination_files.exists() and (not destination_files.is_file() or not overwrite):
        raise FileExistsError(f"{destination_files} already exists. Use --overwrite or choose another output.")

    # message end
    LOG.info(" --> Define destination datasets ... DONE")
    # ------------------------------------------------------------------------------------------------------------------

    # ------------------------------------------------------------------------------------------------------------------
    ## PARAMETERS SECTION
    # message start
    LOG.info(" --> Define parameters ... ")
    # but buffer in meters
    buffer_m = parameters.get("buffer_m", 0)
    if type(buffer_m) not in (int, float) or not math.isfinite(buffer_m) or buffer_m < 0:
        raise ValueError("buffer_m must be a nonnegative number")
    # get timeout in seconds (for downloading)
    timeout = parameters.get("timeout_s", 35)
    if type(timeout) is not int or timeout <= 0:
        raise ValueError("timeout_s must be a positive integer")
    # get endpoints
    endpoints = geo.get("endpoints", ENDPOINTS)
    if not isinstance(endpoints, (list, tuple)) or not endpoints:
        raise ValueError("endpoints must be a nonempty list of Overpass URLs")
    for endpoint in endpoints:
        if not isinstance(endpoint, str):
            raise ValueError(f"Invalid Overpass endpoint URL: {endpoint!r}")
        url = urlsplit(endpoint)
        if url.scheme not in ("https", "http") or not url.netloc or url.query or url.fragment:
            raise ValueError(f"Invalid Overpass endpoint URL: {endpoint!r}")
    # get resolution
    resolution = positive(parameters["resolution_m"], "parameters.resolution_m")
    # message end
    LOG.info(" --> Define parameters ... DONE")
    # ------------------------------------------------------------------------------------------------------------------

    # ------------------------------------------------------------------------------------------------------------------
    # message start
    LOG.info(" --> Organize geographical info ... ")

    # get bounds (based on source files)
    grids = []
    for time, _, files in sources_cases:
        grid, _ = output_grid(files, resolution)
        bounds = array_bounds(grid["height"], grid["width"], grid["transform"])
        grids.append((time, grid, bounds))
    # get crs
    crs = grids[0][1]["crs"]
    if any(grid["crs"] != crs for _, grid, _ in grids):
        raise ValueError("All selected periods must share a projected CRS")
    # compute padding
    padding = buffer_m / crs.linear_units_factor[1]

    # manage bbox
    west, south, east, north = transform_bounds(
        crs, "EPSG:4326",
        min(box[0] for _, _, box in grids) - padding,
        min(box[1] for _, _, box in grids) - padding,
        max(box[2] for _, _, box in grids) + padding,
        max(box[3] for _, _, box in grids) + padding,
        densify_pts=21,
    )
    # manage bounds
    bounds = (west, south, east, north)

    # message end
    LOG.info(" --> Organize geographical info ... DONE")
    # ------------------------------------------------------------------------------------------------------------------

    # ------------------------------------------------------------------------------------------------------------------
    ## WATERWAYS SECTION [GET]
    # message start
    LOG.info(" --> Get waterways info ... ")
    # create query
    ww_query = waterway_query(bounds, timeout)
    # define extent
    ww_extent = {"domain": domain,
        "return_periods": [time for time, _, _ in grids],
        "buffer_m": buffer_m, "bounding_box": bounds,
    }
    if bbox_only:
        print(json.dumps({**ww_extent, "output": str(destination_files), "query": ww_query}, indent=2))
        return
    # message bounds
    LOG.info(" ::: WGS84 bounds (west, south, east, north): %s", bounds)

    # fetch waterways
    ww_data, ww_endpoint = fetch_waterways(ww_query, endpoints, timeout)
    ww_data.update(ww_extent, source=ww_endpoint, downloaded_at=datetime.now(timezone.utc).isoformat(),
                copyright=ATTRIBUTION, license="https://opendatacommons.org/licenses/odbl/",
                attribution="https://www.openstreetmap.org/copyright")
    # message end
    LOG.info(" --> Get waterways info ... DONE ")
    # ------------------------------------------------------------------------------------------------------------------

    # ------------------------------------------------------------------------------------------------------------------
    ## WATERWAYS SECTION [DUMP]
    # message start
    LOG.info(" --> Dump waterways info ... ")
    # dump to destination file
    destination_files.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".waterways-", dir=destination_files.parent) as directory:
        stage = Path(directory) / destination_files.name
        with stage.open("w", encoding="utf-8") as file:
            json.dump(ww_data, file, ensure_ascii=False, allow_nan=False)
            file.write("\n")
        # Validate with the same reader and clipping used by prepare before publishing.
        ww_network = load_osm_network(stage, grids[0][1], domain)
        for time, _, box in grids:
            if not any(next(clip_line(route, box), None) is not None for route in ww_network.routes):
                raise ValueError(f"No directed OSM river reaches intersect the Q{time} layer bounding box")
        publish(stage, destination_files, overwrite)

    # message end
    LOG.info(" ::: Wrote %d waterway ways to %s", len(ww_data["elements"]), destination_files)
    LOG.info(" --> Dump waterways info ... DONE")
# ------------------------------------------------------------------------------------------------------------------

#-----------------------------------------------------------------------------------------------------------------------
# main
def main():

    # ------------------------------------------------------------------------------------------------------------------
    # initialize logger
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")

    # describe the algorithm before processing
    LOG.info("FLOMART - Algorithm to waterways preparation")
    LOG.info("START ...")
    # ------------------------------------------------------------------------------------------------------------------

    # ------------------------------------------------------------------------------------------------------------------
    # parse args
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--time", nargs="+", help="Return periods to include (default: all configured periods)")
    parser.add_argument("--output", type=Path, help="Override the configured destination JSON path")
    parser.add_argument("--bbox-only", action="store_true", help="Print the extent and query without downloading")
    parser.add_argument("--overwrite", action="store_true", help="Replace an existing extract after validation")
    args = parser.parse_args()
    # ------------------------------------------------------------------------------------------------------------------

    # ------------------------------------------------------------------------------------------------------------------
    # build data
    time_start = perf_counter()
    try:
        build(args.config, args.time, args.output, args.bbox_only, args.overwrite)
    except (OSError, KeyError, TypeError, ValueError, rasterio.errors.RasterioError) as error:
        parser.exit(1, f"Waterways export failed: {error}\n")
    finally:
        time_elapsed = perf_counter() - time_start
    # ------------------------------------------------------------------------------------------------------------------

    # ------------------------------------------------------------------------------------------------------------------
    # describe the algorithm after processing
    LOG.info(" ... END")
    LOG.info("Elapsed time for waterways preparation ... %.2f seconds", time_elapsed)
    LOG.info("FLOMART - Algorithm to waterways preparation")
    # ------------------------------------------------------------------------------------------------------------------


#-----------------------------------------------------------------------------------------------------------------------

#-----------------------------------------------------------------------------------------------------------------------
# algorithm entrypoint
if __name__ == "__main__":
    main()
# -----------------------------------------------------------------------------------------------------------------------
