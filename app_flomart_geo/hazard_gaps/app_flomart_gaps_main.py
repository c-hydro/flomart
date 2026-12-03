#!/usr/bin/env python3
"""
FLOMART - FLOod MAp in Real Time - Prepare the OSM network, reference points and gap masks.

__date__ = '20261202'
__version__ = '1.0.0'
__author__ =
        'Fabio Delogu (fabio.delogu@cimafoundation.org)'

__library__ = 'flomart'

General command line:
python app_flomart_main.py --config configuration.json

Version(s):
20261202 (1.0.0) --> Beta release of creating waterways layer
"""

# ----------------------------------------------------------------------------------------------------------------------
# libraries
import argparse
from contextlib import ExitStack
import hashlib
import json
import logging
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np
import rasterio
from rasterio.enums import Resampling
from rasterio.transform import array_bounds
from rasterio.warp import transform_bounds
from rasterio.windows import intersect, intersection

if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from app_flomart_geo.utils.depth_grid import open_tiles, output_grid, relative_slices
from app_flomart_geo.utils.gap_fill import gap_settings, geometry_signature, prepare_gap
from app_flomart_geo.utils.project import (PREPARED_MASK_VERSION, positive, prepared_paths, publish, read_project, require_source_files,
                                    river_settings, serial_grid, source_inputs)
from app_flomart_geo.utils.river_network import (ATTRIBUTION, OsmRiverNetwork, clip_line, load_osm_network,
                                          write_osm_network)

# default configuration
DEFAULT_CONFIG = Path(__file__).with_name("app_flomart_gaps_metauro.json")
LOG = logging.getLogger(__name__)
# ----------------------------------------------------------------------------------------------------------------------

# ----------------------------------------------------------------------------------------------------------------------
# method to write the labeled gap mask
def write_zones(path, grid, zones, preparation_id, belt_pixels):

    # Define a tiled raster with enough values to label every gap.
    profile = dict(driver="GTiff", count=1, dtype="uint8" if len(zones) <= 255 else "uint16",
                   nodata=0, tiled=True, blockxsize=512, blockysize=512, compress="deflate",
                   BIGTIFF="IF_SAFER")
    counts = dict.fromkeys((gap.key for gap, *_ in zones), 0)
    overlap_counts = counts.copy()

    # Assign labels block by block. The first gap keeps overlapping cells.
    with rasterio.open(path, "w", **grid, **profile) as output:
        output.set_band_description(1, "Prepared gap mask (values identify the gap)")
        for _, window in output.block_windows(1):
            block = np.zeros((int(window.height), int(window.width)), dtype=profile["dtype"])
            for label, (gap, area, mask, missing, _, _) in enumerate(zones, 1):
                if intersect(window, area):
                    overlap = intersection(window, area)
                    target = block[relative_slices(overlap, window)]
                    span = relative_slices(overlap, area)
                    selected = mask[span] & (target == 0)
                    target[selected] = label
                    counts[gap.key] += int(np.count_nonzero(selected & missing[span]))
                    overlap_counts[gap.key] += int(np.count_nonzero(selected & ~missing[span]))
            if block.any():
                output.write(block, 1, window=window)

        # Add display overviews and record the label and pixel count of each gap.
        factors = [factor for factor in (2, 4, 8, 16, 32, 64) if factor < min(output.shape)]
        if factors and (sum(counts.values()) or sum(overlap_counts.values())):
            output.build_overviews(factors, Resampling.mode)
        if profile["dtype"] == "uint8":
            colors = [(231, 91, 24, 255), (27, 161, 133, 255), (170, 102, 222, 255)]
            output.write_colormap(1, {0: (0, 0, 0, 0), **{
                label: colors[(label - 1) % len(colors)] for label in range(1, len(zones) + 1)}})
        output.update_tags(PREPARATION_ID=preparation_id, BELT_PIXELS=belt_pixels,
                           GAP_LABELS=json.dumps({gap.key: label for label, (gap, *_) in enumerate(zones, 1)}),
                           GAP_COUNTS=json.dumps(counts), GAP_OVERLAP_COUNTS=json.dumps(overlap_counts),
                           ATTRIBUTION=ATTRIBUTION)

    return counts, overlap_counts
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# method to build datasets
def build(config_path, selected_times, overwrite):

    # ------------------------------------------------------------------------------------------------------------------
    # COMMON SECTION
    LOG.info(" --> Get settings ... ")
    config, cases = read_project(config_path, selected_times)
    LOG.info(" --> Get settings ... DONE")
    # ------------------------------------------------------------------------------------------------------------------

    # ------------------------------------------------------------------------------------------------------------------
    # SOURCE SECTION
    LOG.info(" --> Define source datasets ... ")
    require_source_files(cases)
    LOG.info(" --> Define source datasets ... DONE")
    # ------------------------------------------------------------------------------------------------------------------

    # ------------------------------------------------------------------------------------------------------------------
    # PARAMETERS SECTION
    LOG.info(" --> Define parameters ... ")
    parameters = config["parameters"]
    belt_pixels = parameters.get("belt_pixels", 3)
    fill_edge_gaps = parameters.get("fill_edge_gaps", True)
    fill_inside_mask = parameters.get("fill_inside_mask", False)
    fill_pixels_rows = parameters.get("fill_pixels_rows", 2)
    fill_pixels_cols = parameters.get("fill_pixels_cols", 3)
    if type(belt_pixels) is not int or belt_pixels < 0:
        raise ValueError("belt_pixels must be a nonnegative integer")
    if type(fill_edge_gaps) is not bool:
        raise ValueError("fill_edge_gaps must be true or false")
    if type(fill_inside_mask) is not bool:
        raise ValueError("fill_inside_mask must be true or false")
    if any(type(size) is not int or size < 1 for size in (fill_pixels_rows, fill_pixels_cols)):
        raise ValueError("fill_pixels_rows and fill_pixels_cols must be positive integers")
    hole_limits = (fill_pixels_rows, fill_pixels_cols) if fill_inside_mask else None
    LOG.info(" --> Define parameters ... DONE")
    # ------------------------------------------------------------------------------------------------------------------

    # ------------------------------------------------------------------------------------------------------------------
    # WATERWAYS SECTION
    LOG.info(" --> Define waterways input ... ")
    source, river_name = river_settings(config_path, config)
    if not source.is_file():
        raise FileNotFoundError(f"Missing waterways extract {source}. Run the waterways app for this prepare configuration.")
    source_hash = hashlib.sha256(source.read_bytes()).hexdigest()
    LOG.info(" --> Define waterways input ... DONE")
    # ------------------------------------------------------------------------------------------------------------------

    # ------------------------------------------------------------------------------------------------------------------
    # DESTINATION SECTION
    LOG.info(" --> Define destination datasets ... ")
    resolution = positive(parameters["resolution_m"], "parameters.resolution_m")
    targets = [prepared_paths(config_path, config, time) for time, _, _ in cases]
    reserved = [target for pair in targets for target in pair]
    inputs = {path for _, _, files in cases for path in files} | {source, config_path.resolve()}
    if len(set(reserved)) != len(reserved) or set(reserved) & inputs:
        raise ValueError("Network outputs must be distinct from each other and the inputs")
    for target in reserved:
        if target.exists() and (not target.is_file() or not overwrite):
            raise FileExistsError(f"{target} already exists. Use --overwrite to rebuild it.")
    LOG.info(" --> Define destination datasets ... DONE")
    # ------------------------------------------------------------------------------------------------------------------

    # ------------------------------------------------------------------------------------------------------------------
    # iterate over case(s)
    for (time, order, files), outputs in zip(cases, targets):

        # --------------------------------------------------------------------------------------------------------------
        # GEOGRAPHICAL INFORMATION SECTION
        LOG.info(" --> Organize geographical info for Q%s ... ", time)
        grid, input_bbox = output_grid(files, resolution)
        bbox = array_bounds(grid["height"], grid["width"], grid["transform"])
        LOG.info(" ::: Q%s source layer bbox (min x, min y, max x, max y) in %s: %s", time, grid["crs"], input_bbox)
        source_network = load_osm_network(source, grid, river_name)
        network = OsmRiverNetwork(
            tuple((piece, code) for line, code in source_network.ways for piece in clip_line(line, bbox)),
            tuple(piece for line in source_network.routes for piece in clip_line(line, bbox)),
            source_network.source_files)
        if not network.routes:
            raise ValueError(f"No directed OSM river reaches intersect the Q{time} layer bounding box")
        LOG.info(" --> Organize geographical info for Q%s ... DONE", time)
        # --------------------------------------------------------------------------------------------------------------

        # --------------------------------------------------------------------------------------------------------------
        # GAP MASK SECTION
        LOG.info(" --> Prepare gap masks for Q%s ... ", time)
        gaps = gap_settings(config.get("gaps", {}), order)
        input_records = source_inputs(files)
        signature = geometry_signature(files, gaps, inputs=input_records)
        with ExitStack() as stack:
            tiles = open_tiles(stack, files, grid)
            zones = [(gap, *prepare_gap(gap, tiles, grid, network, fill_edge_gaps, belt_pixels, hole_limits))
                     for gap in gaps]
        LOG.info(" --> Prepare gap masks for Q%s ... DONE", time)
        # --------------------------------------------------------------------------------------------------------------

        # --------------------------------------------------------------------------------------------------------------
        # DESTINATION SECTION [DUMP]
        LOG.info(" --> Dump gap datasets for Q%s ... ", time)

        # Record the inputs and settings used to build the mask for merge.
        preparation_id = hashlib.sha256(
            json.dumps([PREPARED_MASK_VERSION, signature, source_hash, river_name, serial_grid(grid),
                        belt_pixels, fill_edge_gaps, hole_limits], sort_keys=True).encode()).hexdigest()
        metadata = {
            "version": PREPARED_MASK_VERSION, "time": time, "input_bbox": list(input_bbox), "bbox": list(bbox),
            "bbox_wgs84": list(transform_bounds(grid["crs"], "EPSG:4326", *bbox)),
            "grid": serial_grid(grid), "source_files": list(network.source_files), "source_sha256": source_hash,
            "river_name": river_name, "attribution": ATTRIBUTION,
            "preparation_id": preparation_id, "geometry_signature": signature,
            "source_inputs": input_records,
            "belt_pixels": belt_pixels, "fill_edge_gaps": fill_edge_gaps,
            "fill_inside_mask": fill_inside_mask, "fill_pixels_rows": fill_pixels_rows,
            "fill_pixels_cols": fill_pixels_cols,
            "zones": {gap.key: {"label": label, "max_gap_m": gap.max_gap_m, **geometry}
                      for label, (gap, _, _, _, geometry, _) in enumerate(zones, 1)},
        }

        # Stage each product on its destination filesystem. Publish the manifest last.
        with ExitStack() as stack:
            staging = {}
            for directory in dict.fromkeys(path.parent for path in outputs):
                directory.mkdir(parents=True, exist_ok=True)
                staging[directory] = Path(stack.enter_context(TemporaryDirectory(prefix=".network-", dir=directory)))
            stage_raster, stage_manifest, stage_mask, stage_points = (
                staging[target.parent] / target.name for target in outputs)
            write_osm_network(stage_raster, network, grid, source_hash)
            counts, overlap_counts = write_zones(stage_mask, grid, zones, preparation_id, belt_pixels)
            metadata["gap_counts"] = counts
            metadata["gap_overlap_counts"] = overlap_counts
            points = [point for _, _, _, _, _, features in zones for point in features]
            stage_points.write_text(json.dumps({"type": "FeatureCollection", "features": points}, indent=2) + "\n",
                                    encoding="utf-8")
            stage_manifest.write_text(json.dumps(metadata, separators=(",", ":")) + "\n", encoding="utf-8")
            raster, manifest, mask_path, points_path = outputs
            publish(stage_raster, raster, overwrite)
            publish(stage_mask, mask_path, overwrite)
            publish(stage_points, points_path, overwrite)
            publish(stage_manifest, manifest, overwrite)

        LOG.info(" ::: Prepared Q%s gap zones with %s missing depth cells and %s valid overlap cells",
                 time, counts, overlap_counts)
        LOG.info(" --> Dump gap datasets for Q%s ... DONE", time)
        # --------------------------------------------------------------------------------------------------------------

    # ------------------------------------------------------------------------------------------------------------------

# ----------------------------------------------------------------------------------------------------------------------

# ----------------------------------------------------------------------------------------------------------------------
# main
def main(default_config=DEFAULT_CONFIG):

    # ------------------------------------------------------------------------------------------------------------------
    # initialize logger
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")

    # describe the algorithm before processing
    LOG.info("FLOMART - Algorithm to gaps preparation")
    LOG.info("START ...")
    # ------------------------------------------------------------------------------------------------------------------

    # ------------------------------------------------------------------------------------------------------------------
    # parse args
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=default_config)
    parser.add_argument("--time", nargs="+", help="Return periods to prepare (default: all configured times)")
    parser.add_argument("--overwrite", action="store_true", help="Rebuild an existing network")
    args = parser.parse_args()
    # ------------------------------------------------------------------------------------------------------------------

    # ------------------------------------------------------------------------------------------------------------------
    # build data
    time_start = perf_counter()
    try:
        build(args.config, args.time, args.overwrite)
    except (OSError, KeyError, TypeError, ValueError, rasterio.errors.RasterioError) as error:
        parser.exit(1, f"River network preparation failed: {error}\n")
    finally:
        time_elapsed = perf_counter() - time_start
    # ------------------------------------------------------------------------------------------------------------------

    # ------------------------------------------------------------------------------------------------------------------
    # describe the algorithm after processing
    LOG.info(" ... END")
    LOG.info("Elapsed time for gap preparation ... %.2f seconds", time_elapsed)
    LOG.info("FLOMART - Algorithm to gaps preparation")
    # ------------------------------------------------------------------------------------------------------------------

# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# algorithm entrypoint
if __name__ == "__main__":
    main()
# ----------------------------------------------------------------------------------------------------------------------
