#!/usr/bin/env python3
"""FLOMART - FLOod MAp in Real Time - Merge depth tiles with optional gap filling."""

# ----------------------------------------------------------------------------------------------------------------------
# libraries
import argparse
from contextlib import ExitStack
from dataclasses import dataclass
from itertools import product
import json
import logging
import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np
import rasterio
from rasterio.enums import Resampling
from rasterio.windows import Window, intersection, intersect

if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from app_flomart_geo.utils.depth_grid import mosaic_window, open_tiles, output_grid, relative_slices
from app_flomart_geo.utils.gap_fill import gap_settings, geometry_signature, make_patch
from app_flomart_geo.utils.project import (PREPARED_MASK_VERSION, domain_fields, gap_keys, load_prepared_mask, output_path,
                                    positive, prepared_paths, project_cases, publish, read_project, relative_path,
                                    require_source_files, river_settings, source_inputs)
from app_flomart_geo.utils.river_network import ATTRIBUTION

# default configuration
DEFAULT_CONFIG = Path(__file__).with_name("app_flomart_tiles_metauro.json")
METHODS = ("linear", "values_from_upstream", "values_from_downstream", "filling_by_value")
LOG = logging.getLogger(__name__)
DEPTH_NODATA = -3.0
DEPTH_PROFILE = dict(driver="GTiff", count=1, dtype="float32", nodata=DEPTH_NODATA, tiled=True,
                     blockxsize=512, blockysize=512, compress="deflate", predictor=3, BIGTIFF="IF_SAFER")
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# method to write the merged depth, patch, and mask
def write_products(depth_path, patch_path, mask_path, grid, tiles, gaps, zones, metadata):

    # Compute each patch for missing depths inside the prepared mask.
    patches = []
    overlap_counts = metadata.get("gap_overlap_counts", {})
    for gap, method, fill_value in gaps:
        geometry = metadata["zones"][gap.key]
        area = Window(*geometry["window"])
        selected = zones.read(1, window=area) == geometry["label"]
        values, fillable = make_patch(gap, method, geometry, area, selected, tiles, grid, fill_value)
        if np.count_nonzero(selected & ~fillable) != overlap_counts.get(gap.key, 0):
            raise ValueError(f"Gap {gap.key}: the mask overlap does not match the manifest. Run prepare again.")
        if not np.array_equal(np.isfinite(values), fillable):
            raise ValueError(f"Gap {gap.key}: could not fill every missing depth in the mask.")
        patches.append((gap, area, values))

    # Write the mosaic block by block and keep valid depths from the source tiles.
    mask_profile = dict(DEPTH_PROFILE, dtype="uint8", nodata=0, predictor=2)
    counts = dict.fromkeys((gap.key for gap, _, _ in gaps), 0)
    measured = 0
    with (rasterio.open(depth_path, "w", **grid, **DEPTH_PROFILE) as output,
          rasterio.open(patch_path, "w", **grid, **DEPTH_PROFILE) as patch,
          rasterio.open(mask_path, "w", **grid, **mask_profile) as mask):
        output.set_band_description(1, "Maximum water depth")
        patch.set_band_description(1, "Gap-fill depths only")
        mask.set_band_description(1, "Newly filled depth pixels (1)")
        for _, window in output.block_windows(1):
            depth, owner = mosaic_window(tiles, window, output.transform)
            measured += int(np.count_nonzero(owner))
            fill = np.full(depth.shape, np.nan, dtype=np.float32)
            for gap, area, values in patches:
                if intersect(window, area):
                    overlap = intersection(window, area)
                    view = relative_slices(overlap, window)
                    target = fill[view]
                    estimates = values[relative_slices(overlap, area)]
                    use = (owner[view] == 0) & ~np.isfinite(target) & np.isfinite(estimates)
                    target[use] = estimates[use]
                    counts[gap.key] += int(np.count_nonzero(use))
            used = np.isfinite(fill)
            if used.any():
                patch.write(np.where(used, fill, DEPTH_NODATA), 1, window=window)
                mask.write(used.astype(np.uint8), 1, window=window)
                depth[used] = fill[used]
            output.write(np.where(np.isfinite(depth), depth, DEPTH_NODATA), 1, window=window)
        if counts != metadata["gap_counts"]:
            raise ValueError("The mask labels do not match the prepared gaps. Run prepare again.")
        total = sum(counts.values())
        tags = dict(FILLED_PIXELS=total, BELT_PIXELS=metadata["belt_pixels"],
                    FILL_EDGE_GAPS="yes" if metadata["fill_edge_gaps"] else "no",
                    PREPARATION_ID=metadata["preparation_id"], NETWORK_BBOX=json.dumps(metadata["bbox"]),
                    ATTRIBUTION=ATTRIBUTION)
        gap_methods = {}
        constant_values = set()
        for gap, method, fill_value in gaps:
            gap_methods[gap.key] = {"method": method, "filled_pixels": counts[gap.key]}
            if method == "filling_by_value":
                gap_methods[gap.key]["filling_by_value"] = fill_value
                constant_values.add(fill_value)
        if len(constant_values) == 1:
            tags["FILLING_BY_VALUE"] = next(iter(constant_values))
        gap_methods = json.dumps(gap_methods)
        output.update_tags(**tags, SOURCE_PIXELS=measured, GAPS=gap_methods)
        patch.update_tags(**tags, GAPS=gap_methods)
        mask.update_tags(**tags, GAP_COUNTS=json.dumps(counts))
        factors = [factor for factor in (2, 4, 8, 16, 32, 64) if factor < min(mask.shape)]
        if total and factors:
            mask.build_overviews(factors, Resampling.mode)
        mask.write_colormap(1, {0: (0, 0, 0, 0), 1: (231, 91, 24, 255)})
        if measured or total:
            output.update_stats(approx=False)
        if total:
            patch.update_stats(approx=False)

    return measured, counts
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# method to check whether the existing filled-area mask can be reused
def matching_mask(path, stage):
    with rasterio.open(path) as old, rasterio.open(stage) as new:
        return (old.count == new.count and old.crs == new.crs and old.shape == new.shape
                and old.transform == new.transform and old.nodata == new.nodata and old.dtypes == new.dtypes
                and old.tags().get("PREPARATION_ID") == new.tags()["PREPARATION_ID"]
                and all(np.array_equal(old.read(1, window=window), new.read(1, window=window))
                        for _, window in new.block_windows(1)))
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# methods to resolve configured names and preserve the upstream method alias
def canonical_method(method):
    return "values_from_upstream" if method == "from_upstream" else method


def constant_depth(value, field):
    if type(value) not in (int, float) or not 0 <= value <= float(np.finfo(np.float32).max):
        raise ValueError(f"{field} must be a finite nonnegative float32 depth")
    return value


def product_path(config_path, product, suffixes, fields):
    directory = relative_path(config_path, product["file_directory"], fields)
    return output_path(directory, product["file_layers"], suffixes, **fields)


@dataclass(frozen=True)
class TileGap:
    key: str
    downstream: int
    upstream: int
    max_gap_m: float


def manifest_gaps(metadata, order, paths, time):
    if metadata.get("version") != PREPARED_MASK_VERSION:
        raise ValueError(f"Q{time} gap manifest predates standalone tiles settings. Run gaps again with --overwrite.")
    if metadata["source_inputs"] != source_inputs(paths):
        raise ValueError(f"Q{time} source tiles do not match the gap manifest. Run gaps again.")
    zones = metadata["zones"]
    keys = gap_keys(order)
    if set(zones) - set(keys):
        raise ValueError(f"Q{time} prepared gaps do not match the source tile order.")
    return [TileGap(key, index, index + 1, positive(zones[key]["max_gap_m"], f"{key}.max_gap_m"))
            for index, key in enumerate(keys, 1) if key in zones]


def gap_method_sets(gaps, settings, default_method, override):
    options = []
    for gap in gaps:
        entry = settings.get(gap.key, {})
        if "method" in entry and "methods" in entry:
            raise ValueError(f"Gap {gap.key}: use either method or methods")
        requested = entry.get("methods", [entry.get("method", default_method)])
        if not isinstance(requested, list) or not requested:
            raise ValueError(f"Gap {gap.key}: methods must be a nonempty list")
        methods = [canonical_method(value) for value in requested]
        if any(value not in METHODS for value in methods):
            raise ValueError(f"Gap {gap.key}: invalid fill method in {requested!r}")
        if len(methods) != len(set(methods)):
            raise ValueError(f"Gap {gap.key}: methods must be distinct")
        options.append([override] if override else methods)
    count = math.prod(map(len, options))
    for index, combination in enumerate(product(*options), 1):
        names = set(combination)
        if len(names) <= 1:
            label = next(iter(names), "mosaic")
        else:
            label = "configured" if count == 1 else f"configured_{index:03d}"
        yield label, list(zip(gaps, combination))
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# method to mosaic the source tiles when no auxiliary data is configured
def run_mosaic(config_path, config, cases, overwrite):

    LOG.info(" --> Define source and destination datasets for the mosaic ... ")
    require_source_files(cases)
    resolution = positive(config["parameters"]["resolution_m"], "parameters.resolution_m")
    destination = config["destination"]["water_depth"]
    fields = domain_fields(config)
    inputs = {config_path.resolve(), *(path for _, _, paths in cases for path in paths)}
    outputs = set()
    jobs = []
    for time, _, paths in cases:
        target = product_path(config_path, destination, (".tif", ".tiff"), dict(fields, T=time, method="mosaic"))
        if target in inputs or target in outputs:
            raise ValueError(f"Invalid or duplicate mosaic output: {target}")
        if target.exists() and (not target.is_file() or not overwrite):
            raise FileExistsError(f"{target} already exists. Use --overwrite or choose another output.")
        outputs.add(target)
        jobs.append((time, paths, target))
    LOG.info(" --> Define source and destination datasets for the mosaic ... DONE")

    for time, paths, target in jobs:
        LOG.info(" --> Mosaic source depth tiles for Q%s ... ", time)
        grid, _ = output_grid(paths, resolution)
        target.parent.mkdir(parents=True, exist_ok=True)
        with ExitStack() as stack:
            tiles = open_tiles(stack, paths, grid)
            directory = Path(stack.enter_context(TemporaryDirectory(prefix=".hazard-mosaic-", dir=target.parent)))
            stage = directory / target.name
            measured = 0
            with rasterio.open(stage, "w", **grid, **DEPTH_PROFILE) as output:
                output.set_band_description(1, "Maximum water depth")
                for _, window in output.block_windows(1):
                    depth, owner = mosaic_window(tiles, window, output.transform)
                    measured += int(np.count_nonzero(owner))
                    output.write(np.where(owner != 0, depth, DEPTH_NODATA), 1, window=window)
                output.update_tags(SOURCE_PIXELS=measured, FILLED_PIXELS=0)
                if measured:
                    output.update_stats(approx=False)
            publish(stage, target, overwrite)
        LOG.info(" ::: Wrote %s with %s valid source pixels", target, f"{measured:,}")
        LOG.info(" --> Mosaic source depth tiles for Q%s ... DONE", time)
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# method to build datasets
def run(config_path, selected_times, method, overwrite):

    # ------------------------------------------------------------------------------------------------------------------
    # COMMON SECTION
    LOG.info(" --> Get settings ... ")
    merge_config = json.loads(config_path.read_text(encoding="utf-8"))
    if "source" in merge_config and "destination" in merge_config and "auxiliary" not in merge_config:
        if method is not None:
            raise ValueError("--method requires auxiliary gap data")
        cases = project_cases(config_path, {**merge_config, "gaps": {}}, selected_times)
        LOG.info(" --> Get settings ... DONE")
        run_mosaic(config_path, merge_config, cases, overwrite)
        return
    standalone = "auxiliary" in merge_config
    project_path = config_path
    if standalone:
        config = merge_config
        cases = project_cases(config_path, config, selected_times)
    else:
        # Older projects supply a combined gaps and merge configuration.
        if "project_config" in merge_config:
            project_path = relative_path(config_path, merge_config["project_config"], domain_fields(merge_config))
        config, cases = read_project(project_path, selected_times)
    LOG.info(" --> Get settings ... DONE")
    # ------------------------------------------------------------------------------------------------------------------

    # ------------------------------------------------------------------------------------------------------------------
    # SOURCE SECTION
    LOG.info(" --> Define source datasets ... ")
    require_source_files(cases)
    fields = domain_fields(config)
    all_inputs = {config_path.resolve(), project_path.resolve(),
                  *(path for _, _, paths in cases for path in paths)}
    if standalone:
        river_name = config["auxiliary"].get("river_name", config.get("domain"))
    else:
        osm_source, river_name = river_settings(project_path, config)
        all_inputs.add(osm_source)
    LOG.info(" --> Define source datasets ... DONE")
    # ------------------------------------------------------------------------------------------------------------------

    # ------------------------------------------------------------------------------------------------------------------
    # PARAMETERS SECTION
    LOG.info(" --> Define parameters ... ")
    gap_config = config.get("gaps", {})
    legacy_methods = merge_config.get("gap_methods", {})
    if unknown := sorted(set(legacy_methods) - set(gap_config)):
        raise ValueError(f"gap_methods contains unknown gaps: {', '.join(unknown)}")
    methods = gap_config if standalone else {
        key: {"method": legacy_methods.get(key, entry.get("method"))}
        for key, entry in gap_config.items() if key in legacy_methods or "method" in entry
    }
    resolution = positive(config["parameters"]["resolution_m"], "parameters.resolution_m")
    parameters = merge_config.get("parameters", {})
    default_method = canonical_method(parameters.get("fill_method", "filling_by_value"))
    if default_method not in METHODS:
        raise ValueError(f"parameters.fill_method: invalid fill method {default_method!r}")
    fill_value = constant_depth(parameters.get("filling_by_value", 0), "parameters.filling_by_value")
    gap_values = {
        key: constant_depth(entry["filling_by_value"], f"gaps.{key}.filling_by_value")
        for key, entry in methods.items() if "filling_by_value" in entry
    }
    LOG.info(" --> Define parameters ... DONE")
    # ------------------------------------------------------------------------------------------------------------------

    # ------------------------------------------------------------------------------------------------------------------
    # DESTINATION SECTION
    LOG.info(" --> Define destination datasets ... ")
    if standalone:
        destination = merge_config["destination"]
    else:
        output = merge_config["output"]
        prefix, _, _ = output["depth"].partition("_Q{T}")
        templates = {"water_depth": output["depth"],
                     "filled_patch": output.get("patch", f"{prefix}_Q{{T}}_fill_patch_{{method}}.tif"),
                     "filled_area": output.get("filled_area", f"{prefix}_Q{{T}}_filled_area.tif")}
        destination = {key: {"file_directory": output["directory"], "file_layers": template}
                       for key, template in templates.items()}

    jobs = []
    reserved = set()
    shared_masks = {}
    available_gaps = set()
    for time, order, paths in cases:
        if standalone:
            auxiliary = config["auxiliary"]
            names = dict(fields, T=time)
            manifest = product_path(config_path, auxiliary["river_network_manifest"], (".json",), names)
            zones_path = product_path(config_path, auxiliary["fill_zones"], (".tif", ".tiff"), names)
            all_inputs.update((manifest, zones_path))
        else:
            network_paths = prepared_paths(project_path, config, time)
            _, manifest, zones_path, _ = network_paths
            all_inputs.update(network_paths)
        if not (manifest.is_file() and zones_path.is_file()):
            raise FileNotFoundError(f"Q{time} gap mask or manifest is missing: {zones_path}, {manifest}. Run gaps first.")
        metadata = json.loads(manifest.read_text(encoding="utf-8"))
        gaps = manifest_gaps(metadata, order, paths, time) if standalone else gap_settings(gap_config, order)
        signature = None if standalone else geometry_signature(paths, gaps)
        available_gaps.update(gap.key for gap in gaps)
        variants = []
        for label, selection in gap_method_sets(gaps, methods, default_method, method):
            filenames = dict(fields, T=time, method=label)
            depth, patch, mask = (product_path(config_path, destination[key], (".tif", ".tiff"), filenames)
                                  for key in ("water_depth", "filled_patch", "filled_area"))
            if len({depth, patch, mask}) != 3:
                raise ValueError("The merged depth, patch, and mask must have distinct output paths.")
            for target in (depth, patch, mask):
                if target in reserved and (target != mask or shared_masks.get(target) != time):
                    raise ValueError(f"Duplicate output: {target}. Include {{method}} in variant filenames.")
                if target.exists() and (not target.is_file() or (target != mask and not overwrite)):
                    raise FileExistsError(f"{target} already exists. Use --overwrite or choose another output.")
                reserved.add(target)
            shared_masks[mask] = time
            fills = [(gap, selected, gap_values.get(gap.key, fill_value)) for gap, selected in selection]
            variants.append((label, fills, (depth, patch, mask)))
        jobs.append((time, paths, variants, metadata, zones_path, signature))
    if standalone and (unknown := sorted(set(methods) - available_gaps)):
        raise ValueError(f"No prepared masks for configured gaps: {', '.join(unknown)}")
    if reserved & all_inputs:
        raise ValueError("An output file is also an input")
    LOG.info(" --> Define destination datasets ... DONE")
    # ------------------------------------------------------------------------------------------------------------------

    # ------------------------------------------------------------------------------------------------------------------
    # TILES SECTION
    for time, paths, variants, metadata, zones_path, signature in jobs:
        LOG.info(" --> Merge depth tiles for Q%s ... ", time)
        LOG.info("Q%s order downstream to upstream: %s", time, ", ".join(path.name for path in paths))
        grid, input_bbox = output_grid(paths, resolution)
        # Open the source rasters once for all fill-method combinations for this period.
        with ExitStack() as stack:
            zones = stack.enter_context(rasterio.open(zones_path))
            metadata = load_prepared_mask(zones, metadata, grid, input_bbox, river_name, time, signature)
            LOG.info("Using %s with a %d-pixel belt", zones_path.name, metadata["belt_pixels"])
            tiles = open_tiles(stack, paths, grid)
            for label, gaps, targets in variants:
                LOG.info(" --> Apply fill methods for Q%s (%s) ... ", time, label)
                write_variant(targets, grid, tiles, gaps, zones, metadata, overwrite)
        LOG.info(" --> Merge depth tiles for Q%s ... DONE", time)
    # ------------------------------------------------------------------------------------------------------------------
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# method to stage and publish the products for one combination of gap methods
def write_variant(targets, grid, tiles, gaps, zones, metadata, overwrite):
    depth_target, patch_target, mask_target = targets
    for gap, selected, fill_value in gaps:
        LOG.info("Gap %s fill method: %s%s", gap.key, selected,
                 f" ({fill_value:g} m)" if selected == "filling_by_value" else "")
    with ExitStack() as stack:
        staging = {}
        for directory in dict.fromkeys(path.parent for path in targets):
            directory.mkdir(parents=True, exist_ok=True)
            staging[directory] = Path(stack.enter_context(TemporaryDirectory(prefix=".hazard-merge-", dir=directory)))
        depth, patch, mask = (staging[path.parent] / path.name for path in targets)
        measured, counts = write_products(depth, patch, mask, grid, tiles, gaps, zones, metadata)
        reuse_mask = mask_target.is_file() and matching_mask(mask_target, mask)
        if not reuse_mask and mask_target.exists() and not overwrite:
            raise FileExistsError(f"{mask_target} has a different filled area. Use --overwrite to replace it.")
        publish(depth, depth_target, overwrite)
        publish(patch, patch_target, overwrite)
        if not reuse_mask:
            publish(mask, mask_target, overwrite)
    LOG.info("Wrote %s and %s with %s source pixels and gap counts %s",
             depth_target, patch_target, f"{measured:,}", counts)
    LOG.info("%s %s", "Reused" if reuse_mask else "Wrote", mask_target)
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# main
def main(default_config=DEFAULT_CONFIG):

    # ------------------------------------------------------------------------------------------------------------------
    # parse args
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=default_config)
    parser.add_argument("--time", nargs="+", help="Return periods to merge (default: all configured times)")
    parser.add_argument("--method", type=canonical_method, choices=METHODS,
                        help="Override the fill method for all enabled gaps")
    parser.add_argument("--overwrite", action="store_true", help="Replace this project's existing output files")
    args = parser.parse_args()

    # initialize logger
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    LOG.info("FLOMART - Merge water-depth tiles")
    LOG.info("START ...")
    # ------------------------------------------------------------------------------------------------------------------

    # ------------------------------------------------------------------------------------------------------------------
    # build data
    time_start = perf_counter()
    try:
        run(args.config, args.time, args.method, args.overwrite)
    except (OSError, KeyError, TypeError, ValueError, rasterio.errors.RasterioError) as error:
        parser.exit(1, f"Hazard merge failed: {error}\n")
    finally:
        LOG.info("Elapsed time for tile merging ... %.2f seconds", perf_counter() - time_start)
    LOG.info(" ... END")
    # ------------------------------------------------------------------------------------------------------------------

# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# algorithm entrypoint
if __name__ == "__main__":
    main()
# ----------------------------------------------------------------------------------------------------------------------
