"""Build FloMart assignment areas and static inputs from a JSON domain configuration."""

import argparse
import csv
from contextlib import ExitStack
import logging
import os
from shutil import copyfile
import tempfile
from pathlib import Path

import numpy as np
import rasterio
from rasterio.errors import RasterioError
from rasterio.warp import transform
from rasterio.windows import Window

from lib_utils_grid import SourceGrid, crop_grid, delineate, extend_areas, projected_axes
from lib_utils_hand import apply_outlet_hand, hand_output_names, write_hand_outputs
from lib_utils_output import project_areas, write_outputs
from lib_utils_sections import (describe_user_sections, drainage_candidates, registry_crop, registry_reports,
                                select_sections, write_candidates, write_updated_registry)
from lib_utils_settings import read_settings

LOG = logging.getLogger(__name__)
__version__ = "0.1.0"


def output_paths(config, resolve, output_dir, names):
    domain = config["domain"]
    explicit_dir = Path(output_dir).resolve() if output_dir is not None else None
    directory = explicit_dir or resolve(config["output_dir"].format(domain=domain))
    tags = config.get("output_tags", {})
    paths = {}
    for key, name in names.items():
        if key == "updated_registry":
            path = config["updated_registry"]
        elif key == "zero_hazard" and "zero_output" in config:
            path = config["zero_output"]
        else:
            tag = tags.get(key)
            if tag is not None:
                extension = Path(name).suffix[1:]
                template = tag if Path(tag).suffix else config["output_template"]
                name = template.format(domain=domain, tag=tag, extension=extension)
            path = directory / name
        filename = path.name
        if key in tags and (name != filename or Path(name).name != name):
            raise ValueError(f"Destination tag {key} must name a file within assignment_areas.file_directory")
        allowed = {Path(names[key]).suffix.lower()}
        if ".tif" in allowed:
            allowed.add(".tiff")
        if path.suffix.lower() not in allowed:
            raise ValueError(f"Unexpected extension for {key}: {path.name}")
        paths[names[key]] = (explicit_dir / filename) if explicit_dir is not None else path
    return paths


def publish_outputs(work, paths, overwrite):
    with ExitStack() as stack:
        parents = {}
        staged = {}
        for name, path in paths.items():
            path.parent.mkdir(parents=True, exist_ok=True)
            if path.parent not in parents:
                parents[path.parent] = Path(stack.enter_context(
                    tempfile.TemporaryDirectory(prefix=".assignment-", dir=path.parent),
                ))
            staged[path] = parents[path.parent] / path.name
            copyfile(work / name, staged[path])
        for path, prepared in staged.items():
            if overwrite:
                prepared.replace(path)
            else:
                os.link(prepared, path)


def prepare(config_path, output_dir=None, overwrite=False, check_plots=False):
    config_path = Path(config_path).resolve()
    config, resolve = read_settings(config_path)
    domain = config["domain"]
    if not isinstance(domain, str) or not domain or Path(domain).name != domain or domain in (".", ".."):
        raise ValueError("domain must be a single filename component")
    geometry_only = config.get("geometry_only", False)
    if not isinstance(geometry_only, bool):
        raise ValueError("geometry_only must be true or false")
    regrid_method = config.get("regrid_method", "projected" if geometry_only else "legacy")
    if regrid_method not in ("legacy", "projected") or (geometry_only and regrid_method == "legacy"):
        raise ValueError("Set regrid_method to legacy or projected. Geometry-only mode requires projected.")
    if geometry_only:
        if "hazard_reference" in config or "zero_hazard_name" in config:
            raise ValueError("Remove hazard_reference and zero_hazard_name in geometry-only mode")
        hazard_path = zero_name = None
    else:
        hazard_path = resolve(config["hazard_reference"])
        zero_name = config["zero_hazard_name"]
        if Path(zero_name).name != zero_name or not zero_name.lower().endswith((".tiff", ".tif")):
            raise ValueError("zero_hazard_name must be a TIFF filename")
    registry = config.get("section_registry")
    automatic = config.get("automatic_sections")
    dynamic = registry is not None or automatic is not None
    if dynamic and (geometry_only or regrid_method != "projected"):
        raise ValueError("Registry or automatic sections require a projected hazard reference")
    hand_settings = config.get("outlet_hand", {})
    hand_enabled = hand_settings.get("enabled", False)
    if not isinstance(hand_enabled, bool) or (hand_enabled and not dynamic):
        raise ValueError("HAND requires registry or automatic section mode")
    names = {"source_areas": f"mappa_aree_allargata_{domain}.mat",
             "hydraulic_areas": f"AreeCompetenza_{domain}.mat",
             "assignment_areas": f"prova_area{domain}.tif", "info": f"info_{domain}.mat"}
    if zero_name:
        names["zero_hazard"] = zero_name
    quantiles = config.get("discharge_quantiles", {})
    if quantiles:
        names["section_quantiles"] = f"section_quantiles_{domain}.csv"
    if check_plots:
        from lib_utils_plots import checkpoint_names, write_checkpoints

        names.update(zip(("plot_crop", "plot_delineation", "plot_outlet", "plot_hydraulic"),
                         checkpoint_names(domain, geometry_only)))
        if dynamic:
            names["plot_sections"] = f"{domain}_check_sections.png"
        if hand_enabled:
            names["plot_hand"] = f"{domain}_check_outlet_hand.png"
    sources = [config_path, hazard_path, *(resolve(value) for value in config["grid"].values()),
               *(resolve(value) for value in quantiles.values())]
    qindex = config.get("qindex")
    if qindex is not None:
        sources.append(resolve(qindex.get("path", qindex.get("drained_area"))))
    if registry is not None:
        registry_path = resolve(registry["path"])
        sources.append(registry_path)
    if dynamic:
        names.update(sections_csv=f"sections_{domain}.csv", sections_geojson=f"sections_{domain}.geojson",
                     coverage=f"coverage_{domain}.json")
    if automatic is not None:
        names["automatic_candidates"] = f"section_candidates_{domain}.csv"
    if "updated_registry" in config:
        names["updated_registry"] = "updated_registry.csv"
    if hand_enabled:
        sources.extend(resolve(hand_settings[key]) for key in ("dem", "waterways"))
        names.update(zip(("hand_terrain", "hand_added", "hand_summary"), hand_output_names(domain)))
    paths = output_paths(config, resolve, output_dir, names)
    if "updated_registry" in names:
        LOG.info("Updated sections CSV enabled: %s", paths[names["updated_registry"]])
    else:
        LOG.info("Updated sections CSV disabled. No updated registry will be saved.")
    if (len(paths) != len(names) or len({path.resolve() for path in paths.values()}) != len(names)
            or any(path.resolve() in sources for path in paths.values())):
        raise ValueError("Output paths must be distinct and must differ from all inputs")
    if not overwrite:
        for path in paths.values():
            if path.exists() or path.is_symlink():
                raise FileExistsError(f"{path} already exists. Use --overwrite to replace outputs.")

    grid = SourceGrid(config["grid"], resolve)
    units = config["area_units"]
    source_epsg = config.get("source_epsg") or 4326
    manual = config.get("sections", [])
    manual_cells = grid.section_cells(manual, config.get("section_row_origin", "north"))
    if not dynamic:
        sections = manual
        cells = manual_cells
        bounds = config["bounds"]
        crop = crop_grid(grid.lat, grid.lon, bounds)
    else:
        if registry is not None:
            sections, bounds, hazard_crs = select_sections(registry_path, registry["max_snap_m"], grid, hazard_path)
        else:
            with rasterio.open(hazard_path) as hazard:
                bounds, hazard_crs = hazard.bounds, hazard.crs
            if hazard_crs is None or not hazard_crs.is_projected:
                raise ValueError("Automatic section selection requires a projected hazard raster")
            sections = []
        cells = [(section["row"], section["column"]) for section in sections]
        sections.extend(describe_user_sections(manual, manual_cells, grid, bounds, hazard_crs, domain, units,
                                               source_epsg))
        cells.extend(manual_cells)
        if automatic is not None:
            candidates, chosen, chosen_cells = drainage_candidates(
                automatic, grid, bounds, hazard_crs, domain, units, source_epsg, set(cells),
            )
            sections.extend(chosen)
            cells.extend(chosen_cells)
        if len(set(cells)) != len(cells):
            raise ValueError("Sections must occupy distinct Continuum channel cells")
        for section in sections:
            LOG.info("Selected %s (%s), Continuum row %d column %d (0-based), adjustment %.1f m",
                     section["description"], section["point_source"], section["row"], section["column"],
                     section["analysis_snap_m"])
    if not 0 < len(sections) <= np.iinfo(np.uint16).max:
        raise ValueError("Configure between 1 and 65535 control sections")
    if dynamic:
        crop = registry_crop(grid, cells, bounds, hazard_crs, int(config["source_epsg"]))
    for key in ("name", "description"):
        values = [section[key] for section in sections]
        if any(not isinstance(value, str) or not value.strip() for value in values):
            raise ValueError(f"Each section needs a nonempty {key}")
        if len(set(values)) != len(values):
            raise ValueError(f"Section {key} values must be unique")

    offsets = [part.start for part in crop]
    pointers = grid.pointers[crop]
    local = [(row - offsets[0], col - offsets[1]) for row, col in cells]
    for section, (row, col) in zip(sections, local):
        if not (0 <= row < pointers.shape[0] and 0 <= col < pointers.shape[1]):
            raise ValueError(f"Section {section['name']} is outside the crop")
    if not dynamic:
        labels, order = delineate(pointers, local)
    else:
        full_labels, order = delineate(grid.pointers, cells)
        labels = full_labels[crop]
    label_for_section = {sections[index]["description"]: label for label, index in enumerate(order, 1)}
    overrides = [{**item, "label": label_for_section[item["section"]]} if "section" in item else item
                 for item in config.get("area_overrides", [])]
    if any(type(item["label"]) is not int or not 0 <= item["label"] <= len(sections)
           for item in overrides):
        raise ValueError("Area override labels must be integer competence IDs")
    expanded = extend_areas(labels, overrides, config.get("expanded_shape"))

    epsg = int(config["epsg"])
    if not dynamic:
        axes = projected_axes(bounds, epsg, expanded.shape, config.get("projected_bounds"))
    else:
        rows, cols = np.indices(expanded.shape, dtype=float)
        xx, yy = grid.transform * (cols + offsets[1] + 0.5, rows + offsets[0] + 0.5)
        axes = tuple(np.asarray(axis).reshape(expanded.shape) for axis in transform(
            f"EPSG:{config['source_epsg']}", hazard_crs, xx.ravel(), yy.ravel(),
        ))
    projected = None
    if regrid_method == "projected":
        window = Window(offsets[1], offsets[0], expanded.shape[1], expanded.shape[0])
        projected = project_areas(expanded, grid.transform,
                                  window, int(config["source_epsg"]), epsg, hazard_path)
    hand_results = None
    if hand_enabled:
        hand_results = apply_outlet_hand(hand_settings, resolve, hazard_path, projected, sections, order)
        LOG.info("Outlet HAND assigned %d previously unassigned wet pixels to %s",
                 hand_results[-1]["added_wet_pixels"], hand_settings["section"])
    x, y = axes
    if dynamic:
        drainage = [sections[index]["drainage_area_km2"] for index in order]
    elif units == "cells":
        area_factor = (x[1] - x[0]) * (y[1] - y[0]) / 1e6
    elif units == "km2":
        area_factor = 1.0
    else:
        raise ValueError("area_units must be cells or km2")
    if not dynamic:
        drainage = [grid.area[cells[index]] * area_factor for index in order]
    qindex_grid = grid.qindex(qindex)
    indices = [qindex_grid[cells[index]] for index in order]
    if not np.all(np.isfinite(indices)):
        LOG.warning("Some sections have missing Qindex values. Writing the FloMart -9999 sentinel.")
    if qindex is None:
        LOG.info("Qindex grid omitted. Writing the FloMart -9999 sentinel for each section.")
    metadata = {
        "indici": range(1, len(sections) + 1),
        "a1dQindex_sort": np.where(np.isfinite(indices), indices, -9999.0),
        "nomi_sezioni_sort": [sections[index]["name"] for index in order],
        "bacino_sezione_sort": [sections[index]["description"] for index in order],
        "drainage_area_section_km2": drainage,
    }
    LOG.info("Preparing %s with %d control sections on a %d × %d source crop",
             domain, len(sections), *labels.shape)
    staging_parent = paths[names["info"]].parent
    staging_parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=f".{domain}-", dir=staging_parent) as work_dir:
        work = Path(work_dir)
        if quantiles:
            periods = sorted(quantiles, key=int)
            if any(int(period) <= 0 for period in periods):
                raise ValueError("Discharge quantile return periods must be positive integers")
            values = [grid.read_aligned(quantiles[period]) for period in periods]
            with (work / f"section_quantiles_{domain}.csv").open("w", newline="", encoding="utf-8") as stream:
                writer = csv.writer(stream)
                writer.writerow(["id", "name", "description", "return_period", "discharge"])
                for label, index in enumerate(order, 1):
                    for period, values_grid in zip(periods, values):
                        discharge = values_grid[cells[index]]
                        writer.writerow([label, sections[index]["name"], sections[index]["description"],
                                         period, discharge if np.isfinite(discharge) else ""])
        coverage = write_outputs(work, domain, hazard_path, zero_name, epsg, labels, expanded, axes, metadata,
                                 projected=projected, measure_coverage=dynamic)
        if dynamic:
            registry_reports(work, domain, sections, order, bounds, hazard_crs, coverage)
        if automatic is not None:
            write_candidates(work / names["automatic_candidates"], candidates)
        if "updated_registry" in names:
            if dynamic:
                updated_sections, updated_crs = sections, hazard_crs
            else:
                updated_crs = rasterio.crs.CRS.from_epsg(epsg)
                updated_sections = describe_user_sections(sections, cells, grid, None, updated_crs, domain, units,
                                                          source_epsg)
            write_updated_registry(work / names["updated_registry"], config.get("updated_registry_source"),
                                   updated_sections, grid, updated_crs, units, source_epsg)
        if hand_results is not None:
            write_hand_outputs(work, domain, hand_results)
        if check_plots:
            before_overrides = extend_areas(labels, [], config.get("expanded_shape"))
            choice = config["grid"].get("choice")
            channels = grid.read_aligned(choice)[crop] == 1 if choice else None
            write_checkpoints(work, domain, grid.area[crop], labels, before_overrides, expanded,
                              local, order, overrides, channels, hazard_path, units)
            if dynamic:
                from lib_utils_plots import section_checkpoint

                section_checkpoint(work, domain, sections, order, hazard_path, coverage)
            if hand_results is not None:
                from lib_utils_plots import hand_checkpoint

                hand_checkpoint(work, domain, hand_results)
        publish_outputs(work, paths, overwrite)

    return list(paths.values())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", action="version", version=f"FloMart Assignment Areas {__version__}")
    parser.add_argument("--config", required=True, type=Path, help="Domain configuration JSON")
    parser.add_argument("--output-dir", type=Path, help="Override the output directory")
    parser.add_argument("--overwrite", action="store_true", help="Replace existing generated files")
    parser.add_argument("--check-plots", action="store_true", help="Save PNG checkpoints for visual review")
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    try:
        paths = prepare(args.config, args.output_dir, args.overwrite, args.check_plots)
    except (ImportError, OSError, KeyError, TypeError, ValueError, RasterioError) as error:
        parser.exit(1, f"Preprocessing failed: {error}\n")
    for path in paths:
        LOG.info("Wrote %s", path)


if __name__ == "__main__":
    main()
