"""Select Flood-PROOFS control sections for a hydraulic reference raster."""

import csv
import json
import logging
from math import ceil, floor, isfinite

import numpy as np
import rasterio
from rasterio.warp import transform, transform_bounds
from rasterio.windows import from_bounds

LOG = logging.getLogger(__name__)


def select_sections(path, max_snap_m, grid, hazard_path):
    if not isfinite(max_snap_m) or max_snap_m < 0:
        raise ValueError("section_registry.max_snap_m must be a nonnegative distance")
    with rasterio.open(hazard_path) as hazard:
        bounds, crs = hazard.bounds, hazard.crs
    if crs is None or not crs.is_projected:
        raise ValueError("Registry selection requires a projected hazard raster")
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        required = {"section_domain", "section_name", "section_code", "section_longitude", "section_latitude",
                    "section_drained_area", "analysis_idx_j", "analysis_idx_i"}
        if not required.issubset(reader.fieldnames or ()):
            raise ValueError(f"{path} lacks Flood-PROOFS columns: {', '.join(sorted(required - set(reader.fieldnames or ())))}")
        records = list(reader)
    if not records:
        raise ValueError(f"{path} contains no monitoring sections")
    lon = np.array([float(row["section_longitude"]) for row in records])
    lat = np.array([float(row["section_latitude"]) for row in records])
    geographic = (np.abs(lon) <= 180) & (np.abs(lat) <= 90)
    indices = np.flatnonzero(geographic)
    if not indices.size:
        raise ValueError(f"{path} contains no valid registry coordinates")
    x, y = map(np.asarray, transform("EPSG:4326", crs, lon[indices], lat[indices]))
    inside = (bounds.left <= x) & (x <= bounds.right) & (bounds.bottom <= y) & (y <= bounds.top)
    if not inside.any():
        raise ValueError("No Flood-PROOFS monitoring sections intersect the hydraulic bounding box")

    choice = grid.read_aligned(grid.settings["choice"])
    channel = (choice == 1) & np.isfinite(grid.area) & (np.abs(grid.lon) <= 180) & (np.abs(grid.lat) <= 90)
    cols, rows = np.nonzero(channel.T)
    if not rows.size:
        raise ValueError("The Continuum grid contains no valid channel cells")
    cell_x, cell_y = map(np.asarray, transform("EPSG:4326", crs, grid.lon[rows, cols], grid.lat[rows, cols]))
    metres_per_unit = crs.linear_units_factor[1]
    sections = []
    for idx, east, north in zip(indices[inside], x[inside], y[inside]):
        record = records[idx]
        basin, station = record["section_domain"].strip(), record["section_name"].strip()
        description = f"{basin}_{station}"
        if not basin or not station:
            raise ValueError(f"Missing basin or section name for registry row {idx + 2}")
        analysis = tuple(int(record[key]) for key in ("analysis_idx_j", "analysis_idx_i"))
        row, col = analysis
        on_grid = 0 <= row < channel.shape[0] and 0 <= col < channel.shape[1]
        target_x, target_y = east, north
        if on_grid and abs(grid.lon[row, col]) <= 180 and abs(grid.lat[row, col]) <= 90:
            (target_x,), (target_y,) = transform("EPSG:4326", crs, [grid.lon[row, col]], [grid.lat[row, col]])
        adjust_m = 0.0
        if not on_grid or not channel[row, col]:
            nearest = np.argmin(np.hypot(cell_x - target_x, cell_y - target_y))
            adjust_m = float(np.hypot(cell_x[nearest] - target_x, cell_y[nearest] - target_y) * metres_per_unit)
            if adjust_m > max_snap_m:
                raise ValueError(f"{description}: no valid channel within {max_snap_m:g} m of the registry analysis location")
            row, col = int(rows[nearest]), int(cols[nearest])
            target_x, target_y = cell_x[nearest], cell_y[nearest]
        area = float(record["section_drained_area"])
        if not isfinite(area) or area <= 0:
            raise ValueError(f"{description}: invalid section_drained_area in the registry")
        sections.append({
            "name": f"{station}_{basin}", "description": description, "registry_domain": basin,
            "registry_name": station, "registry_code": record["section_code"], "drainage_area_km2": area,
            "point_source": "registry", "point_id": f"{basin}_{station}", "registry_index": int(idx),
            "registry_lon": float(lon[idx]), "registry_lat": float(lat[idx]),
            "registry_x": float(east), "registry_y": float(north),
            "analysis_row": analysis[0], "analysis_column": analysis[1], "row": row, "column": col,
            "channel_lon": float(grid.lon[row, col]), "channel_lat": float(grid.lat[row, col]),
            "channel_x": float(target_x), "channel_y": float(target_y), "analysis_snap_m": adjust_m,
        })
    return sections, bounds, crs


def drainage_areas(grid, rows, cols, crs, units, source_epsg):
    if not len(rows):
        return np.empty(0)
    if units == "km2":
        return grid.area[rows, cols]
    if units != "cells":
        raise ValueError("area_units must be cells or km2")
    if "cell_area" in grid.settings:
        size = grid.read_aligned(grid.settings["cell_area"])[rows, cols]
    else:
        xx, yy = grid.transform * (cols + 0.5, rows + 0.5)
        east, east_y = grid.transform * (cols + 1.5, rows + 0.5)
        south_x, south = grid.transform * (cols + 0.5, rows + 1.5)
        source_crs = f"EPSG:{source_epsg}"
        x0, y0 = np.asarray(transform(source_crs, crs, xx, yy))
        x1, y1 = np.asarray(transform(source_crs, crs, east, east_y))
        x2, y2 = np.asarray(transform(source_crs, crs, south_x, south))
        size = np.abs((x1 - x0) * (y2 - y0) - (x2 - x0) * (y1 - y0)) * crs.linear_units_factor[1] ** 2
    return grid.area[rows, cols] * size / 1e6


def describe_user_sections(sections, cells, grid, bounds, crs, domain, units, source_epsg):
    if not sections:
        return []
    rows, cols = map(np.asarray, zip(*cells))
    lon, lat = grid.lon[rows, cols], grid.lat[rows, cols]
    x, y = transform("EPSG:4326", crs, lon, lat)
    areas = drainage_areas(grid, rows, cols, crs, units, source_epsg)
    records = []
    for section, row, col, llon, llat, xx, yy, area in zip(sections, rows, cols, lon, lat, x, y, areas):
        if bounds is not None and not (bounds.left <= xx <= bounds.right and bounds.bottom <= yy <= bounds.top):
            raise ValueError(f"{section['description']} is outside the hydraulic bounding box")
        if not isfinite(area) or area <= 0:
            raise ValueError(f"{section['description']} has no positive upstream drainage area")
        records.append({
            "name": section["name"], "description": section["description"], "registry_domain": domain,
            "registry_name": section["name"].removesuffix(f"_{domain}"), "registry_code": "-9999",
            "drainage_area_km2": float(area), "point_source": section.get("point_source", "manual"),
            "point_id": f"r{row + 1:03d}c{col + 1:03d}",
            "registry_lon": float(llon), "registry_lat": float(llat), "registry_x": xx, "registry_y": yy,
            "analysis_row": int(row), "analysis_column": int(col), "row": int(row), "column": int(col),
            "channel_lon": float(llon), "channel_lat": float(llat), "channel_x": xx, "channel_y": yy,
            "analysis_snap_m": 0.0,
        })
    return records


def drainage_candidates(settings, grid, bounds, crs, domain, units, source_epsg, occupied):
    lower, upper = settings["min_drainage_area_km2"], settings["max_drainage_area_km2"]
    if not all(isfinite(x) for x in (lower, upper)) or not 0 < lower <= upper:
        raise ValueError("Automatic sections require 0 < min_drainage_area_km2 <= max_drainage_area_km2")
    preferred = settings.get("selected_ids", [])
    if not isinstance(preferred, list) or any(not isinstance(point, str) for point in preferred):
        raise ValueError("database_by_areas.selected_ids must be a list of point IDs")
    selected_ids = set(preferred)
    if len(selected_ids) != len(preferred):
        raise ValueError("database_by_areas.selected_ids must be distinct")
    names_by_id = settings.get("names_by_id", {})
    if not isinstance(names_by_id, dict) or names_by_id.keys() - selected_ids:
        raise ValueError("database_by_areas.names_by_id must map selected IDs to section names")
    choice = grid.read_aligned(grid.settings["choice"])
    rows, cols = np.nonzero((choice == 1) & np.isfinite(grid.area) & (np.abs(grid.lon) <= 180) & (np.abs(grid.lat) <= 90))
    if not rows.size:
        raise ValueError("Automatic sections require valid Continuum channel cells")
    lon, lat = grid.lon[rows, cols], grid.lat[rows, cols]
    x, y = map(np.asarray, transform("EPSG:4326", crs, lon, lat))
    inside = (bounds.left <= x) & (x <= bounds.right) & (bounds.bottom <= y) & (y <= bounds.top)
    rows, cols, lon, lat = rows[inside], cols[inside], lon[inside], lat[inside]
    areas = drainage_areas(grid, rows, cols, crs, units, source_epsg)
    candidates, chosen, chosen_cells = [], [], []
    for row, col, llon, llat, area in zip(rows, cols, lon, lat, areas):
        if not lower <= area <= upper or (row, col) in occupied:
            continue
        point_id = f"r{row + 1:03d}c{col + 1:03d}"
        fields = {"id": point_id, "domain": domain}
        if point_id in names_by_id:
            naming = names_by_id[point_id]
            if not isinstance(naming, dict) or any(
                not isinstance(naming.get(key), str) or not naming[key].strip()
                for key in ("name", "description")
            ):
                raise ValueError(f"Automatic section {point_id} needs a nonempty name and description")
            name, description = naming["name"], naming["description"]
        else:
            name = settings.get("name_template", "FlomartAuto_{id}_{domain}").format(**fields)
            description = settings.get("description_template", "{domain}_FlomartAuto_{id}").format(**fields)
        selected = point_id in selected_ids
        candidates.append({"id": point_id, "row": int(row + 1), "column": int(col + 1), "longitude": float(llon),
                           "latitude": float(llat), "drainage_area_km2": float(area), "suggested_name": name,
                           "selected": selected})
        if selected:
            chosen.append({"name": name, "description": description, "point_source": "automatic"})
            chosen_cells.append((row, col))
    missing = selected_ids - {point["id"] for point in candidates}
    if missing:
        raise ValueError(f"Selected automatic IDs are unavailable or occupied: {', '.join(sorted(missing))}")
    LOG.info("Automatic drainage search found %d candidates and selected %d", len(candidates), len(chosen))
    records = describe_user_sections(chosen, chosen_cells, grid, bounds, crs, domain, units, source_epsg)
    return candidates, records, chosen_cells


def write_candidates(path, candidates):
    fields = ("id", "row", "column", "longitude", "latitude", "drainage_area_km2", "suggested_name", "selected")
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(candidates)


def write_updated_registry(path, reference, sections, grid, crs, units, source_epsg):
    if reference is None:
        fields = ["section_idx_j", "section_idx_i", "section_longitude", "section_latitude", "section_domain",
                  "section_name", "section_code", "section_drained_area", "section_reference", "section_idx_ji",
                  "analysis_idx_i", "analysis_idx_j", "analysis_section_idx_ji", "analysis_longitude",
                  "analysis_latitude", "analysis_drained_area", "analysis_n_area", "analysis_meters_area"]
        rows = []
    else:
        with reference.open(encoding="utf-8-sig", newline="") as stream:
            reader = csv.DictReader(stream)
            rows, fields = list(reader), reader.fieldnames
    changed = [s for s in sections if s.get("registry_index") is None
               or (s["row"], s["column"]) != (s["analysis_row"], s["analysis_column"])]
    locations = [(s["row"], s["column"]) for s in changed]
    cell_rows, cell_cols = map(np.asarray, zip(*locations)) if locations else ([], [])
    updated_areas = drainage_areas(grid, cell_rows, cell_cols, crs, units, source_epsg)
    for section, analysis_area in zip(changed, updated_areas):
        row, col = section["row"], section["column"]
        source_id = section.get("registry_index")
        area = section["drainage_area_km2"]
        analysis = {"analysis_idx_j": row, "analysis_idx_i": col, "analysis_section_idx_ji": json.dumps([row, col]),
                    "analysis_longitude": section["channel_lon"], "analysis_latitude": section["channel_lat"],
                    "analysis_drained_area": analysis_area}
        if units == "cells":
            analysis["analysis_n_area"] = int(grid.area[row, col])
        if source_id is not None:
            rows[source_id].update({k: v for k, v in analysis.items() if k in fields})
            continue
        row_data = dict.fromkeys(fields, "-9999")
        row_data.update({"section_idx_j": row, "section_idx_i": col, "section_idx_ji": json.dumps([row, col]),
                         "section_domain": section["registry_domain"], "section_name": section["registry_name"],
                         "section_reference": "FloMart", "section_longitude": section["channel_lon"],
                         "section_latitude": section["channel_lat"], "section_drained_area": area,
                         **analysis})
        rows.append({k: v for k, v in row_data.items() if k in fields})
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def registry_crop(grid, cells, bounds, crs, source_epsg):
    """Keep the hydraulic footprint, a cell of padding and the selected outlets."""
    window = from_bounds(*transform_bounds(crs, f"EPSG:{source_epsg}", *bounds), transform=grid.transform)
    rows, cols = zip(*cells)
    height, width = grid.pointers.shape
    return (
        slice(max(0, min(floor(window.row_off) - 1, min(rows))),
              min(height, max(ceil(window.row_off + window.height) + 1, max(rows) + 1))),
        slice(max(0, min(floor(window.col_off) - 1, min(cols))),
              min(width, max(ceil(window.col_off + window.width) + 1, max(cols) + 1))),
    )


def registry_reports(folder, domain, sections, order, bounds, crs, coverage):
    records, features = [], []
    pixels, wet = coverage
    for label, index in enumerate(order, 1):
        record = {"label": label, **sections[index], "hydraulic_pixels": int(pixels[label]),
                  "wet_pixels": int(wet[label])}
        records.append(record)
        features.append({"type": "Feature", "properties": record, "geometry": {
            "type": "Point", "coordinates": [record["registry_lon"], record["registry_lat"]],
        }})
    with (folder / f"sections_{domain}.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(dict.fromkeys(key for record in records for key in record)))
        writer.writeheader()
        writer.writerows(records)
    (folder / f"sections_{domain}.geojson").write_text(
        json.dumps({"type": "FeatureCollection", "features": features}, indent=2) + "\n", encoding="utf-8",
    )
    (folder / f"coverage_{domain}.json").write_text(json.dumps({
        "hydraulic_crs": crs.to_string(), "hydraulic_bbox": list(bounds), "selected_sections": len(sections),
        "total_pixels": int(pixels.sum()), "wet_pixels": int(wet.sum()),
        "assigned_wet_pixels": int(wet[1:].sum()), "unassigned_wet_pixels": int(wet[0]),
    }, indent=2) + "\n", encoding="utf-8")
