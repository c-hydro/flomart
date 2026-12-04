"""Extend the outlet label using relief above the connected drainage."""

import heapq
import json
from math import ceil, isfinite

import numpy as np
import rasterio
from rasterio.features import rasterize
from rasterio.transform import from_origin
from rasterio.warp import Resampling, reproject, transform
from rasterio.windows import Window, from_bounds
from scipy.ndimage import binary_erosion


def drainage_height(dem, channel):
    """Route to the river or out of the DEM window using priority-flood D8 paths."""
    valid = np.isfinite(dem)
    if not (valid & channel).any():
        raise ValueError("The HAND DEM window has no valid cells on the configured outlet waterway")
    edge = valid & ~binary_erosion(valid, structure=np.ones((3, 3), dtype=bool))
    sources = (channel | edge) & valid
    drain = np.full(dem.shape, np.nan, dtype=np.float32)
    drain[channel & valid] = dem[channel & valid]
    seen = sources.copy()
    todo = [(float(dem[row, col]), 0, int(row), int(col)) for row, col in zip(*np.nonzero(sources))]
    heapq.heapify(todo)
    height, width = dem.shape
    while todo:
        level, distance, row, col = heapq.heappop(todo)
        for rr in range(max(row - 1, 0), min(row + 2, height)):
            for cc in range(max(col - 1, 0), min(col + 2, width)):
                if valid[rr, cc] and not seen[rr, cc]:
                    seen[rr, cc] = True
                    drain[rr, cc] = drain[row, col]
                    heapq.heappush(todo, (max(level, float(dem[rr, cc])), distance + 1, rr, cc))
    return np.maximum(dem - drain, 0)


def apply_outlet_hand(settings, resolve, hazard_path, projected, sections, order):
    label, outlet = next(((label, sections[i]) for label, i in enumerate(order, 1)
                          if sections[i]["description"] == settings["section"]), (None, None))
    if label is None:
        raise ValueError(f"HAND outlet {settings['section']} was not selected from the section registry")
    radius, resolution, maximum = (settings[key] for key in ("radius_m", "resolution_m", "max_height_m"))
    if not all(isfinite(value) for value in (radius, resolution, maximum)) or not (radius > resolution > 0 and maximum >= 0):
        raise ValueError("HAND requires radius_m > resolution_m > 0 and max_height_m >= 0")
    labels, _ = projected
    with rasterio.open(hazard_path) as hazard:
        if hazard.crs.linear_units_factor[1] != 1.0:
            raise ValueError("HAND requires a hydraulic CRS in metres")
        x, y = outlet["channel_x"], outlet["channel_y"]
        window = from_bounds(x - radius, y - radius, x + radius, y + radius, transform=hazard.transform)
        window = window.round_offsets().round_lengths().intersection(Window(0, 0, hazard.width, hazard.height))
        window = window.round_offsets().round_lengths()
        row, col, height, width = (int(value) for value in (window.row_off, window.col_off, window.height, window.width))
        affine = hazard.window_transform(window)
        west, south, east, north = hazard.window_bounds(window)
        dem_transform = from_origin(west, north, resolution, resolution)
        dem = np.full((ceil((north - south) / resolution), ceil((east - west) / resolution)), np.nan, dtype=np.float32)
        with rasterio.open(resolve(settings["dem"])) as terrain:
            reproject(rasterio.band(terrain, 1), dem, dst_transform=dem_transform, dst_crs=hazard.crs,
                      dst_nodata=np.nan, resampling=Resampling.bilinear)
        network = json.loads(resolve(settings["waterways"]).read_text(encoding="utf-8"))
        ids = set(settings["waterway_ids"])
        lines = []
        found = set()
        for element in network["elements"]:
            if element.get("type") == "way" and element["id"] in ids:
                coordinates = element["geometry"]
                px, py = transform("EPSG:4326", hazard.crs, [p["lon"] for p in coordinates],
                                   [p["lat"] for p in coordinates])
                lines.append({"type": "LineString", "coordinates": list(zip(px, py))})
                found.add(element["id"])
        if not ids or found != ids:
            raise ValueError("HAND waterway_ids must identify OSM ways with geometry in the configured extract")
        channel = rasterize(lines, out_shape=dem.shape, transform=dem_transform, all_touched=True).astype(bool)
        hand = drainage_height(dem, channel)
        candidate = np.zeros((height, width), dtype=np.uint8)
        reproject((hand <= maximum).astype(np.uint8), candidate, src_transform=dem_transform,
                  src_crs=hazard.crs, dst_transform=affine, dst_crs=hazard.crs, resampling=Resampling.nearest)
        depth = hazard.read(1, window=window, masked=True)
        wet = (np.isfinite(depth) & (depth > 0)).filled(False)
        part = labels[row:row + height, col:col + width]
        added = (part == 0) & wet & (candidate == 1)
        part[added] = label
        summary = {"section": settings["section"], "label": label, "radius_m": radius, "dem_resolution_m": resolution,
                   "max_height_m": maximum, "added_wet_pixels": int(added.sum()),
                   "window_bbox": [west, south, east, north]}
        return hand, dem_transform, added, affine, hazard.crs, summary


def hand_output_names(domain):
    return [f"HAND_{domain}_outlet.tif", f"HAND_{domain}_added.tif", f"HAND_{domain}_outlet.json"]


def write_hand_outputs(folder, domain, results):
    hand, dem_transform, added, affine, crs, summary = results
    terrain_name, added_name, summary_name = hand_output_names(domain)
    for name, array, geo, nodata in ((terrain_name, hand, dem_transform, np.nan),
                                     (added_name, added.astype(np.uint8), affine, None)):
        with rasterio.open(folder / name, "w", driver="GTiff", height=array.shape[0], width=array.shape[1],
                           count=1, dtype=array.dtype, crs=crs, transform=geo, nodata=nodata,
                           tiled=True, compress="deflate") as target:
            target.write(array, 1)
    (folder / summary_name).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
