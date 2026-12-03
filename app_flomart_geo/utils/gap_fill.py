"""Build straight bank links and fill the intervening river corridor."""

import hashlib
import json
import logging
import math
from dataclasses import asdict, dataclass

import numpy as np
from rasterio.warp import transform
from rasterio.windows import Window

from .depth_grid import (boundary_belt, expanded_window, fill_mask_holes, inside_bank_links, line_pixels, mosaic_window,
                         tile_front, vertex_coordinates)
from .project import gap_keys, positive, source_inputs
from .river_network import BankWidths, RiverReference, bank_link_profiles, interpolate_along_river

LOG = logging.getLogger(__name__)


@dataclass(frozen=True)
class Gap:
    key: str
    downstream: int
    upstream: int
    downstream_banks_m: tuple
    upstream_banks_m: tuple
    max_gap_m: float
    upstream_point: tuple | None = None
    downstream_point: tuple | None = None


def reference_point(entry, end, key):
    point = entry.get(f"{end}_point")
    if point is None:
        return None
    coordinate = point["lon"], point["lat"]
    if any(type(value) not in (int, float) or not math.isfinite(value) or abs(value) > limit
           for value, limit in zip(coordinate, (180, 90))):
        raise ValueError(f"Gap {key}: {end}_point must give WGS84 lon and lat in decimal degrees")
    return coordinate

# read the gap settings
def gap_settings(config, order):
    gaps = []
    for downstream, key in enumerate(gap_keys(order), 1):
        entry = config.get(key, {})
        fill = entry.get("fill", False)
        if type(fill) is not bool:
            raise ValueError(f"Gap {key}: fill must be true or false")
        if not fill:
            continue
        if entry["reference"] != "waterways_by_osm":
            raise ValueError(f"Gap {key}: reference must be waterways_by_osm")
        banks = [tuple(positive(entry[f"{end}_{bank}_bank_m"], f"{key}.{end}_{bank}_bank_m")
                       for bank in ("left", "right")) for end in ("downstream", "upstream")]
        gaps.append(Gap(key, downstream, downstream + 1, *banks,
                        positive(entry["max_gap_m"], f"{key}.max_gap_m"),
                        reference_point(entry, "upstream", key), reference_point(entry, "downstream", key)))
    return gaps

# read the geometry signature
def geometry_signature(paths, gaps, *, inputs=None):
    data = {"inputs": source_inputs(paths) if inputs is None else inputs,
            "gaps": [asdict(gap) for gap in gaps]}
    return hashlib.sha256(json.dumps(data, sort_keys=True).encode()).hexdigest()

# method to face directions (upstream - downstream)
def facing_direction(upstream, downstream):
    dx = (downstream.left + downstream.right) - (upstream.left + upstream.right)
    dy = (downstream.top + downstream.bottom) - (upstream.top + upstream.bottom)
    transpose = abs(dy) > abs(dx)
    return transpose, dy > 0 if transpose else dx < 0


def sampled_depths(src, coordinates):
    values = np.ma.concatenate(list(src.sample(coordinates, masked=True))).astype(np.float32).filled(np.nan)
    values[values < 0] = np.nan
    return values

# method to find intersection river and layuers
def river_crossing(network, upstream, downstream, reach, resolution, points=(None, None), snap_limits=None):
    up, down = upstream[0], downstream[0]
    search = (max(up.left, down.left) - reach, max(up.bottom, down.bottom) - reach,
              min(up.right, down.right) + reach, min(up.top, down.top) + reach)
    best = None
    best_score = (np.inf, np.inf)
    for route in network.paths_near(search, 0):
        ref = RiverReference.from_route(route)
        anchors = [None, None]
        snaps = [None, None]
        for side, point in enumerate(points):
            if point is not None:
                projected, _, distance = ref.project(np.asarray([point]))
                anchors[side], snaps[side] = float(projected[0]), float(distance[0])
        if any(snap is not None and snap > snap_limits[side] for side, snap in enumerate(snaps)):
            continue
        snap_score = sum(snap for snap in snaps if snap is not None)
        if all(anchor is not None for anchor in anchors):
            start, end = anchors
            length = end - start
            if 0 < length <= reach and (snap_score, length) < best_score:
                best, best_score = (ref, start, end, snaps), (snap_score, length)
            continue
        station = np.linspace(0, ref.chainage[-1], int(math.ceil(ref.chainage[-1] * 2 / resolution)) + 1)
        coordinates = ref.coordinates(station)
        up_valid = np.isfinite(sampled_depths(upstream[1], coordinates))
        down_valid = np.isfinite(sampled_depths(downstream[1], coordinates))
        if any(anchor is not None for anchor in anchors):
            if anchors[0] is None:
                choices = station[up_valid & (station < anchors[1]) & (station >= anchors[1] - reach)]
                if not choices.size:
                    continue
                start, end = choices[-1], anchors[1]
            else:
                choices = station[down_valid & (station > anchors[0]) & (station <= anchors[0] + reach)]
                if not choices.size:
                    continue
                start, end = anchors[0], choices[0]
            length = end - start
            if (snap_score, length) < best_score:
                best, best_score = (ref, start, end, snaps), (snap_score, length)
            continue
        observed = np.flatnonzero(up_valid | down_valid)
        first, last = observed[:-1], observed[1:]
        length = station[last] - station[first]
        candidate = np.flatnonzero(up_valid[first] & ~down_valid[first] & down_valid[last]
                                    & (length > resolution / 2) & (length <= reach))
        if candidate.size:
            index = candidate[length[candidate].argmin()]
            if (0, length[index]) < best_score:
                best_score = 0, length[index]
                best = ref, station[first[index]], station[last[index]], snaps
    return best

# method to select bank(s)
def select_banks(tile, neighbor, transform, direction, upstream, reach, reference, station, limits):
    front = tile_front(tile, neighbor[0], transform, direction, upstream, reach / transform.a)
    if not len(front):
        raise ValueError("Missing original pixels on a facing tile edge")
    across, along = front.T
    transpose, reverse = direction
    along = -along if reverse else along
    rows, cols = (along, across) if transpose else (across, along)
    xy = np.column_stack(transform * (cols + 0.5, rows + 0.5))
    projected, side, distance = reference.project(xy)
    anchors = []
    eligible = np.zeros(len(rows), dtype=bool)
    for sign, limit in zip((1, -1), limits):
        # Restrict the search to this crossing so another bend does not
        # supply the bank of an unrelated section of river.
        use = (side * sign >= 0) & (distance <= limit) & (np.abs(projected - station) <= limit + transform.a)
        if not use.any():
            bank = "left" if sign == 1 else "right"
            end = "upstream" if upstream else "downstream"
            raise ValueError(f"No original {end} {bank}-bank pixel within {limit * tile[1].crs.linear_units_factor[1]:g} m")
        eligible |= use
        index = np.argmax(np.where(use, distance, -np.inf))
        value = sampled_depths(tile[1], xy[[index]])[0]
        anchors.append((int(rows[index]), int(cols[index]), float(value)))
    signed = np.where(side[eligible] >= 0, distance[eligible], -distance[eligible])
    order = np.argsort(signed)
    edge = signed[order], sampled_depths(tile[1], xy[eligible][order])
    return anchors, edge

# copy the edge values
def copy_edge_values(edge, distances):
    position, depths = edge
    fraction = np.divide(distances[1], distances.sum(axis=0), out=np.zeros(distances.shape[1]),
                         where=distances.sum(axis=0) > 0)
    target = position[0] + fraction * (position[-1] - position[0])
    right = np.searchsorted(position, target).clip(0, len(position) - 1)
    left = np.maximum(0, right - 1)
    indices = np.where(target - position[left] <= position[right] - target, left, right)
    return depths[indices]

# extend the edge values
def extend_edge_mask(mask, owner, area, transform, profile, gap, stations, limits, reach):
    """Bridge the fill to the original tile edges along narrow river tracks."""
    row, col = np.indices(mask.shape)
    points = np.column_stack(transform * (col.ravel() + area.col_off + 0.5,
                                         row.ravel() + area.row_off + 0.5))
    station, cross, distance = profile.reference.project(points)
    bank = np.where(cross >= 0, 0, 1)
    widths = np.array([np.interp(station, end, width)
                       for end, width in zip(profile.stations, profile.widths)])
    allowed_width = widths[bank, np.arange(len(points))]
    up_limit, down_limit = limits
    valid = (station >= stations[0] - up_limit) & (station <= stations[1] + down_limit)
    candidates = np.flatnonzero(valid & (distance <= allowed_width + 1e-8))
    if not candidates.size:
        return 0

    # Match the same fraction of each bank's width, so a track can connect
    # a narrow upstream section to a wider downstream section.
    scale = np.maximum(1, profile.widths.min(axis=1) / transform.a)
    width = allowed_width[candidates]
    fraction = np.divide(cross[candidates], width, out=np.zeros_like(width), where=width > 0)
    offset = np.rint(fraction * scale[bank[candidates]]).astype(np.intp)
    order = np.argsort(offset, kind="stable")
    flat = mask.ravel()
    observed = owner.ravel()
    count = 0
    for group in np.split(order, np.flatnonzero(np.diff(offset[order])) + 1):
        cells = candidates[group]
        filled = cells[flat[cells]]
        if not len(filled):
            continue
        start, end = station[filled].min(), station[filled].max()
        upstream = cells[(observed[cells] == gap.upstream)
                         & (station[cells] <= start) & (station[cells] >= start - up_limit)]
        downstream = cells[(observed[cells] == gap.downstream)
                           & (station[cells] >= end) & (station[cells] <= end + down_limit)]
        if not len(upstream) or not len(downstream):
            continue
        a = upstream[np.argmax(station[upstream])]
        b = downstream[np.argmin(station[downstream])]
        length = station[b] - station[a]
        if not 0 < length <= reach:
            continue
        # Stop at an intervening observed cell rather than jumping over it.
        between = cells[(station[cells] > station[a]) & (station[cells] < station[b])]
        if not len(between):
            continue
        upstream_barrier = (observed[between] != 0) & (station[between] < start)
        downstream_barrier = (observed[between] != 0) & (station[between] > end)
        lo = station[between[upstream_barrier]].max(initial=station[a])
        hi = station[between[downstream_barrier]].min(initial=station[b])
        side_gap = ((station[between] > lo) & (station[between] < start)
                    | (station[between] < hi) & (station[between] > end))
        use = between[side_gap & (observed[between] == 0) & ~flat[between]]
        flat[use] = True
        count += len(use)
    return count

# method to prepare gap
def prepare_gap(gap, tiles, grid, network, fill_edge_gaps, belt_pixels, hole_limits=None):
    affine = grid["transform"]
    unit_to_m = grid["crs"].linear_units_factor[1]
    reach = gap.max_gap_m / unit_to_m
    up, down = tiles[gap.upstream - 1], tiles[gap.downstream - 1]
    direction = facing_direction(up[0], down[0])
    configured = (gap.upstream_point, gap.downstream_point)
    points = [None if point is None else tuple(values[0] for values in
                                                transform("EPSG:4326", grid["crs"], [point[0]], [point[1]]))
              for point in configured]
    limits = tuple(max(bank) / unit_to_m for bank in (gap.upstream_banks_m, gap.downstream_banks_m))
    crossing = river_crossing(network, up, down, reach, affine.a, points, limits)
    if crossing is None:
        raise ValueError(f"Gap {gap.key} has no usable upstream-to-downstream OSM crossing for these references")
    reference, up_station, down_station, snaps = crossing
    snapped = reference.coordinates([up_station, down_station])
    geographic = list(zip(*transform(grid["crs"], "EPSG:4326", *snapped.T)))
    features = []
    for side, xy, point, snap in zip(("upstream", "downstream"), geographic, configured, snaps):
        properties = {"gap": gap.key, "end": side, "source": "configured" if point else "raster_intersection"}
        if point is not None:
            properties.update(configured_lon=point[0], configured_lat=point[1], snap_distance_m=snap * unit_to_m)
        features.append({"type": "Feature", "geometry": {"type": "Point", "coordinates": list(xy)},
                         "properties": properties})
        LOG.info(" ::: Gap %s %s reference at lon %.8f, lat %.8f (%s)", gap.key, side, *xy, properties["source"])
    try:
        (u_left, u_right), up_edge = select_banks(
            up, down, affine, direction, True, reach, reference, up_station,
            tuple(limit / unit_to_m for limit in gap.upstream_banks_m))
        (d_left, d_right), down_edge = select_banks(
            down, up, affine, direction, False, reach, reference, down_station,
            tuple(limit / unit_to_m for limit in gap.downstream_banks_m))
    except ValueError as error:
        raise ValueError(f"Gap {gap.key}: {error}") from error
    corners = (u_left, d_left, d_right, u_right)
    vertices = vertex_coordinates(corners, affine)
    if not np.isfinite(vertices).all():
        raise ValueError(f"Gap {gap.key} has an invalid source bank anchor")
    stations, _, distance = reference.project(vertices[:, :2])
    endpoints = np.array([[0, 1], [3, 2]])
    if np.any(np.linalg.norm(vertices[endpoints[:, 1], :2] - vertices[endpoints[:, 0], :2], axis=1) > reach):
        raise ValueError(f"Gap {gap.key} has a straight bank link longer than its maximum gap")
    end_stations = stations[endpoints]
    end_stations[end_stations[:, 1] <= end_stations[:, 0]] = (up_station, down_station)
    profile = BankWidths(reference, end_stations, distance[endpoints])
    LOG.info(" ::: Gap %s connecting left bank %.1f → %.1f m and right bank %.1f → %.1f m from the river",
             gap.key, *(profile.widths.ravel() * unit_to_m))
    rows, cols, _ = zip(*corners)
    core = Window(min(cols), min(rows), max(cols) - min(cols) + 1, max(rows) - min(rows) + 1)
    padding = belt_pixels + (math.ceil(max(limits) / affine.a) if fill_edge_gaps else 0)
    core = expanded_window(core, padding, grid["width"], grid["height"])
    _, owner = mosaic_window(tiles, core, affine)
    missing = owner == 0
    rows, cols = np.nonzero(missing)
    mask = np.zeros(owner.shape, dtype=bool)
    if len(rows):
        global_r, global_c = rows + int(core.row_off), cols + int(core.col_off)
        xy = np.column_stack(affine * (global_c + 0.5, global_r + 0.5))
        eligible = inside_bank_links(global_r, global_c, corners) & profile.contains(xy, up_station, down_station)
        mask[rows[eligible], cols[eligible]] = True
    if fill_edge_gaps:
        bridged = extend_edge_mask(mask, owner, core, affine, profile, gap,
                                   (up_station, down_station), limits, reach)
        LOG.info(" ::: Gap %s joins %s cells at its ends", gap.key, f"{bridged:,}")
    near_source = (owner == gap.upstream) | (owner == gap.downstream)
    belt = boundary_belt(mask, near_source, belt_pixels) & (missing | near_source)
    mask |= belt
    LOG.info(" ::: Gap %s adds %s cells in the %d-pixel belt, including %s valid depth cells",
             gap.key, f"{np.count_nonzero(belt):,}", belt_pixels, f"{np.count_nonzero(belt & near_source):,}")
    if hole_limits is not None:
        filled = fill_mask_holes(mask, *hole_limits)
        LOG.info(" ::: Gap %s fills %s enclosed mask cells (up to %d rows by %d columns)", gap.key,
                 f"{filled:,}", *hole_limits)
    geometry = {"window": list(core.flatten()), "corners": corners, "route": reference.route.tolist(),
                "upstream_edge": [item.tolist() for item in up_edge],
                "downstream_edge": [item.tolist() for item in down_edge]}

    return core, mask, missing, geometry, features

# method to create the patch (to be filled by values)
def make_patch(gap, method, geometry, core, mask, tiles, grid, fill_value=0):
    affine = grid["transform"]
    reach = gap.max_gap_m / grid["crs"].linear_units_factor[1]
    radius = int(math.ceil(reach / affine.a)) + 1
    halo = core if method == "filling_by_value" else expanded_window(core, radius, grid["width"], grid["height"])
    depth, owner = mosaic_window(tiles, halo, affine)
    off_r, off_c = int(core.row_off - halo.row_off), int(core.col_off - halo.col_off)
    h, w = mask.shape
    fillable = mask & (owner[off_r:off_r + h, off_c:off_c + w] == 0)
    rows, cols = np.nonzero(fillable)
    added = np.full(mask.shape, np.nan, dtype=np.float32)
    if not len(rows):
        return added, fillable
    if method == "filling_by_value":
        added[fillable] = fill_value
        return added, fillable
    xy = np.column_stack(affine * (cols + core.col_off + 0.5, rows + core.row_off + 0.5))
    corners = geometry["corners"]
    vertices = vertex_coordinates(corners, affine)
    reference = RiverReference.from_route(np.asarray(geometry["route"]))
    estimates = interpolate_along_river(
        depth, owner, xy, reference, affine, halo, gap.upstream, gap.downstream, reach, method, vertices)
    missing = ~np.isfinite(estimates)
    if missing.any():
        bank_depths, distances = bank_link_profiles(xy[missing], vertices)
        if method == "linear":
            width = distances.sum(axis=0)
            weight = np.divide(distances[0], width, out=np.zeros_like(width), where=width > 0)
            estimates[missing] = bank_depths[0] + weight * (bank_depths[1] - bank_depths[0])
        else:
            edge = "upstream_edge" if method == "values_from_upstream" else "downstream_edge"
            estimates[missing] = copy_edge_values(tuple(map(np.asarray, geometry[edge])), distances)
    added[rows, cols] = estimates
    u_left, d_left, d_right, u_right = corners
    for (r0, c0, a), (r1, c1, b) in ((u_left, d_left), (u_right, d_right)):
        bank_r, bank_c, fraction = line_pixels(r0, c0, r1, c1)
        bank_r, bank_c = bank_r - int(core.row_off), bank_c - int(core.col_off)
        keep = np.isfinite(added[bank_r, bank_c])
        values = {"values_from_upstream": a, "values_from_downstream": b}.get(method)
        added[bank_r[keep], bank_c[keep]] = a + fraction[keep] * (b - a) if values is None else values
    return added, fillable
