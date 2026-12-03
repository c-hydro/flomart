"""Read mapped waterways, export a network TIFF, and sample along the river."""

import json
import math
from dataclasses import dataclass

import numpy as np
import rasterio
from rasterio.enums import Resampling
from rasterio.features import rasterize
from rasterio.warp import transform
from rasterio.windows import bounds as window_bounds

OSM_CLASSES = {"stream": 1, "river": 2}
ATTRIBUTION = "© OpenStreetMap contributors"


def parse_waterways(path):
    with path.open(encoding="utf-8") as file:
        data = json.load(file)
    if data.get("remark"):
        raise ValueError(f"OpenStreetMap extract is incomplete: {data['remark']}")
    for way in data["elements"]:
        tags = way.get("tags", {})
        if way.get("type") == "way" and tags.get("waterway") in OSM_CLASSES and tags.get("area") != "yes":
            yield tags, [(node["lon"], node["lat"]) if node else None for node in way.get("geometry", ())]


def clip_line(line, bounds):
    """Keep contiguous portions of a directed line inside the grid."""
    low, high = np.asarray(bounds[:2]), np.asarray(bounds[2:])
    piece = []
    for start, stop in zip(line[:-1], line[1:]):
        delta = stop - start
        begin, end = 0.0, 1.0
        for axis in (0, 1):
            if delta[axis] != 0:
                a, b = sorted(((low[axis] - start[axis]) / delta[axis],
                               (high[axis] - start[axis]) / delta[axis]))
                begin, end = max(begin, a), min(end, b)
            elif not low[axis] <= start[axis] <= high[axis]:
                end = -1
        if begin >= end:
            if piece:
                yield np.asarray(piece)
                piece = []
            continue
        entry = start if begin == 0 else start + begin * delta
        exit_ = stop if end == 1 else start + end * delta
        if piece and not np.array_equal(piece[-1], entry):
            yield np.asarray(piece)
            piece = []
        if not piece:
            piece.append(entry)
        piece.append(exit_)
    if piece:
        yield np.asarray(piece)


def join_ways(ways):
    """Join directed ways at unambiguous endpoints without crossing forks."""
    starts, ends = {}, {}
    for index, way in enumerate(ways):
        starts.setdefault(tuple(way[0]), []).append(index)
        ends.setdefault(tuple(way[-1]), []).append(index)
    following = {}
    for node in starts.keys() & ends.keys():
        if len(starts[node]) == len(ends[node]) == 1:
            following[ends[node][0]] = starts[node][0]
    has_previous = set(following.values())
    leaders = [index for index in range(len(ways)) if index not in has_previous]
    visited = set()
    for index in (*leaders, *range(len(ways))):
        if index in visited:
            continue
        coordinates = [ways[index]]
        visited.add(index)
        while index in following and following[index] not in visited:
            index = following[index]
            visited.add(index)
            coordinates.append(ways[index][1:])
        yield np.concatenate(coordinates)


@dataclass(frozen=True)
class OsmRiverNetwork:
    ways: tuple
    routes: tuple
    source_files: tuple

    def paths_near(self, bounds, reach):
        left, bottom, right, top = bounds
        for route in self.routes:
            low, high = np.minimum(route[:-1], route[1:]), np.maximum(route[:-1], route[1:])
            hits = np.flatnonzero((low[:, 0] <= right + reach) & (high[:, 0] >= left - reach)
                                  & (low[:, 1] <= top + reach) & (high[:, 1] >= bottom - reach))
            for run in np.split(hits, np.flatnonzero(np.diff(hits) > 1) + 1):
                if run.size:
                    yield route[run[0]:run[-1] + 2]


def load_osm_network(path, grid, river_name=None):
    ways, routes = [], []
    for tags, coordinates in parse_waterways(path):
        # A clipped extract can contain incomplete ways. Split at missing nodes.
        valid = [index for index, point in enumerate(coordinates) if point is not None]
        for run in np.split(valid, np.flatnonzero(np.diff(valid) > 1) + 1):
            if len(run) < 2:
                continue
            lon, lat = zip(*(coordinates[index] for index in run))
            line = np.column_stack(transform("EPSG:4326", grid["crs"], lon, lat))
            if not np.isfinite(line).all():
                continue
            line = line[np.r_[True, np.any(np.diff(line, axis=0) != 0, axis=1)]]
            if len(line) < 2:
                continue
            category = OSM_CLASSES[tags["waterway"]]
            ways.append((line, category))
            name = tags.get("name", "")
            if not river_name or (category == OSM_CLASSES["river"] and river_name.casefold() in name.casefold()):
                routes.append(line)
    if not ways:
        raise ValueError("OpenStreetMap extract has no usable rivers or streams")
    if not routes:
        raise ValueError(f"No OpenStreetMap river matches {river_name!r}")
    return OsmRiverNetwork(tuple(ways), tuple(join_ways(routes)), (path.name,))


def write_osm_network(path, network, grid, source_hash):
    # Rasterize short segments independently so long ways do not need to be
    # processed in every block touched by their overall bounding box.
    starts = np.concatenate([line[:-1] for line, _ in network.ways])
    ends = np.concatenate([line[1:] for line, _ in network.ways])
    classes = np.concatenate([np.full(len(line) - 1, value) for line, value in network.ways])
    order = np.argsort(classes, kind="stable")
    starts, ends, classes = starts[order], ends[order], classes[order]
    low, high = np.minimum(starts, ends), np.maximum(starts, ends)
    geometries = [({"type": "LineString", "coordinates": [start, end]}, value)
                  for start, end, value in zip(starts.tolist(), ends.tolist(), classes.tolist())]
    profile = dict(driver="GTiff", count=1, dtype="uint8", nodata=0, tiled=True,
                   blockxsize=512, blockysize=512, compress="deflate")
    with rasterio.open(path, "w", **grid, **profile) as output:
        output.set_band_description(1, "OpenStreetMap waterways (1 stream, 2 river)")
        output.update_tags(SOURCE="OpenStreetMap", ATTRIBUTION=ATTRIBUTION,
                           LICENSE="ODbL", LICENSE_URL="https://www.openstreetmap.org/copyright",
                           SOURCE_FILES=", ".join(network.source_files), SOURCE_SHA256=source_hash)
        total = 0
        for _, window in output.block_windows(1):
            left, bottom, right, top = window_bounds(window, output.transform)
            active = np.flatnonzero((low[:, 0] <= right) & (high[:, 0] >= left)
                                    & (low[:, 1] <= top) & (high[:, 1] >= bottom))
            if not active.size:
                continue
            block = rasterize([geometries[index] for index in active],
                              out_shape=(int(window.height), int(window.width)),
                              transform=output.window_transform(window), dtype="uint8",
                              all_touched=True, skip_invalid=False)
            total += np.count_nonzero(block)
            output.write(block, 1, window=window)
        if not total:
            raise ValueError("No OpenStreetMap waterways intersect the output grid")
        # Mode ignores the NoData background and keeps thin waterways visible.
        factors = [factor for factor in (2, 4, 8, 16, 32, 64) if factor < min(output.shape)]
        if factors:
            output.build_overviews(factors, Resampling.mode)
        output.write_colormap(1, {0: (0, 0, 0, 0), 1: (56, 161, 211, 255), 2: (14, 88, 178, 255)})
        output.update_tags(WATERWAY_PIXELS=total)


def project_to_route(points, route, length, unit, chainage):
    along = np.empty(len(points))
    cross = np.empty(len(points))
    nearest = np.empty(len(points))
    batch = max(1, 200_000 // len(length))
    for start in range(0, len(points), batch):
        stop = min(start + batch, len(points))
        offset = points[start:stop, None, :] - route[:-1]
        projected = np.clip(np.sum(offset * unit, axis=2), 0, length)
        displacement = offset - projected[:, :, None] * unit
        distance = np.sum(displacement ** 2, axis=2)
        segment = distance.argmin(axis=1)
        lookup = (np.arange(stop - start), segment)
        along[start:stop] = chainage[segment] + projected[lookup]
        dx, dy = displacement[lookup].T
        cross[start:stop] = unit[segment, 0] * dy - unit[segment, 1] * dx
        nearest[start:stop] = np.sqrt(distance[lookup])
    return along, cross, nearest


@dataclass(frozen=True)
class RiverReference:
    route: np.ndarray
    length: np.ndarray
    unit: np.ndarray
    chainage: np.ndarray

    def project(self, points):
        return project_to_route(points, self.route, self.length, self.unit, self.chainage)

    @classmethod
    def from_route(cls, route):
        delta = np.diff(route, axis=0)
        length = np.linalg.norm(delta, axis=1)
        return cls(route, length, delta / length[:, None], np.r_[0, np.cumsum(length)])

    def coordinates(self, stations):
        return np.column_stack([np.interp(stations, self.chainage, self.route[:, axis]) for axis in (0, 1)])


@dataclass(frozen=True)
class BankWidths:
    reference: RiverReference
    stations: np.ndarray
    widths: np.ndarray

    def contains(self, points, upstream_station, downstream_station):
        station, side, distance = self.reference.project(points)
        allowed = np.zeros(len(points))
        for index, on_bank in enumerate((side >= 0, side < 0)):
            allowed[on_bank] = np.interp(station[on_bank], self.stations[index], self.widths[index])
        return ((distance <= allowed + 1e-8) & (station >= upstream_station) & (station <= downstream_station))


def sample_brackets(track, samples, target, depth, owner, inverse, window, upstream, downstream, reach, fill_values):
    col, row = inverse * tuple(track.T)
    row = np.floor(row - window.row_off).astype(np.intp)
    col = np.floor(col - window.col_off).astype(np.intp)
    inside = (row >= 0) & (col >= 0) & (row < depth.shape[0]) & (col < depth.shape[1])
    row, col, samples = row[inside], col[inside], samples[inside]
    observed = owner[row, col] != 0
    row, col, samples = row[observed], col[observed], samples[observed]
    out = np.full(len(target), np.nan, dtype=np.float32)
    if fill_values != "linear":
        from_upstream = fill_values == "values_from_upstream"
        side = owner[row, col] == (upstream if from_upstream else downstream)
        row, col, samples = row[side], col[side], samples[side]
        index = (np.searchsorted(samples, target, side="right") - 1 if from_upstream
                 else np.searchsorted(samples, target, side="left"))
        matched = np.flatnonzero((index >= 0) & (index < len(samples)))
        link = index[matched]
        close = np.abs(samples[link] - target[matched]) <= reach
        out[matched[close]] = depth[row[link[close]], col[link[close]]]
        return out
    after = np.searchsorted(samples, target, side="right")
    possible = np.flatnonzero((after > 0) & (after < len(samples)))
    last = after[possible]
    first = last - 1
    distance = samples[last] - samples[first]
    pair = ((owner[row[first], col[first]] == upstream)
            & (owner[row[last], col[last]] == downstream) & (distance <= reach))
    selected, first, last = possible[pair], first[pair], last[pair]
    a, b = depth[row[first], col[first]], depth[row[last], col[last]]
    out[selected] = a + (target[selected] - samples[first]) / distance[pair] * (b - a)
    return out


def bank_link_profiles(points, vertices):
    """Return depths and distances on the two straight outer links."""
    profiles, distances = [], []
    for first, last in ((0, 1), (3, 2)):
        start, stop = vertices[first, :2], vertices[last, :2]
        delta = stop - start
        length_squared = delta @ delta
        fraction = np.clip((points - start) @ delta / length_squared, 0, 1) if length_squared else 0
        nearest = start + np.asarray(fraction)[..., None] * delta
        distances.append(np.linalg.norm(points - nearest, axis=1))
        a, b = vertices[first, 2], vertices[last, 2]
        profiles.append(np.broadcast_to(a + fraction * (b - a), len(points)))
    return np.array(profiles), np.array(distances)


def blend_with_bank_links(points, vertices, along, distance, route, length, unit, chainage):
    """Use river distance between the original edges when a track has no bracket."""
    sections = np.stack((vertices[[0, 3]].mean(axis=0), vertices[[1, 2]].mean(axis=0)))
    edge_distance, _, _ = project_to_route(sections[:, :2], route, length, unit, chainage)
    span = edge_distance[1] - edge_distance[0]
    if span <= 0:
        return np.full(len(points), np.nan)
    fraction = np.clip((along - edge_distance[0]) / span, 0, 1)
    center = sections[0, 2] + fraction * (sections[1, 2] - sections[0, 2])
    bank_depth, bank_distance = bank_link_profiles(points, vertices)
    nearest = np.argmin(bank_distance, axis=0)
    index = (nearest, np.arange(len(points)))
    bank_distance, bank_depth = bank_distance[index], bank_depth[index]
    width = distance + bank_distance
    weight = np.divide(distance, width, out=np.zeros_like(distance), where=width > 0)
    return center + weight * (bank_depth - center)


def interpolate_along_river(depth, owner, xy, reference, transform_, window, upstream, downstream, reach,
                            fill_values, bank_vertices):
    """Sample curved tracks parallel to the mapped centerline."""
    resolution = transform_.a
    inverse = ~transform_
    along, cross, distance = reference.project(xy)
    result = np.full(len(xy), np.nan, dtype=np.float32)
    cells = np.flatnonzero(distance <= reach)
    if not cells.size:
        return result

    first = max(0, along[cells].min() - reach)
    last = min(reference.chainage[-1], along[cells].max() + reach)
    steps = np.arange(math.floor(first * 2 / resolution), math.ceil(last * 2 / resolution) + 1)
    samples = np.unique(np.clip(steps * resolution / 2, 0, reference.chainage[-1]))
    track = reference.coordinates(samples)
    segment = np.clip(np.searchsorted(reference.chainage, samples, side="right") - 1, 0, len(reference.length) - 1)
    tangent = reference.unit[segment].copy()
    bend = np.searchsorted(reference.chainage, samples)
    near = (bend > 0) & (bend < len(reference.length))
    near[near] &= np.abs(reference.chainage[bend[near]] - samples[near]) <= resolution / 2
    tangent[near] = reference.unit[bend[near] - 1] + reference.unit[bend[near]]
    norm = np.linalg.norm(tangent, axis=1)
    tangent[norm == 0] = reference.unit[segment[norm == 0]]
    normal = tangent[:, [1, 0]] * [-1, 1] / np.linalg.norm(tangent, axis=1)[:, None]

    values = sample_brackets(track, samples, along[cells], depth, owner, inverse, window, upstream,
                             downstream, reach, fill_values)
    offset = np.rint(cross[cells] / resolution).astype(np.intp)
    order = np.argsort(offset, kind="stable")
    for group in np.split(order, np.flatnonzero(np.diff(offset[order])) + 1):
        if offset[group[0]] == 0:
            continue
        shifted = track + normal * (offset[group[0]] * resolution)
        estimates = sample_brackets(shifted, samples, along[cells[group]], depth, owner, inverse, window,
                                    upstream, downstream, reach, fill_values)
        valid = np.isfinite(estimates)
        values[group[valid]] = estimates[valid]
    if fill_values == "linear":
        missing = ~np.isfinite(values)
        indices = cells[missing]
        if indices.size:
            values[missing] = blend_with_bank_links(xy[indices], bank_vertices, along[indices], distance[indices],
                                                   reference.route, reference.length, reference.unit,
                                                   reference.chainage)
    result[cells] = values
    return result
