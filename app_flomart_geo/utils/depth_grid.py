"""Align and read the original depth rasters and select their facing edges."""

import math

import numpy as np
import rasterio
from scipy.ndimage import binary_fill_holes, find_objects, label
from rasterio.enums import MaskFlags, Resampling
from rasterio.transform import from_origin
from rasterio.coords import disjoint_bounds
from rasterio.vrt import WarpedVRT
from rasterio.windows import Window, bounds as window_bounds, from_bounds

# method to create output grid
def output_grid(paths, resolution_m):
    crs = None
    bounds = []
    for path in dict.fromkeys(paths):
        with rasterio.open(path) as src:
            if crs is None:
                crs = src.crs
                if crs is None or not crs.is_projected:
                    raise ValueError("Provide rasters with a common projected CRS")
            affine = src.transform
            if src.crs != crs or src.count != 1:
                raise ValueError(f"{src.name} must be single-band in {crs}")
            if affine.b != 0 or affine.d != 0 or affine.a <= 0 or affine.e >= 0:
                raise ValueError(f"{src.name} must use a north-up, unrotated grid")
            if src.scales != (1.0,) or src.offsets != (0.0,):
                raise ValueError(f"{src.name} must store unscaled depth values")
            bounds.append(src.bounds)
    resolution = resolution_m / crs.linear_units_factor[1]
    bbox = (min(extent.left for extent in bounds), min(extent.bottom for extent in bounds),
            max(extent.right for extent in bounds), max(extent.top for extent in bounds))
    left, bottom = (math.floor(value / resolution) for value in bbox[:2])
    right, top = (math.ceil(value / resolution) for value in bbox[2:])
    grid = dict(crs=crs, transform=from_origin(left * resolution, top * resolution, resolution, resolution),
                width=right - left, height=top - bottom)
    return grid, bbox

# method to read tile(s)
def open_tiles(stack, paths, grid):
    tiles = []
    for path in paths:
        src = stack.enter_context(rasterio.open(path))
        nodata = None if MaskFlags.per_dataset in src.mask_flag_enums[0] else src.nodata
        vrt = stack.enter_context(WarpedVRT(src, **grid, dtype="float32", src_nodata=nodata,
                                             nodata=np.nan, resampling=Resampling.nearest))
        tiles.append((src.bounds, vrt))
    return tiles


def relative_slices(window, parent):
    row, col = int(window.row_off - parent.row_off), int(window.col_off - parent.col_off)
    return slice(row, row + int(window.height)), slice(col, col + int(window.width))


def dilate_pixels(mask, radius):
    height, width = mask.shape
    grown = mask.copy()
    for row in range(-min(radius, height - 1), min(radius, height - 1) + 1):
        span = min(width - 1, math.isqrt(radius * radius - row * row))
        for col in range(-span, span + 1):
            if row or col:
                grown[max(row, 0):height + min(row, 0), max(col, 0):width + min(col, 0)] |= (
                    mask[max(-row, 0):height + min(-row, 0), max(-col, 0):width + min(-col, 0)])
    return grown


BACKGROUND_CONNECTIVITY = np.ones((3, 3), dtype=bool)


def boundary_belt(mask, source, radius):
    """Extend the outer boundary near the facing tiles, including their valid cells."""
    if not radius or not mask.any():
        return np.zeros_like(mask)
    exterior = ~binary_fill_holes(mask, structure=BACKGROUND_CONNECTIVITY)
    return exterior & dilate_pixels(mask, radius) & dilate_pixels(source, radius)


def fill_mask_holes(mask, max_rows, max_cols):
    """Fill small background components that do not connect to the window edge."""
    labels, _ = label(~mask, structure=BACKGROUND_CONNECTIVITY)
    height, width = mask.shape
    count = 0
    for identifier, (rows, cols) in enumerate(find_objects(labels), 1):
        if (0 < rows.start < rows.stop < height and 0 < cols.start < cols.stop < width
                and rows.stop - rows.start <= max_rows and cols.stop - cols.start <= max_cols):
            hole = labels[rows, cols] == identifier
            mask[rows, cols] |= hole
            count += int(np.count_nonzero(hole))
    return count


def expanded_window(window, radius, width, height):
    left = max(0, window.col_off - radius)
    top = max(0, window.row_off - radius)
    right = min(width, window.col_off + window.width + radius)
    bottom = min(height, window.row_off + window.height + radius)
    return Window(left, top, right - left, bottom - top)


def source_band(src, window):
    band = src.read(1, window=window, masked=True)
    values = band.data
    valid = ~np.ma.getmaskarray(band) & np.isfinite(values) & (values >= 0)
    return values, valid


def mosaic_window(tiles, window, transform):
    """Keep the first valid depth in the configured downstream-first order."""
    shape = (int(window.height), int(window.width))
    depth = np.full(shape, np.nan, dtype=np.float32)
    owner = np.zeros(shape, dtype=np.uint16)
    bounds = window_bounds(window, transform)
    for index, (extent, src) in enumerate(tiles, 1):
        if not disjoint_bounds(bounds, extent):
            values, valid = source_band(src, window)
            valid &= owner == 0
            depth[valid] = values[valid]
            owner[valid] = index
    return depth, owner


def line_pixels(start_row, start_col, stop_row, stop_col):
    row_span, col_span = stop_row - start_row, stop_col - start_col
    steps = max(abs(row_span), abs(col_span), 1)
    ticks = np.arange(steps + 1)
    rows = start_row + (row_span * ticks + steps // 2) // steps
    cols = start_col + (col_span * ticks + steps // 2) // steps
    return rows, cols, ticks / steps


def tile_front(tile, neighbor_extent, transform, direction, upstream, max_gap):
    extent, src = tile
    distance = (max_gap + 1) * transform.a
    left = max(extent.left, neighbor_extent.left - distance)
    bottom = max(extent.bottom, neighbor_extent.bottom - distance)
    right = min(extent.right, neighbor_extent.right + distance)
    top = min(extent.top, neighbor_extent.top + distance)
    if left >= right or bottom >= top:
        return np.empty((0, 2), dtype=np.intp)

    region = from_bounds(left, bottom, right, top, transform)
    c0 = max(0, math.floor(region.col_off))
    r0 = max(0, math.floor(region.row_off))
    c1 = min(src.width, math.ceil(region.col_off + region.width))
    r1 = min(src.height, math.ceil(region.row_off + region.height))
    transpose, reverse = direction
    sign = -1 if reverse else 1
    facing = sign if upstream else -sign
    size = src.width if transpose else src.height
    front = np.full(size, np.iinfo(np.intp).min, dtype=np.intp)
    for row_off in range(r0, r1, 512):
        for col_off in range(c0, c1, 512):
            window = Window(col_off, row_off, min(512, c1 - col_off), min(512, r1 - row_off))
            _, valid = source_band(src, window)
            row, col = np.nonzero(valid)
            row += row_off
            col += col_off
            across, along = (col, row) if transpose else (row, col)
            np.maximum.at(front, across, facing * along)
    across = np.flatnonzero(front != np.iinfo(np.intp).min)
    along = facing * front[across]
    return np.column_stack((across, sign * along))


def vertex_coordinates(vertices, transform):
    row, col, depth = np.asarray(vertices).T
    x, y = transform * (col + 0.5, row + 0.5)
    return np.column_stack((x, y, depth))


def inside_bank_links(rows, cols, vertices):
    """Include the original polygon and its two rasterized bank links."""
    inside = np.zeros(len(rows), dtype=bool)
    for triangle in ((0, 1, 2), (0, 2, 3)):
        points = [vertices[index][:2] for index in triangle]
        (r0, c0), (r1, c1), (r2, c2) = points
        area = (r1 - r0) * (c2 - c0) - (r2 - r0) * (c1 - c0)
        if area == 0:
            continue
        wb = (rows - r0) * (c2 - c0) - (cols - c0) * (r2 - r0)
        wc = (cols - c0) * (r1 - r0) - (rows - r0) * (c1 - c0)
        sign = 1 if area > 0 else -1
        inside |= (sign * wb >= 0) & (sign * wc >= 0) & (sign * (area - wb - wc) >= 0)
    stride = max(cols.max(), *(vertex[1] for vertex in vertices)) + 1
    requested = rows * stride + cols
    for start, stop in ((0, 1), (3, 2)):
        row, col, _ = line_pixels(*vertices[start][:2], *vertices[stop][:2])
        inside |= np.isin(requested, row * stride + col)
    return inside
