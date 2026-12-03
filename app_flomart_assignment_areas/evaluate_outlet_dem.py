"""Evaluate potential outlet inundation at a specified water-surface elevation."""

import argparse
import json
import math
import os
from pathlib import Path
from tempfile import TemporaryDirectory


def evaluate(dem, bbox, seed, water_level, output=None):
    import numpy as np
    import rasterio
    from rasterio.windows import Window, from_bounds
    from scipy.ndimage import binary_propagation

    west, south, east, north = bbox
    x, y = seed
    if not all(math.isfinite(value) for value in (*bbox, *seed, water_level)):
        raise ValueError("Bounding box, seed coordinates and water level must be finite")
    if not (west <= x < east and south < y <= north):
        raise ValueError("The seed must lie inside the outlet bounding box")

    with rasterio.open(dem) as source:
        crs = source.crs
        affine = source.transform
        if not crs or not crs.is_projected or not math.isclose(crs.linear_units_factor[1], 1.0):
            raise ValueError("Use a DEM in a projected CRS with metre units")
        if affine.b != 0 or affine.d != 0 or affine.a <= 0 or affine.e >= 0:
            raise ValueError("Use a north-up, unrotated DEM")
        bounds = source.bounds
        if not (bounds.left <= west < east <= bounds.right and bounds.bottom <= south < north <= bounds.top):
            raise ValueError("The DEM must cover the whole outlet bounding box")
        fractional = from_bounds(*bbox, transform=affine)
        left = max(0, math.floor(fractional.col_off))
        top = max(0, math.floor(fractional.row_off))
        right = min(source.width, math.ceil(fractional.col_off + fractional.width))
        bottom = min(source.height, math.ceil(fractional.row_off + fractional.height))
        window = Window(left, top, right - left, bottom - top)
        elevation = source.read(1, window=window, masked=True)
        transform = source.window_transform(window)
        row, col = source.index(x, y)

    valid = ~np.ma.getmaskarray(elevation) & np.isfinite(elevation.data)
    low = valid & (elevation.data <= water_level)
    origin = (row - top, col - left)
    if not (0 <= origin[0] < low.shape[0] and 0 <= origin[1] < low.shape[1] and low[origin]):
        raise ValueError("The seed must fall on a valid DEM cell at or below the water level")
    seeds = np.zeros(low.shape, dtype=bool)
    seeds[origin] = True
    # Four-neighbour connectivity requires a shared cell edge.
    connected = binary_propagation(seeds, mask=low)
    pixels = int(np.count_nonzero(connected))
    if output is not None:
        if output.suffix.lower() not in (".tif", ".tiff"):
            raise ValueError("--output must end in .tif or .tiff")
        if output.exists() or output.is_symlink():
            raise FileExistsError(f"{output} already exists")
        output.parent.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(dir=output.parent) as temp:
            staged = Path(temp) / "outlet.tif"
            with rasterio.open(staged, "w", driver="GTiff", crs=crs, transform=transform,
                               height=connected.shape[0], width=connected.shape[1], count=1,
                               dtype="uint8", nodata=255, compress="deflate") as target:
                target.write(np.where(valid, connected, 255).astype(np.uint8), 1)
                target.set_band_description(1, "Potential outlet inundation mask")
            os.link(staged, output)

    return {
        "water_level_m": water_level,
        "valid_dem_pixels": int(np.count_nonzero(valid)),
        "pixels_at_or_below_water_level": int(np.count_nonzero(low)),
        "connected_pixels": pixels,
        "connected_area_km2": pixels * abs(affine.a * affine.e) / 1e6,
        "connected_area_touches_box_edge": bool(
            connected[0].any() or connected[-1].any() or connected[:, 0].any() or connected[:, -1].any()
        ),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--enable", action="store_true", help="Run the optional outlet evaluation")
    parser.add_argument("--dem", type=Path, help="DEM with elevations in metres")
    parser.add_argument("--bbox", type=float, nargs=4, metavar=("WEST", "SOUTH", "EAST", "NORTH"),
                        help="Outlet search box in the DEM's projected coordinates")
    parser.add_argument("--seed", type=float, nargs=2, metavar=("X", "Y"),
                        help="Point in the outlet channel in the DEM's projected coordinates")
    parser.add_argument("--water-level", type=float, help="Water-surface elevation in the DEM's vertical datum")
    parser.add_argument("--output", type=Path, help="Optional GeoTIFF mask")
    args = parser.parse_args()
    if not args.enable:
        print("Outlet DEM evaluation is disabled. Pass --enable to run it.")
        return
    if any(value is None for value in (args.dem, args.bbox, args.seed, args.water_level)):
        parser.error("--enable requires --dem, --bbox, --seed and --water-level")
    try:
        result = evaluate(args.dem, args.bbox, args.seed, args.water_level, args.output)
    except (ImportError, OSError, ValueError) as error:
        parser.exit(1, f"Outlet DEM evaluation failed: {error}\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
