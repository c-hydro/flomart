"""Hydrological grid operations used to build FloMart competence areas."""

import h5py
import numpy as np
import rasterio
from rasterio.warp import transform
from scipy.io import loadmat

# Continuum keypad directions. Each offset locates a neighbour that drains
# into the current cell if its pointer has the indicated value.
UPSTREAM = ((-1, -1, 3), (-1, 0, 2), (-1, 1, 1),
            (0, -1, 6), (0, 1, 4),
            (1, -1, 9), (1, 0, 8), (1, 1, 7))


class SourceGrid:
    def __init__(self, settings, resolve):
        self.settings = settings
        self.resolve = resolve
        self.pointers, self.transform = self.read_raster(resolve(settings["pointers"]))
        self.area = self.read_aligned(settings["area"])
        self.lat = self.read_aligned(settings["latitude"], "Latdem")
        self.lon = self.read_aligned(settings["longitude"], "Londem")

    @staticmethod
    def read_raster(path):
        with rasterio.open(path) as dataset:
            return dataset.read(1, masked=True).astype(float).filled(np.nan), dataset.transform

    def read_aligned(self, filename, variable=None):
        path = self.resolve(filename)
        if path.suffix.lower() == ".mat":
            if variable is None:
                raise ValueError(f"No MAT variable specified for {path}")
            if h5py.is_hdf5(path):
                with h5py.File(path) as source:
                    values = source[variable][:].T
            else:
                values = loadmat(path, variable_names=[variable])[variable]
            values = np.asarray(values, dtype=float)
            values[values == -9999] = np.nan
        else:
            values, transform = self.read_raster(path)
            if not transform.almost_equals(self.transform, precision=1e-8):
                raise ValueError(f"{path} is offset from the pointer grid")
        if values.shape != self.pointers.shape:
            raise ValueError(f"{path} has shape {values.shape}, expected {self.pointers.shape}")
        return values

    def qindex(self, settings):
        if settings is None:
            return np.full(self.pointers.shape, -9999.0)
        if "drained_area" in settings:
            area = self.read_aligned(settings["drained_area"])
            return settings["coefficient"] * np.where(area >= 0, area, np.nan) ** settings["exponent"]
        return self.read_aligned(settings["path"], settings.get("variable", "a2dQindice"))

    def section_cells(self, sections, row_origin):
        if row_origin not in ("north", "south"):
            raise ValueError("section_row_origin must be north or south")
        nrows, ncols = self.pointers.shape
        cells = []
        candidates = None
        for section in sections:
            if "row" in section or "column" in section:
                row, col = section["row"], section["column"]
                if type(row) is not int or type(col) is not int:
                    raise ValueError(f"{section['name']} requires integer row and column")
                row = row - 1 if row_origin == "north" else nrows - row
                col -= 1
            else:
                if candidates is None:
                    channel = self.read_aligned(self.settings["choice"]) == 1
                    channel &= (np.abs(self.lat) <= 90) & (np.abs(self.lon) <= 180)
                    # MATLAB resolves a tie in column-major order.
                    cols, rows = np.nonzero(channel.T)
                    if not rows.size:
                        raise ValueError("Choice grid contains no channel cells with valid coordinates")
                    candidates = rows, cols, self.lat[rows, cols], self.lon[rows, cols]
                rows, cols, lat, lon = candidates
                if not (-180 <= section["lon"] <= 180 and -90 <= section["lat"] <= 90):
                    raise ValueError(f"Invalid longitude or latitude for {section['name']}")
                nearest = np.argmin((lat - section["lat"]) ** 2 + (lon - section["lon"]) ** 2)
                row, col = rows[nearest], cols[nearest]
            if not (0 <= row < nrows and 0 <= col < ncols and np.isfinite(self.area[row, col])):
                raise ValueError(f"Invalid source-grid cell for {section['name']}")
            cells.append((row, col))
        if len(set(cells)) != len(cells):
            raise ValueError("Control sections must occupy distinct grid cells")
        return cells


def crop_grid(lat, lon, bounds):
    """Reproduce the inclusive MATLAB window on north-up Continuum grids."""
    west, south, east, north = bounds
    if not (-180 <= west < east <= 180 and -90 <= south < north <= 90):
        raise ValueError("bounds must be [west, south, east, north] in WGS84 degrees")
    row = lat[:, 0]
    col = lon[0, :]
    edges = (
        (row > north) & (row < north + 100) & (row <= 90),
        (row > south) & (row < south + 100) & (row <= 90),
        (col < west) & (col > west - 100) & (col >= -180),
        np.any((lon < east) & (lon > east - 100) & (lon >= -180), axis=0),
    )
    indices = [np.flatnonzero(edge) for edge in edges]
    if any(len(edge) == 0 for edge in indices):
        raise ValueError("Cannot locate crop bounds on the latitude/longitude grids")
    top, bottom, left, right = (edge[-1] for edge in indices)
    if top >= bottom or left >= right:
        raise ValueError("Crop must span at least two rows and columns")
    return slice(top, bottom + 1), slice(left, right + 1)


def delineate(pointers, cells):
    """Assign the smallest upstream basin first where sections are nested."""
    valid = np.isfinite(pointers) & (pointers > 0)
    if np.any(valid & ~np.isin(pointers, [1, 2, 3, 4, 6, 7, 8, 9])):
        raise ValueError("Pointer grid contains codes outside Continuum's D8 convention")
    padded = np.pad(np.where(valid, pointers, 0).astype(np.uint8), 1)
    width = padded.shape[1]
    directions = [(row * width + col, code) for row, col, code in UPSTREAM]
    flow = padded.ravel()
    basins = []
    for row, col in cells:
        outlet = (row + 1) * width + col + 1
        visited = {outlet}
        pending = [outlet]
        while pending:
            pixel = pending.pop()
            for offset, code in directions:
                neighbour = pixel + offset
                if flow[neighbour] == code and neighbour not in visited:
                    visited.add(neighbour)
                    pending.append(neighbour)
        rows, cols = np.divmod(np.fromiter(visited, dtype=np.intp), width)
        basins.append((rows - 1, cols - 1))

    order = sorted(range(len(basins)), key=lambda index: len(basins[index][0]))
    labels = np.zeros(pointers.shape, dtype=np.uint16)
    for rank in reversed(range(len(order))):
        labels[basins[order[rank]]] = rank + 1
    return labels, order


def extend_areas(labels, overrides, expanded_shape=None):
    """Extend the first and last occupied cell of each column and row."""
    expanded = labels.copy()
    for source, destination in ((labels.T, expanded.T), (labels, expanded)):
        for line, target in zip(source, destination):
            occupied = np.flatnonzero(line)
            if occupied.size:
                first, last = occupied[0], occupied[-1]
                if first:
                    target[first - 1] = line[first]
                if last + 1 < line.size:
                    target[last + 1] = line[last]
    if expanded_shape is not None:
        rows, cols = expanded_shape
        if rows < labels.shape[0] or cols < labels.shape[1]:
            raise ValueError("expanded_shape must contain the whole source crop")
        expanded = np.pad(expanded, ((0, rows - labels.shape[0]), (0, cols - labels.shape[1])))
    for item in overrides:
        top, bottom = item["rows"]
        left, right = item["columns"]
        if not (1 <= top <= bottom <= expanded.shape[0] and 1 <= left <= right <= expanded.shape[1]):
            raise ValueError(f"Area override {item} extends outside the expanded grid")
        expanded[top - 1:bottom, left - 1:right] = item["label"]
    return expanded


def projected_axes(bounds, epsg, shape, projected_bounds=None):
    if projected_bounds is None:
        west, south, east, north = bounds
        (left, right), (bottom, top) = transform("EPSG:4326", f"EPSG:{epsg}",
                                                [west, east], [south, north])
    else:
        left, bottom, right, top = projected_bounds
    if not np.all(np.isfinite([left, bottom, right, top])) or right <= left or top <= bottom:
        raise ValueError("Projected crop has invalid bounds")
    rows, cols = shape
    return np.linspace(left, right, cols), np.linspace(bottom, top, rows)
