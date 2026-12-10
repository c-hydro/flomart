"""Convert FloMart geographic info files from MATLAB to NetCDF4."""

from pathlib import Path
from tempfile import TemporaryDirectory

import h5py
from netCDF4 import Dataset
import numpy as np
from rasterio.crs import CRS
from scipy.io import loadmat

from app_flomart_geo.utils.project import publish

RASTER = "AreeCompetenza"
BOUNDS = ("LonLL", "LatLL", "LonUR", "LatUR")
COORDINATES = {"Lon_dominio_UTM": "projection_x_coordinate", "Lat_dominio_UTM": "projection_y_coordinate"}
AREA_MAPS = ("mappa_aree", "mappa_aree_allargata")
SECTION_FIELDS = (
    "nomi_sezioni_sort", "bacino_sezione_sort", "drainage_area_section_km2",
    "indici", "indici_sort", "a1dQindex", "a1dQindex_sort",
)


def hdf_value(dataset):
    values = dataset[...]
    if dataset.attrs.get("MATLAB_class") == b"char":
        return values.ravel().astype("<u2").tobytes().decode("utf-16-le").rstrip("\0")
    if h5py.check_dtype(ref=dataset.dtype):
        return np.array([matlab_scalar(hdf_value(dataset.file[ref])) for ref in values.T.ravel()])
    return values.T


def matlab_scalar(value):
    values = np.asarray(value)
    if values.size != 1:
        raise ValueError(f"Expected a single MATLAB cell value, got shape {values.shape}")
    return values.item()


def write_variable(target, name, values, dimensions=()):
    values = np.asarray(values)
    if values.dtype.kind == "U":
        variable = target.createVariable(name, str, dimensions)
        variable[...] = values.astype(object) if dimensions else values.item()
    elif values.dtype.kind in "iuf":
        variable = target.createVariable(name, values.dtype.name, dimensions)
        variable[...] = values
    else:
        raise ValueError(f"{name}: unsupported MATLAB field type {values.dtype}")
    return variable


def write_grid_metadata(target, fields, width, height, row_order):
    west, south, east, north = [float(matlab_scalar(fields[name])) for name in BOUNDS]
    if not (np.isfinite([west, south, east, north]).all() and west < east and south < north):
        raise ValueError("Invalid projected bounds in the MAT file")
    epsg = int(matlab_scalar(fields["EPSG_domain"]))
    projection = CRS.from_epsg(epsg)
    if not projection.is_projected or projection.linear_units_factor[1] != 1:
        raise ValueError("Expected a projected EPSG coordinate system in metres")
    crs = target.createVariable("crs", "i4")
    crs.assignValue(0)
    crs.crs_wkt = crs.spatial_ref = projection.to_wkt()
    if 1 <= epsg % 100 <= 60 and epsg // 100 in (326, 327):
        crs.setncatts({
            "grid_mapping_name": "transverse_mercator",
            "longitude_of_central_meridian": (epsg % 100) * 6 - 183,
            "latitude_of_projection_origin": 0.0, "scale_factor_at_central_meridian": 0.9996,
            "false_easting": 500000.0, "false_northing": 0.0 if epsg < 32700 else 10000000.0,
            "semi_major_axis": 6378137.0, "inverse_flattening": 298.257223563,
        })
    x = west + (np.arange(width) + 0.5) * (east - west) / width
    y = south + (np.arange(height) + 0.5) * (north - south) / height
    if row_order == "north_to_south":
        y = y[::-1]
    for axis, values in (("x", x), ("y", y)):
        target.createDimension(axis, values.size)
        coordinate = write_variable(target, axis, values, (axis,))
        coordinate.axis = axis.upper()
        coordinate.standard_name = f"projection_{axis}_coordinate"
        coordinate.units = "m"


def write_fields(target, fields):
    coarse_shape = fields["Lon_dominio_UTM"].shape
    if len(coarse_shape) != 2 or fields["Lat_dominio_UTM"].shape != coarse_shape:
        raise ValueError("Expected co-registered two-dimensional coarse-grid coordinates")
    coarse_dims = ("coarse_row", "coarse_col")
    for dimension, length in zip(coarse_dims, coarse_shape):
        target.createDimension(dimension, length)

    target.createDimension("section", np.size(fields["nomi_sezioni_sort"]))
    for name, value in fields.items():
        if np.asarray(value).dtype.kind == "O":
            value = np.array([matlab_scalar(item) for item in value.ravel()])

        if name in SECTION_FIELDS:
            values = np.asarray(value).ravel()
            if values.size != len(target.dimensions["section"]):
                raise ValueError(f"{name}: size differs from the section name list")
            variable = write_variable(target, name, values, ("section",))
        elif name in COORDINATES or (name in AREA_MAPS and value.shape == coarse_shape):
            variable = write_variable(target, name, value, coarse_dims)
        elif np.size(value) == 1 and name not in AREA_MAPS:
            variable = write_variable(target, name, matlab_scalar(value))
        else:
            # Some legacy masks and the coarse coordinates have different sizes.
            dimensions = tuple(f"{name}_dim_{index}" for index in range(value.ndim))
            for dimension, length in zip(dimensions, value.shape):
                target.createDimension(dimension, length)
            variable = write_variable(target, name, value, dimensions)

        if name in COORDINATES:
            variable.standard_name = COORDINATES[name]
        if name in BOUNDS or name in COORDINATES:
            variable.units = "m"
        if name == "drainage_area_section_km2":
            variable.units = "km2"
        if name in AREA_MAPS and variable.dimensions == coarse_dims:
            variable.grid_mapping = "crs"
            variable.coordinates = " ".join(COORDINATES)


def write_netcdf(path, source_name, domain, fields, raster, row_order, *, matlab_hdf):
    if raster.ndim != 2 or not all(raster.shape) or raster.dtype.kind not in "iuf":
        raise ValueError(f"{RASTER}: expected a nonempty two-dimensional numeric raster")
    height, width = raster.shape[::-1] if matlab_hdf else raster.shape
    block_height = min(512, height)
    with Dataset(path, "w", format="NETCDF4") as target:
        target.Conventions = "CF-1.8"
        target.title = f"FLOMART {domain} geographic information"
        target.source = source_name
        target.raster_row_order = row_order
        target.array_layout = "Raster arrays use MATLAB row/column order; section vectors use source order."
        write_grid_metadata(target, fields, width, height, row_order)
        write_fields(target, fields)
        area = target.createVariable(
            RASTER, raster.dtype.name, ("y", "x"), compression="zlib", complevel=1,
            chunksizes=(block_height, min(512, width)),
        )
        area.grid_mapping = "crs"
        area.long_name = "Fine-grid assignment area IDs (zero is unassigned)"
        for start in range(0, height, block_height):
            rows = slice(start, min(start + block_height, height))
            area[rows, :] = raster[:, rows].T if matlab_hdf else raster[rows, :]


def convert_mat_to_netcdf(source, destination, *, domain, row_order="north_to_south", overwrite=False):
    """Export a classic or v7.3 FloMart info file, preserving source values and row order."""
    source, destination = Path(source), Path(destination)
    if source.resolve() == destination.resolve() or destination.is_symlink():
        raise ValueError(f"Invalid NetCDF destination: {destination}")
    if destination.exists() and not overwrite:
        raise FileExistsError(f"Output already exists: {destination}. Use --overwrite to replace it.")
    if row_order not in ("north_to_south", "south_to_north"):
        raise ValueError("raster_row_order must be north_to_south or south_to_north")
    if not source.is_file():
        raise FileNotFoundError(f"Source MAT file does not exist: {source}")

    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".info-", dir=destination.parent) as work:
        staged = Path(work) / destination.name
        if h5py.is_hdf5(source):
            with h5py.File(source, "r") as contents:
                fields = {name: hdf_value(value) for name, value in contents.items()
                          if name not in ("#refs#", RASTER)}
                write_netcdf(staged, source.name, domain, fields, contents[RASTER], row_order, matlab_hdf=True)
        else:
            contents = loadmat(source)
            raster = contents.pop(RASTER)
            fields = {name: value for name, value in contents.items() if not name.startswith("__")}
            write_netcdf(staged, source.name, domain, fields, raster, row_order, matlab_hdf=False)
        publish(staged, destination, overwrite)
