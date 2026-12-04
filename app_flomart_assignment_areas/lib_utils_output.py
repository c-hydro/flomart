"""Write legacy FloMart MAT fields and hydraulic-grid GeoTIFFs."""

from contextlib import contextmanager, nullcontext

import h5py
import numpy as np
import rasterio
from rasterio.transform import array_bounds
from rasterio.warp import calculate_default_transform, reproject
from rasterio.windows import transform as window_transform
from scipy.io import savemat


@contextmanager
def mat73(path):
    """MATLAB v7.3 stores column-major arrays in reversed dimension order."""
    with h5py.File(path, "w", userblock_size=512) as target:
        yield target
    description = b"MATLAB 7.3 MAT-file, Platform: Python, HDF5 schema 1.00 ."
    with path.open("r+b") as handle:
        handle.write(description.ljust(116) + bytes(8) + b"\x00\x02IM")


def numeric(target, name, values):
    dataset = target.create_dataset(name, data=np.atleast_2d(values).T.astype(np.float64))
    dataset.attrs["MATLAB_class"] = np.bytes_("double")


def matlab_string(target, name, value):
    chars = np.frombuffer(value.encode("utf-16-le"), dtype="<u2")
    dataset = target.create_dataset(name, data=chars[:, None])
    dataset.attrs["MATLAB_class"] = np.bytes_("char")
    dataset.attrs["MATLAB_int_decode"] = np.int32(2)
    return dataset


def cell_row(target, name, values):
    refs = target.require_group("#refs#")
    dataset = target.create_dataset(name, (len(values), 1), dtype=h5py.ref_dtype)
    dataset.attrs["MATLAB_class"] = np.bytes_("cell")
    for index, value in enumerate(values):
        member = f"{name}_{index}"
        if isinstance(value, str):
            matlab_string(refs, member, value)
        else:
            numeric(refs, member, value)
        dataset[index, 0] = refs[member].ref


def hydraulic_dataset(target, width, height):
    dataset = target.create_dataset(
        "AreeCompetenza", (width, height), dtype="uint16",
        chunks=(min(1024, width), min(512, height)), compression="gzip", shuffle=True,
    )
    dataset.attrs["MATLAB_class"] = np.bytes_("uint16")
    return dataset


def nearest(axis, positions):
    delta = (axis[-1] - axis[0]) / (len(axis) - 1)
    return np.clip(np.floor((positions - axis[0]) / delta + 0.5).astype(np.intp),
                   0, len(axis) - 1)


def hazard_grid(path, crs):
    with rasterio.open(path) as reference:
        affine = reference.transform
        if reference.crs is not None and reference.crs != crs:
            raise ValueError(f"Hazard CRS {reference.crs} does not match {crs}")
        if affine.b != 0 or affine.d != 0 or affine.a <= 0 or affine.e >= 0:
            raise ValueError("Hazard grid must be north-up and unrotated")
        return affine, reference.width, reference.height


def project_areas(labels, transform, window, source_epsg, target_epsg, hazard_path=None):
    source_transform = window_transform(window, transform)
    height, width = labels.shape
    bounds = array_bounds(height, width, source_transform)
    source_crs = rasterio.crs.CRS.from_epsg(source_epsg)
    target_crs = rasterio.crs.CRS.from_epsg(target_epsg)
    if hazard_path is None:
        target_transform, width, height = calculate_default_transform(
            source_crs, target_crs, width, height, *bounds,
        )
    else:
        target_transform, width, height = hazard_grid(hazard_path, target_crs)
    projected = np.zeros((height, width), dtype=labels.dtype)
    reproject(labels, projected, src_transform=source_transform, src_crs=source_crs,
              dst_transform=target_transform, dst_crs=target_crs, dst_nodata=0)
    return projected, target_transform


def write_outputs(folder, domain, hazard_path, zero_name, epsg, labels, expanded, axes, metadata,
                  projected=None, measure_coverage=False):
    x, y = axes
    crs = rasterio.crs.CRS.from_epsg(epsg)
    if projected is None:
        affine, width, height = hazard_grid(hazard_path, crs)
        west, south, east, north = array_bounds(height, width, affine)
        # Match MATLAB's lower-bound query grid. Source labels are north-first.
        cols = nearest(x, west + affine.a * np.arange(width))
        rows = nearest(y, south - affine.e * np.arange(height))
    else:
        projected_labels, affine = projected
        height, width = projected_labels.shape
        west, south, east, north = array_bounds(height, width, affine)

    savemat(str(folder / f"mappa_aree_allargata_{domain}.mat"),
            {"mappa_aree_allargata": expanded}, do_compression=True)
    with mat73(folder / f"info_{domain}.mat") as info, \
            mat73(folder / f"AreeCompetenza_{domain}.mat") as areas:
        for field, value in (("LonLL", west), ("LatLL", south), ("LonUR", east), ("LatUR", north)):
            numeric(info, field, value)
        matlab_string(info, "EPSG_domain", str(epsg))
        numeric(info, "mappa_aree", labels)
        numeric(info, "mappa_aree_allargata", expanded)
        grid_x, grid_y = np.meshgrid(x, y) if x.ndim == 1 else (x, y)
        numeric(info, "Lon_dominio_UTM", grid_x)
        numeric(info, "Lat_dominio_UTM", grid_y)
        for field, values in metadata.items():
            if field in ("nomi_sezioni_sort", "bacino_sezione_sort", "drainage_area_section_km2"):
                cell_row(info, field, values)
            else:
                # The Python runtime consumes numeric metadata as a flat list
                # when MATLAB stores it as a column vector.
                numeric(info, field, np.asarray(values)[:, None])

        hydraulic = hydraulic_dataset(info, width, height)
        competence = hydraulic_dataset(areas, width, height)
        profile = dict(driver="GTiff", width=width, height=height, count=1,
                       crs=crs, transform=affine, tiled=True, compress="deflate",
                       blockxsize=1024, blockysize=512, BIGTIFF="IF_SAFER")
        zero_writer = nullcontext() if zero_name is None else rasterio.open(
            folder / zero_name, "w", dtype="float32", **profile)
        hazard_reader = rasterio.open(hazard_path) if measure_coverage else nullcontext()
        nlabels = len(metadata["indici"]) + 1
        pixels = np.zeros(nlabels, dtype=np.int64)
        wet = np.zeros_like(pixels)
        with rasterio.open(folder / f"prova_area{domain}.tif", "w",
                           dtype="uint16", **profile) as area_tif, zero_writer as zero_tif, hazard_reader as hazard:
            for _, window in area_tif.block_windows():
                col, row, ncols, nrows = (int(value) for value in window.flatten())
                cy = slice(row, row + nrows)
                cx = slice(col, col + ncols)
                block = (expanded[np.ix_(rows[cy], cols[cx])] if projected is None
                         else projected_labels[cy, cx])
                area_tif.write(block, 1, window=window)
                if zero_tif is not None:
                    zero_tif.write(np.zeros(block.shape, dtype=np.float32), 1, window=window)
                hydraulic[cx, cy] = block.T
                competence[cx, cy] = block.T
                if hazard is not None:
                    depth = hazard.read(1, window=window, masked=True)
                    flooded = (np.isfinite(depth) & (depth > 0)).filled(False)
                    pixels += np.bincount(block.ravel(), minlength=nlabels)
                    wet += np.bincount(block[flooded], minlength=nlabels)
    return pixels, wet
