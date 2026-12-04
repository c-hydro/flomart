#!/usr/bin/env python3
"""FLOMART - FLOod MAp in Real Time - Interpolate nominal water-depth maps."""

# ----------------------------------------------------------------------------------------------------------------------
# libraries
import argparse
from contextlib import ExitStack
from dataclasses import dataclass
import json
import logging
import math
import os
from pathlib import Path
import re
from shutil import copyfile
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np
import rasterio
from rasterio.crs import CRS
from rasterio.shutil import copy as copy_raster
from rasterio.windows import Window
from scipy.interpolate import PchipInterpolator

if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from app_flomart_geo.utils.project import domain_fields, relative_path


# default configuration
DEFAULT_CONFIG = Path(__file__).with_name("app_flomart_abacus_metauro.json")
BLOCK_SIZE = 256
LOG = logging.getLogger(__name__)
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# abacus inputs, output filenames, and comparison settings
@dataclass(frozen=True)
class Config:
    inputs: tuple[Path, ...]
    nominal_times: tuple[int, ...]
    times: range
    epsg: int
    invalid_above: float
    depth_cap: float
    seed: int
    output: Path
    filenames: tuple[str, ...]
    atol: float
    rtol: float

    def filename(self, time):
        return self.filenames[self.times.index(time)]
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# method to read the source, destination, and interpolation parameters
def read_config(path):

    data = json.loads(path.read_text(encoding="utf-8"))
    fields = domain_fields(data)
    source, destination, parameters = (data[key] for key in ("source", "destination", "parameters"))
    comparison = data["comparison"]

    nominal = tuple(source["times"])
    if (len(nominal) < 2 or any(type(time) is not int or time < 0 for time in nominal)
            or tuple(sorted(set(nominal))) != nominal):
        raise ValueError("source.times must contain at least two increasing nonnegative integers")
    times = parameters["times"]
    start, end = times["start"], times["end"]
    if type(start) is not int or type(end) is not int or not 0 <= start <= end <= nominal[-1]:
        raise ValueError("parameters.times must be an inclusive integer range from 0 to the largest nominal time")
    if start == 0 and nominal[0] != 0:
        raise ValueError("Exporting Q0 requires 0 in source.times and a baseline raster")
    step = times.get("step", 1)
    if type(step) is not int or step < 1:
        raise ValueError("parameters.times.step must be a positive integer")
    selected = range(start, end + 1, step)
    seed = parameters["random_seed"]
    if type(seed) is not int or not 1 <= seed < 2**32:
        raise ValueError("parameters.random_seed must be an integer from 1 to 4294967295")
    epsg = parameters["epsg"]
    if type(epsg) is not int or epsg <= 0:
        raise ValueError("parameters.epsg must be a positive integer")
    cap, cutoff = parameters["depth_cap_m"], parameters["invalid_above_m"]
    if not all(type(value) in (int, float) and math.isfinite(value) for value in (cap, cutoff)) or not 0 < cap <= cutoff:
        raise ValueError("parameters depth_cap_m and invalid_above_m must satisfy 0 < cap <= threshold")
    atol, rtol = comparison["absolute_tolerance_m"], comparison["relative_tolerance"]
    if any(type(value) not in (int, float) or not math.isfinite(value) or value < 0 for value in (atol, rtol)):
        raise ValueError("Comparison tolerances must be finite nonnegative numbers")
    source_template = source["file_layers"]
    if not isinstance(source_template, str) or not isinstance(destination["file_layers"], str):
        raise ValueError("source.file_layers and destination.file_layers must be filename templates")
    baseline_file = source.get("baseline_file", source_template)
    if "baseline_file" in source and (nominal[0] != 0 or not isinstance(baseline_file, str) or not baseline_file):
        raise ValueError("source.baseline_file must be a filename template for a configured Q0")
    directory = relative_path(path, source["file_directory"], fields)
    templates = (baseline_file if time == 0 else source_template for time in nominal)
    files = tuple((directory / template.format(T=time, **fields)).resolve()
                  for time, template in zip(nominal, templates))
    if len(set(files)) != len(nominal):
        raise ValueError("The input filename pattern must identify a distinct file for each nominal time")
    filenames = tuple(destination["file_layers"].format(T=time, **fields) for time in selected)
    if len(set(filenames)) != len(selected) or any(
            not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*\.tiff?", name, re.IGNORECASE) for name in filenames):
        raise ValueError("destination.file_layers must produce a distinct TIFF filename for every output period")

    return Config(files, nominal, selected, epsg, cutoff, cap, seed,
                  relative_path(path, destination["file_directory"], fields), filenames, atol, rtol)
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# methods to validate the input grid and read unscaled depths
def open_inputs(stack, config):
    missing = [str(path) for path in config.inputs if not path.is_file()]
    if missing:
        raise FileNotFoundError("Missing nominal rasters:\n" + "\n".join(missing))
    sources = []
    for index, (time, path) in enumerate(zip(config.nominal_times, config.inputs), 1):
        LOG.info(" ::: Opening input %d/%d for Q%03d: %s", index, len(config.inputs), time, path)
        sources.append(stack.enter_context(rasterio.open(path)))
    first = sources[0]
    crs = CRS.from_epsg(config.epsg)
    if not crs.is_projected:
        raise ValueError("The nominal rasters must use a projected CRS")
    for source in sources:
        if (source.count != 1 or source.shape != first.shape or source.transform != first.transform
                or source.crs != crs):
            raise ValueError(f"{source.name} must be single-band on the common EPSG:{config.epsg} grid")
        if source.scales != (1.0,) or source.offsets != (0.0,):
            raise ValueError(f"{source.name} must store unscaled depths in metres")
    if first.transform.b != 0 or first.transform.d != 0 or first.transform.a <= 0 or first.transform.e >= 0:
        raise ValueError("The nominal rasters must be north-up")
    LOG.info(" ::: Validated %d input layers on a %d × %d grid in EPSG:%d",
             len(sources), first.width, first.height, config.epsg)
    profile = dict(driver="GTiff", width=first.width, height=first.height, count=1,
                   dtype="float32", crs=crs, transform=first.transform, tiled=True,
                   blockxsize=BLOCK_SIZE, blockysize=BLOCK_SIZE, compress="deflate",
                   predictor=3, BIGTIFF="IF_SAFER")
    return sources, profile


def read_depth(source, window, invalid_above):
    band = source.read(1, window=window, masked=True, out_dtype="float32")
    data = band.data
    invalid = np.ma.getmaskarray(band) | ~np.isfinite(data) | (data < 0) | (data > invalid_above)
    data[invalid] = 0
    return data


def baseline_block(baseline, upper, window, invalid_above):
    dtype = np.result_type(baseline.dtypes[0], upper.dtypes[0])
    depths = baseline.read(1, window=window, masked=True, out_dtype=dtype)
    limit = upper.read(1, window=window, masked=True, out_dtype=dtype)
    values = limit.data
    missing = np.ma.getmaskarray(limit) | ~np.isfinite(values) | (values < 0) | (values > invalid_above)
    values[missing] = 0
    excess = ~np.ma.getmaskarray(depths) & np.isfinite(depths.data) & (depths.data > values)
    depths.data[excess] = values[excess]
    return depths, np.count_nonzero(excess), np.count_nonzero(excess & missing)


def prepare_baseline(config, sources, profile, directory):
    baseline, upper = sources[:2]
    path = directory / "Q0.tif"
    dtype = np.result_type(baseline.dtypes[0], upper.dtypes[0])
    options = dict(profile, dtype=dtype, nodata=baseline.nodata, predictor=3 if dtype.kind == "f" else 2)
    corrected = missing = 0
    time = config.nominal_times[1]
    LOG.info(" --> Check Q000 baseline against Q%03d ...", time)
    with rasterio.Env(GDAL_TIFF_INTERNAL_MASK=True), rasterio.open(path, "w", **options) as output:
        output.set_band_description(1, "Maximum water depth (m)")
        output.update_tags(RETURN_PERIOD_YEARS=0)
        block_height, block_width = output.block_shapes[0]
        total = math.ceil(output.height / block_height) * math.ceil(output.width / block_width)
        report_every = max(1, math.ceil(total / 10))
        for done, (_, window) in enumerate(output.block_windows(1), 1):
            depths, count, dry_count = baseline_block(baseline, upper, window, config.invalid_above)
            output.write(depths.data, 1, window=window)
            output.write_mask(~np.ma.getmaskarray(depths), window=window)
            corrected += count
            missing += dry_count
            if done % report_every == 0 or done == total:
                LOG.info(" ::: Q000 baseline check: %d/%d raster blocks", done, total)
    if corrected:
        LOG.warning("Q0: corrected %s cells above Q%s. Used Q%s depths for %s cells and 0 m for %s cells "
                    "without valid Q%s depths.", f"{corrected:,}", time, time, f"{corrected - missing:,}",
                    f"{missing:,}", time)
        return path
    LOG.info(" ::: Q000 baseline check complete. No corrections needed.")
    return None


def stripes(profile):
    for column in range(0, profile["width"], BLOCK_SIZE):
        yield Window(column, 0, min(BLOCK_SIZE, profile["width"] - column), profile["height"])


def load_wet_cells(sources, profile, config):
    # MATLAB's find traverses columns. Keep this order for tie-breaking draws.
    positions = []
    chunks = []
    height = profile["height"]
    total = math.ceil(profile["width"] / BLOCK_SIZE)
    report_every = max(1, math.ceil(total / 10))
    LOG.info(" --> Read depth values from %d layers for interpolation ...", len(sources))
    for done, window in enumerate(stripes(profile), 1):
        depths = np.stack([read_depth(src, window, config.invalid_above).ravel(order="F") for src in sources])
        local = np.flatnonzero(np.any(depths > 0, axis=0))
        if local.size:
            positions.append(local + int(window.col_off) * height)
            chunks.append(depths[:, local])
        if done % report_every == 0 or done == total:
            LOG.info(" ::: Loaded %d/%d raster strips across all input layers", done, total)
    indices = np.concatenate(positions) if positions else np.empty(0, dtype=np.intp)
    LOG.info(" --> Prepare nominal depths for %s wet cells ...", f"{indices.size:,}")
    offset = int(config.nominal_times[0] != 0)
    maps = np.zeros((len(sources) + offset, len(indices)), dtype="float32")
    if chunks:
        np.concatenate(chunks, axis=1, out=maps[offset:])
    np.minimum(maps, config.depth_cap, out=maps)
    np.maximum(maps[1:], maps[0], out=maps[1:])
    maps.sort(axis=0)
    rng = np.random.RandomState(config.seed)
    for lower, upper in zip(maps, maps[1:]):
        ties = np.flatnonzero((lower == upper) & (lower > 0))
        upper[ties] = upper[ties] + rng.random_sample(ties.size)
    maps.sort(axis=0)
    LOG.info(" --> Prepare nominal depths ... DONE")
    return indices, maps
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# virtual-lake geometry and return-period interpolation
class VirtualLake:
    def __init__(self, lower, upper):
        self.wet = upper > 0
        self.lower = lower[self.wet]
        higher = upper[self.wet]
        self.core = self.lower > 0
        core = self.core
        self.floor = self.lower.max(initial=0)
        terrain = np.empty_like(higher)
        terrain[core] = self.floor - self.lower[core]
        if (~core).any():
            crown = higher[~core]
            terrain[~core] = self.floor + (crown.max() - crown)
        self.ceiling = terrain.max(initial=0)
        self.threshold = terrain + self.lower
        rise = (self.ceiling - terrain[core]) - self.lower[core]
        depth_change = higher[core] - self.lower[core]
        self.factors = np.ones_like(higher)
        self.calibration_factors = np.ones_like(higher)
        # The MATLAB calibration clamps virtual depths to the lower map. Its
        # second pass uses the unclamped factors. A positive rise over a tie
        # yields an infinite factor, keeping that pixel at its lower depth.
        with np.errstate(divide="ignore", invalid="ignore"):
            self.factors[core] = rise / depth_change
            self.calibration_factors[core] = np.maximum(0, rise) / depth_change

    def evaluate(self, level, *, calibration):
        factors = self.calibration_factors if calibration else self.factors
        with np.errstate(divide="ignore", invalid="ignore"):
            return self.lower + np.maximum(0, np.float32(level) - self.threshold) / factors


def depth_series(config, indices, maps, height):
    times = config.nominal_times if config.nominal_times[0] == 0 else (0, *config.nominal_times)
    column_starts = np.r_[0, np.flatnonzero(np.diff(indices // height)) + 1] if indices.size else []

    def sum_depth(depths):
        return np.add.reduceat(depths, column_starts, dtype=np.float32).sum(dtype=np.float32) if indices.size else 0

    LOG.info(" --> Build the target-volume curve from %d reference periods ...", len(times))
    target_volume = PchipInterpolator(times, maps.sum(axis=1, dtype=np.float32))
    calibration_volumes = [sum_depth(row) for row in maps]
    for index, (start, end) in enumerate(zip(times, times[1:])):
        first_output = max(start + 1, config.times.start)
        stop_output = min(end, config.times.stop)
        selected = [time for time in range(first_output, stop_output) if time in config.times]
        if not selected:
            continue
        LOG.info(" --> Interpolate Q%03d–Q%03d (%d requested outputs) ...", start, end, len(selected))
        lower, upper = maps[index:index + 2]
        if np.array_equal(lower, upper):
            LOG.info(" ::: Reference depths match. Reusing them for this interval.")
            for time in selected:
                yield time, lower
            continue
        LOG.info(" ::: Calibrating the virtual-lake volume-to-level curve")
        lake = VirtualLake(lower, upper)
        # MATLAB indexes from T1+1 to T2 and appends the upper reference at T2.
        # At T1=0 there is no calibration sample at zero in the legacy loop.
        first = max(1, start)
        step = np.float32(1 / (end - start))
        levels = [np.float32(lake.floor + (lake.ceiling - lake.floor) * np.float32(time - start) * step)
                  for time in range(first, end)] + [lake.ceiling]
        volumes = [] if start == 0 else [calibration_volumes[index]]
        depths = np.zeros_like(upper)
        for level in levels[len(volumes):-1]:
            depths[lake.wet] = lake.evaluate(level, calibration=True)
            volumes.append(sum_depth(depths))
        volumes.append(calibration_volumes[index + 1])
        order = np.argsort(volumes, kind="stable")
        curve = np.asarray(volumes)[order]
        if not np.all(np.isfinite(curve)) or np.any(np.diff(curve) == 0):
            raise ValueError(f"Q{start}–Q{end}: legacy volume-to-level curve is undefined or has duplicate volumes")
        for time in selected:
            LOG.info(" ::: Calculating depths for Q%03d", time)
            level = np.interp(target_volume(time), curve, np.asarray(levels)[order], left=np.nan, right=np.nan)
            depths[lake.wet] = lake.evaluate(level, calibration=False)
            yield time, depths
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# method to interpolate and write the output rasters
def generate(config, sources, profile, directory, corrected_q0=False):
    nominal = dict(zip(config.nominal_times, sources))
    for time in config.times:
        if time not in nominal:
            continue
        source = nominal[time]
        path = directory / config.filename(time)
        LOG.info(" ::: Saving Q%03d: %s (%s)", time, path.name,
                 "corrected baseline raster" if time == 0 and corrected_q0 else "original nominal raster")
        if source.driver == "GTiff" and len(source.files) == 1:
            copyfile(source.name, path)
        else:
            # Embed external masks so the nominal output stays self-contained.
            with rasterio.Env(GDAL_TIFF_INTERNAL_MASK=True):
                copy_raster(source, path, driver="GTiff")
        LOG.info(" ::: Saved Q%03d: %s", time, path.name)

    if all(time in nominal for time in config.times):
        LOG.info(" ::: All requested periods have nominal rasters. No interpolation required.")
        return

    indices, maps = load_wet_cells(sources, profile, config)
    height = profile["height"]
    layout = []
    for window in stripes(profile):
        offset = int(window.col_off) * height
        start, stop = indices.searchsorted([offset, offset + int(window.width) * height])
        layout.append((window, slice(start, stop), indices[start:stop] - offset))
    for time, depths in depth_series(config, indices, maps, height):
        if not np.isfinite(depths).all():
            raise ValueError(f"Q{time}: legacy interpolation produced nonfinite depths")
        path = directory / config.filename(time)
        LOG.info(" ::: Saving Q%03d: %s (interpolated raster)", time, path.name)
        with rasterio.open(path, "w", **profile) as dst:
            dst.set_band_description(1, "Maximum water depth (m)")
            dst.update_tags(RETURN_PERIOD_YEARS=time)
            for window, span, local in layout:
                flat = np.zeros(height * int(window.width), dtype="float32")
                flat[local] = depths[span]
                dst.write(flat.reshape((height, int(window.width)), order="F"), 1, window=window)
        LOG.info(" ::: Saved Q%03d: %s", time, path.name)
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# methods to stage the original MATLAB calculation
def matlab_script(config):
    legacy = Path(__file__).with_name("interpolazione_hazardmaps_DEF.m").read_text(encoding="utf-8")
    start = legacy.index("[Mappa_Riferimento,GeoRefInfo]")
    end = legacy.index("%% IMMAGINI DI VERIFICA")
    body = legacy[start:end].replace("EPSG=32632;", f"EPSG={config.epsg};")
    body = body.replace("'_32N.tif'", "'.tif'")
    if config.nominal_times[0] == 0:
        before_sort = body.index("HazMaps_3d=sort")
        body = (body[:before_sort]
                + "HazMaps_3d(:,:,1)=min(hm_max,single(geotiffread(fullfile(inpath_hazmaps,'nominal_Q000.tif'))));\n"
                + "HazMaps_3d(:,:,2:end)=max(HazMaps_3d(:,:,2:end),HazMaps_3d(:,:,1));\n"
                + body[before_sort:])
        body = body.replace("V=V(2:end); N=N(2:end);", "")
        body = body.replace("pchip([0,TR],[0,V],tttt)", "pchip([0,TR],V,tttt)")
        body = body.replace("V=[0,V];", "").replace("N=[0,N];", "")
    body = "\n".join(line for line in body.splitlines() if not line.strip().startswith(
        ("h=waitbar(", "waitbar(", "close(h);", "save(nome_file_out,", "nome_file_out=", "nome_file_tiff=")))
    output_start = body.index("    geotiffwrite(")
    output_end = body.index("\n", output_start)
    first = config.times.start
    step = config.times.step
    body = (body[:output_start] + f"    if TT >= {first} && TT <= {config.times[-1]} && mod(TT - {first}, {step}) == 0\n"
            + f"        nome_file_tiff = fullfile(outpath, output_files{{(TT - {first}) / {step} + 1}});\n"
            + "    " + body[output_start:output_end] + "\n    end" + body[output_end:])
    nominal = " ".join(str(time) for time in config.nominal_times if time > 0)
    filenames = ";\n    ".join(f"'{name}'" for name in config.filenames)
    return (
        "% Generated from interpolazione_hazardmaps_DEF.m by the Python abacus\n"
        "root = fileparts(mfilename('fullpath'));\n"
        "inpath_hazmaps = [fullfile(root,'input'),filesep];\n"
        "outpath = root;\n"
        "nome_hazmaps = 'nominal_Q';\n"
        f"output_files = {{\n    {filenames}\n}};\n"
        f"hm_max = {config.depth_cap:.17g};\n"
        f"rng({config.seed},'twister');\n"
        f"TR = [{nominal}];\n"
        "TR_interp = 1:TR(end);\n"
        + body + "\n"
    )


def stage_matlab(config, sources, profile, directory):
    normalized = directory / "input"
    normalized.mkdir()
    for time, source in zip(config.nominal_times, sources):
        path = normalized / f"nominal_Q{time:03d}.tif"
        LOG.info(" ::: Saving MATLAB input for Q%03d: %s", time, path.name)
        with rasterio.open(path, "w", **profile) as dst:
            for window in stripes(profile):
                dst.write(read_depth(source, window, config.invalid_above), 1, window=window)
    (directory / "run_legacy.m").write_text(matlab_script(config), encoding="utf-8")
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# method to stage and publish the selected datasets
def run(config, *, stage, overwrite):

    LOG.info(" --> Define destination datasets ... ")
    destination = config.output / ("matlab" if stage else "python")
    if stage:
        names = [Path("run_legacy.m"), *(Path("input") / f"nominal_Q{time:03d}.tif" for time in config.nominal_times)]
    else:
        names = [Path(config.filename(time)) for time in config.times]
    if any((destination / name).resolve() in config.inputs for name in names):
        raise ValueError("An output path also names a source raster")
    if not overwrite and any((destination / name).exists() for name in names):
        raise FileExistsError(f"Outputs already exist in {destination}. Use --overwrite to replace them.")
    LOG.info(" --> Define destination datasets ... DONE")

    with ExitStack() as stack:
        LOG.info(" --> Define source datasets ... ")
        sources, profile = open_inputs(stack, config)
        LOG.info(" --> Define source datasets ... DONE")

        operation = "Stage MATLAB reference inputs" if stage else "Interpolate water-depth rasters"
        LOG.info(" --> %s ... ", operation)
        destination.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(prefix=".abacus-", dir=destination) as work, ExitStack() as prepared:
            directory = Path(work)
            corrected = None
            if config.nominal_times[0] == 0:
                baseline_dir = directory / "baseline"
                baseline_dir.mkdir()
                corrected = prepare_baseline(config, sources, profile, baseline_dir)
                if corrected is not None:
                    sources = [prepared.enter_context(rasterio.open(corrected)), *sources[1:]]
            if stage:
                stage_matlab(config, sources, profile, directory)
            else:
                generate(config, sources, profile, directory, corrected_q0=corrected is not None)
            LOG.info(" --> Publish %d completed files to %s ...", len(names), destination)
            for name in names:
                path = destination / name
                path.parent.mkdir(parents=True, exist_ok=True)
                if overwrite:
                    (directory / name).replace(path)
                else:
                    os.link(directory / name, path)
            LOG.info(" --> Publish outputs ... DONE")
        LOG.info(" --> %s ... DONE", operation)
    LOG.info(" ::: Output directory: %s", destination)
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# main
def main():

    # parse args
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--stage-matlab", action="store_true", help="Stage inputs and a runner for the legacy MATLAB solver")
    parser.add_argument("--overwrite", action="store_true", help="Replace outputs from an earlier run")
    args = parser.parse_args()

    # initialize logger
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    LOG.info("FLOMART - Interpolate water-depth rasters between nominal return periods")
    LOG.info("START ...")
    time_start = perf_counter()
    try:
        LOG.info(" --> Get settings ... ")
        config = read_config(args.config)
        LOG.info(" --> Get settings ... DONE")
        run(config, stage=args.stage_matlab, overwrite=args.overwrite)
    except (OSError, KeyError, TypeError, IndexError, ValueError, rasterio.errors.RasterioError) as error:
        parser.exit(1, f"Abacus failed: {error}\n")
    finally:
        LOG.info("Elapsed time for abacus processing ... %.2f seconds", perf_counter() - time_start)
    LOG.info(" ... END")
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# algorithm entrypoint
if __name__ == "__main__":
    main()
# ----------------------------------------------------------------------------------------------------------------------
