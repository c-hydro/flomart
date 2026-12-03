#!/usr/bin/env python3
"""Compare matching Python and MATLAB abacus GeoTIFFs pixel by pixel."""

# ----------------------------------------------------------------------------------------------------------------------
# libraries
import argparse
import logging
from pathlib import Path
import shutil
import subprocess
from time import perf_counter

import numpy as np
import rasterio

if __package__:
    from .app_flomart_abacus_main import DEFAULT_CONFIG, read_config
else:
    from app_flomart_abacus_main import DEFAULT_CONFIG, read_config

LOG = logging.getLogger(__name__)
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# method to check the grid and compare depths block by block
def compare_rasters(actual, reference, atol, rtol):
    with rasterio.open(actual) as python, rasterio.open(reference) as matlab:
        if (python.count != 1 or matlab.count != 1 or python.shape != matlab.shape
                or not python.transform.almost_equals(matlab.transform, precision=1e-8)
                or python.crs is None or python.crs != matlab.crs):
            raise ValueError(f"{actual.name}: Python and MATLAB grids differ")
        count = outside = mask_difference = 0
        maximum = sum_squared = 0.0
        for _, window in python.block_windows(1):
            a = python.read(1, window=window, masked=True)
            b = matlab.read(1, window=window, masked=True)
            valid_a = ~np.ma.getmaskarray(a) & np.isfinite(a.data)
            valid_b = ~np.ma.getmaskarray(b) & np.isfinite(b.data)
            mask_difference += np.count_nonzero(valid_a != valid_b)
            both = valid_a & valid_b
            if not both.any():
                continue
            values = b.data[both].astype("float64")
            difference = np.abs(a.data[both].astype("float64") - values)
            count += difference.size
            outside += np.count_nonzero(difference > atol + rtol * np.abs(values))
            maximum = max(maximum, difference.max())
            sum_squared += np.square(difference).sum()
        if not count:
            raise ValueError(f"{actual.name}: no jointly valid pixels")
        return count, outside, mask_difference, maximum, np.sqrt(sum_squared / count)
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# method to compare the Python and MATLAB outputs for every selected period
def compare(config, run_matlab):
    matlab_dir = config.output / "matlab"
    python_dir = config.output / "python"
    names = [config.filename(time) for time in config.times]
    missing = [name for name in names if not (python_dir / name).is_file()]
    if missing:
        raise FileNotFoundError(f"Run the Python abacus first. Missing Python output {missing[0]}")

    if run_matlab:
        executable = shutil.which("matlab")
        if executable is None:
            raise FileNotFoundError("The matlab executable is unavailable on PATH")
        if not (matlab_dir / "run_legacy.m").is_file():
            raise FileNotFoundError("Stage the MATLAB inputs with ./app_flomart_abacus_exec.sh --stage-matlab")
        subprocess.run([executable, "-batch", "run('run_legacy.m')"], cwd=matlab_dir, check=True)
    missing = [name for name in names if not (matlab_dir / name).is_file()]
    if missing:
        raise FileNotFoundError(f"Run the staged MATLAB reference first. Missing MATLAB output {missing[0]}")

    print(f"Tolerance per pixel = {config.atol:g} m + {config.rtol:g} × |MATLAB depth|")
    print("Period    Compared       Max Δ (m)       RMSE (m)     Outside tol.     Mask Δ")
    passed = True
    for time, name in zip(config.times, names):
        count, outside, masks, maximum, rmse = compare_rasters(
            python_dir / name, matlab_dir / name, config.atol, config.rtol)
        print(f"Q{time:03d}   {count:>10,}   {maximum:>13.6g}   {rmse:>13.6g}   {outside:>12,}   {masks:>8,}")
        passed &= outside == 0 and masks == 0
    print("PASS" if passed else "FAIL")
    return passed
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# main
def main():

    # parse args
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--run-matlab", action="store_true", help="Run the staged legacy script before comparing")
    args = parser.parse_args()

    # initialize logger
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    LOG.info("FLOMART - Compare Python and MATLAB abacus outputs")
    LOG.info("START ...")
    time_start = perf_counter()
    try:
        return 0 if compare(read_config(args.config), args.run_matlab) else 1
    except (OSError, KeyError, TypeError, IndexError, ValueError, rasterio.errors.RasterioError,
            subprocess.CalledProcessError) as error:
        parser.exit(1, f"Comparison failed: {error}\n")
    finally:
        LOG.info("Elapsed time for abacus comparison ... %.2f seconds", perf_counter() - time_start)
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# algorithm entrypoint
if __name__ == "__main__":
    raise SystemExit(main())
# ----------------------------------------------------------------------------------------------------------------------
