"""
Library Features:

Name:          lib_data_io_ascii
Author(s):     Fabio Delogu (fabio.delogu@cimafoundation.org)
Date:          '20241121'
Version:       '1.0.0'
"""

# ----------------------------------------------------------------------------------------------------------------------
# libraries
import logging
import rasterio

from lib_info_args import logger_name, proj_wkt

# logging
log_stream = logging.getLogger(logger_name)
logging.getLogger('rasterio').setLevel(logging.WARNING)
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# method to read file ascii grid
def read_file_ascii(file_name):

    file_dset = rasterio.open(file_name)
    file_bounds = file_dset.bounds
    file_res = file_dset.res
    file_transform = file_dset.transform

    if file_dset.crs is None:
        file_wkt = proj_wkt
    else:
        file_wkt = file_dset.crs.wkt

    file_data = file_dset.read()[0, :, :]
    file_dims = file_data.shape
    file_high, file_wide = file_dims[0], file_dims[1]

    return file_data, file_wide, file_high, file_transform, file_wkt
# ----------------------------------------------------------------------------------------------------------------------
