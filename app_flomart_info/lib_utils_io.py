"""
Library Features:

Name:          lib_utils_io
Author(s):     Fabio Delogu (fabio.delogu@cimafoundation.org)
Date:          '20241121'
Version:       '1.0.0'
"""

# ----------------------------------------------------------------------------------------------------------------------
# libraries
import logging

import numpy as np
import pandas as pd
import xarray as xr

from lib_utils_system import fill_tags2string
from lib_info_args import logger_name

# logging
log_stream = logging.getLogger(logger_name)
logging.getLogger('rasterio').setLevel(logging.WARNING)
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# method to join dataframes
def join_dframe(df_ref, df_other, join_by='index', column_ref='tag', column_suffix='_tmp', filter_suffix=True):

    if join_by == 'index':
        df_ref = df_ref.join(df_other, rsuffix=column_suffix)
    elif join_by == 'column':
        df_ref = df_ref.join(df_other.set_index(column_ref), on=column_ref, rsuffix=column_suffix)
    else:
        log_stream.error(' ===> Join method not implemented')
        raise NotImplementedError('Join method not implemented')

    if filter_suffix:
        df_ref = df_ref[df_ref.columns.drop(list(df_ref.filter(regex=column_suffix)))]
    return df_ref
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# method to convert string separator
def convert_string_separator(string_name, search_sep=':', replace_sep='_'):
    string_name = string_name.lower().replace(search_sep, replace_sep)
    return string_name
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# method to create a data array
def create_darray(data, geo_x, geo_y, geo_1d=True, time=None, name=None,
                  coord_name_x='west_east', coord_name_y='south_north', coord_name_time='time',
                  dim_name_x='west_east', dim_name_y='south_north', dim_name_time='time',
                  dims_order=None):

    if dims_order is None:
        dims_order = [dim_name_y, dim_name_x]
    if time is not None:
        dims_order = [dim_name_y, dim_name_x, dim_name_time]

    if geo_1d:
        if geo_x.shape.__len__() == 2:
            geo_x = geo_x[0, :]
        if geo_y.shape.__len__() == 2:
            geo_y = geo_y[:, 0]

        if time is None:
            data_da = xr.DataArray(data,
                                   dims=dims_order,
                                   coords={coord_name_x: (dim_name_x, geo_x),
                                           coord_name_y: (dim_name_y, geo_y)})
        elif isinstance(time, pd.DatetimeIndex):

            if data.shape.__len__() == 2:
                data = np.expand_dims(data, axis=-1)

            data_da = xr.DataArray(data,
                                   dims=dims_order,
                                   coords={coord_name_x: (dim_name_x, geo_x),
                                           coord_name_y: (dim_name_y, geo_y),
                                           coord_name_time: (dim_name_time, time)})
        else:
            log_stream.error(' ===> Time obj is in wrong format')
            raise IOError('Variable time format not valid')

    else:
        log_stream.error(' ===> Longitude and Latitude must be 1d')
        raise IOError('Variable shape is not valid')

    if name is not None:
        data_da.name = name

    return data_da
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# method to fill tags filename
def fill_filename_tags(file_name_raw, template_tags=None, template_values=None):
    file_name_filled = None
    if template_tags and template_values:
        file_name_filled = fill_tags2string(file_name_raw, template_tags, template_values)

    return file_name_filled
# ----------------------------------------------------------------------------------------------------------------------
