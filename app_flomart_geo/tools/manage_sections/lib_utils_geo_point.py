"""
Class Features

Name:          lib_utils_geo_point
Author(s):     Fabio Delogu (fabio.delogu@cimafoundation.org)
Date:          '20220701'
Version:       '1.0.0'
"""

#######################################################################################
# Libraries
import logging
import geopandas as gpd
import pandas as pd

from copy import deepcopy

from lib_info_args import logger_name

# Logging
log_stream = logging.getLogger(logger_name)

# Debug
# import matplotlib.pylab as plt
#######################################################################################


# -------------------------------------------------------------------------------------
# Method to filter data section(s)
def filter_data_sections(section_point, filter_tag='section_outlet', filter_value=1):

    if filter_tag is not None:
        section_point_filtered = {}
        for section_key, section_fields in section_point.items():

            if filter_tag in list(section_fields.keys()):
                section_value = section_fields[filter_tag]

                if section_value == filter_value:
                    section_point_filtered[section_key] = section_fields
    else:
        section_point_filtered = deepcopy(section_point)

    return section_point_filtered
# -------------------------------------------------------------------------------------


# -------------------------------------------------------------------------------------
# Method to read data section(s)
def get_data_sections(file_name, columns_name_expected=None, columns_name_defined=None,
                      columns_name_type=None, row_filter_type=None, section_domain=None):

    if columns_name_expected is None:
        columns_name_expected = ['HMC_X', 'HMC_Y', 'LON', 'LAT', 'BASIN', 'SEC_NAME', 'SEC_RS', 'AREA',
                                 'Q_THR1', 'Q_THR2', 'DOMAIN', 'BASEFLOW', 'OUTLET']
    if columns_name_type is None:
        columns_name_type = ['int', 'int', 'float', 'float', 'str', 'str', 'int', 'float', 'float',
                             'float', 'str', 'float', 'int']

    if columns_name_defined is None:
        columns_name_defined = ['section_idx_j', 'section_idx_i',
                                'section_longitude', 'section_latitude',
                                'section_domain', 'section_name', 'section_code',
                                'section_drained_area', 'section_discharge_thr_alert', 'section_discharge_thr_alarm',
                                'section_reference', 'section_baseflow', 'section_outlet']

    file_dframe_raw = pd.read_csv(file_name)
    registry_columns = {
        defined: expected
        for expected, defined in zip(columns_name_expected, columns_name_defined)
        if expected not in file_dframe_raw.columns and defined in file_dframe_raw.columns
    }
    file_dframe_raw = file_dframe_raw.rename(columns=registry_columns)
    if section_domain is not None:
        basin_column = columns_name_expected[columns_name_defined.index('section_domain')]
        file_dframe_raw = file_dframe_raw.loc[
            file_dframe_raw[basin_column].str.casefold() == section_domain.casefold()
        ].copy()

    if 'BASEFLOW' not in list(file_dframe_raw.columns):
        file_dframe_raw['BASEFLOW'] = 0.0

    if (row_filter_type is not None) and (isinstance(row_filter_type, dict)):
        for row_filter_key, row_filter_value in row_filter_type.items():
            if (row_filter_key is not None) and (row_filter_value is not None):
                if isinstance(row_filter_value, str):
                    file_dframe_raw_tmp = file_dframe_raw.loc[
                        file_dframe_raw[row_filter_key].str.lower() == row_filter_value.lower()]
                else:
                    log_stream.error(' ===> Datatype for filtering columns is not allowed')
                    raise NotImplementedError('Datatype not implemented yet')

                file_dframe_raw = deepcopy(file_dframe_raw_tmp)

    if isinstance(file_dframe_raw, pd.DataFrame):
        if file_dframe_raw.empty:
            log_stream.error(' ===> The section object should not be empty')
            raise IOError('Check your shapefile or filters type to solve this issue')
    else:
        log_stream.error(' ===> The section object must be a dataframe')
        raise RuntimeError('Unexpected error')

    file_rows = file_dframe_raw.shape[0]
    file_obj, type_obj = {}, {}
    for column_name_exp, column_type, column_name_def in zip(
            columns_name_expected, columns_name_type, columns_name_defined):

        if column_name_exp in file_dframe_raw.columns:
            column_data = file_dframe_raw[column_name_exp].values.tolist()

            if column_type == 'int':
                column_res = type(column_data[0]) == int
            elif column_type == 'str':
                column_res = type(column_data[0]) == str
            elif column_type == 'float':
                column_res = type(column_data[0]) == float
            else:
                log_stream.error(' ===> Datatype for defined columns in the section shapefile is not allowed')
                raise NotImplementedError('Datatype not implemented yet')

            if not column_res:
                log_stream.warning(
                    ' ===> Column "' + column_name_exp +
                    '" format is not expected in this format. '
                    'Try to parse again in the case of int/float column or int/str column(s).')
                if column_name_exp == 'SEC_RS':
                    column_res = type(column_data[0]) == str
                    if column_res:
                        log_stream.warning(' ===> Column "' + column_name_exp + '" is parsed using the "string" format')
                if column_name_exp in ['AREA', 'Q_THR1', 'Q_THR2', 'BASEFLOW']:

                    if isinstance(column_data[0], int):
                        column_res = type(column_data[0]) == int
                    elif isinstance(column_data[0], str):
                        column_res = type(column_data[0]) == str

                    if column_res:
                        log_stream.warning(
                            ' ===> Column "' + column_name_exp +
                            '" is parsed using the "float" format. '
                            'To obtain the expected format the data is converted from "int" to "float" format')
                        tmp_data = [float(el) for el in column_data]
                        column_data = deepcopy(tmp_data)
                if column_name_exp in ['HMC_X', 'HMC_Y']:

                    if isinstance(column_data[0], float):
                        column_res = type(column_data[0]) == float
                    elif isinstance(column_data[0], str):
                        column_res = type(column_data[0]) == str

                    if column_res:
                        log_stream.warning(
                            ' ===> Column "' + column_name_exp +
                            '" is parsed using the "int" format. '
                            'To obtain the expected format the data is converted from "int" to "float" format')
                        tmp_data = [int(el) for el in column_data]
                        column_data = deepcopy(tmp_data)

            if not column_res:
                log_stream.error(' ===> Column "' + column_name_exp +
                                 '" in the section shapefile is not expected in this format')
                raise IOError('Change format in the input file')

        else:

            log_stream.warning(' ===> Column "' + column_name_exp +
                               '" not available in shapefile. Initialized with undefined values according with datatype')
            if column_type == 'int':
                column_data = [-9999] * file_rows
            elif column_type == 'str':
                column_data = [''] * file_rows
            elif column_type == 'float':
                column_data = [-9999.0] * file_rows
            else:
                log_stream.error(' ===> Datatype for undefined columns in the section shapefile is not allowed')
                raise NotImplementedError('Datatype not implemented yet')

        type_data_alpha = []
        type_data_numeric = []
        for step_data in column_data:
            if isinstance(step_data, str):
                if step_data.isalpha():
                    type_data_alpha.append(True)
                    type_data_numeric.append(False)
                elif step_data.isnumeric():
                    type_data_alpha.append(False)
                    type_data_numeric.append(True)
            elif isinstance(step_data, (int, float)):
                type_data_alpha.append(False)
                type_data_numeric.append(True)

        if all(type_data_alpha):
            type_data = 'str'
            no_data = 'NA'
        elif all(type_data_numeric):
            type_data = 'numeric'
            no_data = -9999.0
        else:
            log_stream.error(' ===> Datatype of the columns "' + column_name_exp +
                             '"  must be character or numeric. Mixed mode is not allowed')
            raise NotImplementedError('Datatype not implemented yet')

        column_data_def = []
        for column_step in column_data:
            if column_step is None:
                column_data_def.append(no_data)
            else:
                column_data_def.append(column_step)
        else:
            column_data_def = column_data

        file_obj[column_name_def] = column_data_def
        type_obj[column_name_def] = type_data

    file_points = convert_obj_list2point(file_obj, file_pivot_order=['section_domain', 'section_name'])

    # Update point fields with custom values
    for point_key, point_fields in file_points.items():
        if 'section_idx_ji' not in list(point_fields.keys()):
            if 'section_idx_j' in list(point_fields.keys()) and 'section_idx_i' in list(point_fields.keys()):
                section_j = point_fields['section_idx_j']
                section_i = point_fields['section_idx_i']
                section_ji = [section_j, section_i]

                point_fields['section_idx_ji'] = section_ji
            else:
                log_stream.error(' ===> Point (j,i) for "' + point_key + '" are not defined.')
                raise IOError('Point (j,i) must be defined in the shapefile. Check your input.')

    return file_points
# -------------------------------------------------------------------------------------


# -------------------------------------------------------------------------------------
# Method to convert section obj list to section obj point
def convert_obj_list2point(file_obj, file_pivot_order=None, file_pivot_sep=':'):

    if file_pivot_order is None:
        file_pivot_order = ['section_domain', 'section_name']

    file_pivot_obj_element = None
    file_pivot_lists = []
    for file_pivot_step in file_pivot_order:
        if file_pivot_step in list(file_obj.keys()):
            file_pivot_list = file_obj[file_pivot_step]
            if file_pivot_obj_element is None:
                file_pivot_obj_element = file_pivot_list.__len__()
            file_pivot_lists.append(file_pivot_list)
        else:
            log_stream.error(' ===> File pivot ' + file_pivot_step + ' is not in the section shapefile.')
            raise IOError('Check your section shapefile to find the correct pivot name')

    file_pivot_points = {}
    for file_pivot_list in [file_pivot_lists[0]]:
        for id_element, file_element in enumerate(file_pivot_list):

            tag_element = []
            for file_pivot_tmp in file_pivot_lists:
                tag_element.append(file_pivot_tmp[id_element])
            tag_str = file_pivot_sep.join(tag_element)

            file_pivot_points[tag_str] = {}
            for file_key, file_fields in file_obj.items():
                file_value = file_fields[id_element]
                file_pivot_points[tag_str][file_key] = {}
                file_pivot_points[tag_str][file_key] = file_value

    return file_pivot_points

# -------------------------------------------------------------------------------------
