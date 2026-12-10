"""
Library Features:

Name:          lib_analysis_geo
Author(s):     Fabio Delogu (fabio.delogu@cimafoundation.org)
Date:          '20241120'
Version:       '1.0.0'
"""

# ----------------------------------------------------------------------------------------------------------------------
# libraries
import logging
import warnings
import os

import numpy as np

from copy import deepcopy

from lib_utils_geo_map import (get_data_generic,
                               get_data_terrain, get_data_flow_directions, compute_data_flow_accumulation, \
                               compute_data_river, convert_raster_2_array, convert_array_2_raster, \
                               compute_catchment_mask, compute_catchment_area,
                               convert_coords_geo2idx, snap_coords_point)
from lib_utils_geo_point import get_data_sections, filter_data_sections

from lib_info_args import logger_name

# logging
log_stream = logging.getLogger(logger_name)
logging.getLogger('fiona').setLevel(logging.WARNING)
logging.getLogger('matplotlib').setLevel(logging.WARNING)
logging.getLogger('PIL').setLevel(logging.WARNING)

warnings.filterwarnings("ignore")
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# method to mask section points
def organize_data_mask(section_db, terrain_grid, terrain_transform, fdir_grid, fdir_raster, acc_raster,
                       fdir_map=None, acc_thr=600):

    log_stream.info(' ----> Organize data mask ... ')

    if fdir_map is None:
        fdir_map = (8, 9, 6, 3, 2, 1, 4, 7)

    # iterate over section(s)
    section_geo_map, section_geo_point = {}, {}
    for section_key, section_fields in section_db.items():

        log_stream.info(' -----> Point Section "' + section_key + '" ... ')

        section_terrain_grid = deepcopy(terrain_grid)
        section_fdir_grid = deepcopy(fdir_grid)

        section_idx_y, section_idx_x = section_fields['section_idx_j'], section_fields['section_idx_i']
        section_lon, section_lat = section_fields['section_longitude'], section_fields['section_latitude']

        # Snap pour point to high accumulation cell
        section_lon_snap, section_lat_snap = snap_coords_point(section_lon, section_lat, terrain_grid, acc_raster,
                                                               thr_acc=acc_thr)

        # Compute mask catchment
        section_idx_x_snap, section_idx_y_snap = convert_coords_geo2idx(fdir_grid, section_lon_snap, section_lat_snap)
        section_catch_raster = compute_catchment_mask(
            section_idx_x_snap, section_idx_y_snap, fdir_grid, fdir_raster, fdir_map, xy_type='index')
        section_terrain_grid.mask = section_catch_raster
        section_fdir_grid.mask = section_catch_raster
        # debug
        # plot_river_catchment(terrain_grid, section_catch_raster)

        # Compute distance object(s)
        section_distance_raster = section_terrain_grid.distance_to_outlet(
            x=section_lon_snap, y=section_lat_snap, fdir=fdir_raster, dirmap=fdir_map, xytype='coordinate')

        section_distance_values = convert_raster_2_array(section_distance_raster, int)
        section_distance_values[section_distance_values < 0] = -1

        # Extract river streams and branches
        section_streams_raster, section_branches_features = compute_data_river(
            section_fdir_grid, fdir_raster, fdir_map, acc_raster, thr_acc=acc_thr)

        section_streams_values = convert_raster_2_array(section_streams_raster, int)
        section_streams_binary = deepcopy(section_streams_values)
        section_streams_binary[section_streams_binary > 1] = 1

        section_catch_values = convert_raster_2_array(section_catch_raster, int)
        section_catch_area, section_catch_n = compute_catchment_area(section_catch_values, terrain_transform, unit_type='kilometers')

        section_catch_n = int(section_catch_n)
        section_meters_area = np.abs(np.float64(terrain_transform[0]))

        section_geo_map[section_key] = {
            'mask': section_catch_values,
            'distance_values': section_distance_values,
            'channel_network_order': section_streams_values,
            'channel_network_binary': section_streams_binary}

        section_geo_point[section_key] = {
            'analysis_idx_i': section_idx_x_snap, 'analysis_idx_j': section_idx_y_snap,
            'analysis_section_idx_ji': [section_idx_y_snap, section_idx_x_snap],
            'analysis_longitude': section_lon_snap, 'analysis_latitude': section_lat_snap,
            'analysis_drained_area': section_catch_area,
            'analysis_n_area': section_catch_n, 'analysis_meters_area': section_meters_area
        }

        log_stream.info(' -----> Point Section "' + section_key + '" ... DONE')

    log_stream.info(' ----> Organize data mask ... DONE')

    return section_geo_map, section_geo_point
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# method to organize data sections
def organize_data_section(file_name, filter_tag=None, section_domain=None):
    log_stream.info(' ----> Organize data sections ... ')
    if file_name.endswith('.csv'):
        data_sections_generic = get_data_sections(file_name, section_domain=section_domain)
        data_sections_filtered = filter_data_sections(data_sections_generic, filter_tag=filter_tag)
    else:
        log_stream.error(' ===> File format not allowed. Check your file format')
        raise NotImplementedError('File format not allowed. Check your file format')
    log_stream.info(' ----> Organize data sections ... DONE')
    return data_sections_filtered

# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# method to organize data terrain
def organize_data_terrain(file_name, proj_in='EPSG:4326', proj_out='EPSG:32632'):
    log_stream.info(' ----> Organize data terrain ... ')

    terrain_grid, terrain_transform, terrain_raster = get_data_terrain(
        file_name, proj_in=proj_in, proj_out=proj_out)
    terrain_grid_height, terrain_grid_width = terrain_grid.shape
    terrain_grid_transform = terrain_grid.affine
    terrain_grid_crs = terrain_grid.crs

    log_stream.info(' ----> Organize data terrain ... DONE')

    return terrain_grid, terrain_raster, terrain_transform

# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# method to organize data area
def organize_data_area(file_name):

    log_stream.info(' ----> Organize data area ... ')
    area_grid = get_data_generic(file_name)
    log_stream.info(' ----> Organize data area ... DONE')

    return area_grid

# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# method to organize data area cell
def organize_data_area_cell(file_name):

    log_stream.info(' ----> Organize data area cell ... ')
    area_cell_grid = get_data_generic(file_name)
    log_stream.info(' ----> Organize data area cell ... DONE')

    return area_cell_grid

# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# method to organize data q_index
def organize_data_q_index(file_name, terrain_grid=None):

    log_stream.info(' ----> Organize data q_index ... ')
    if os.path.exists(file_name):
        q_idx_grid = get_data_generic(file_name)
    else:
        log_stream.warning(' ===> File q index "' + file_name + '" not found. Initialize q index with nans grid')
        q_idx_grid = deepcopy(terrain_grid)
    log_stream.info(' ----> Organize data q_index ... DONE')

    return q_idx_grid

# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# method to organize data flow directions
def organize_data_flow_directions(file_name, terrain_grid, terrain_raster,
                                  use_fdir_file=False, fdir_map=None):
    log_stream.info(' ----> Organize data flow directions ... ')

    if fdir_map is None:
        fdir_map = (8, 9, 6, 3, 2, 1, 4, 7)

    if use_fdir_file:
        fdir_grid, fdir_raster, fdir_map = get_data_flow_directions(
            file_name=file_name, grid_terrain=None, values_terrain=None,
            map_fdir=fdir_map)
    else:
        fdir_grid, fdir_raster, fdir_map = get_data_flow_directions(
            file_name=None, grid_terrain=terrain_grid, values_terrain=terrain_raster,
            map_fdir=fdir_map)

    log_stream.info(' ----> Organize data flow directions ... DONE')

    return fdir_grid, fdir_raster

# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# method to organize data flow directions
def organize_data_flow_accumulation(fdir_grid, fdir_raster, fdir_map=None):
    log_stream.info(' ----> Organize data flow accumulation ... ')

    if fdir_map is None:
        fdir_map = (8, 9, 6, 3, 2, 1, 4, 7)

    facc_raster = compute_data_flow_accumulation(fdir_grid, fdir_raster, fdir_map)

    log_stream.info(' ----> Organize data flow accumulation ... DOME')

    return facc_raster
# ----------------------------------------------------------------------------------------------------------------------
