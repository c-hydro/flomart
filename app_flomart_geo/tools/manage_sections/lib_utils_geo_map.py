"""
Library Features:

Name:          lib_utils_geo_map
Author(s):     Fabio Delogu (fabio.delogu@cimafoundation.org)
Date:          '20241115'
Version:       '1.1.0'
"""


# ----------------------------------------------------------------------------------------------------------------------
# Libraries
import logging
import rasterio
import numpy as np

from copy import deepcopy

from osgeo import gdal

from pysheds.grid import Grid
from pysheds.view import Raster, ViewFinder

from lib_info_args import logger_name

# logging
log_stream = logging.getLogger(logger_name)
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# Method to get terrain data
def get_data_terrain(file_name, proj_in='EPSG:4326', proj_out='EPSG:32632'):

    if file_name.endswith('txt'):
        grid_terrain = Grid.from_ascii(file_name)
        values_terrain = grid_terrain.read_ascii(file_name)
    elif file_name.endswith('tif') or file_name.endswith('tiff'):
        grid_terrain = Grid.from_raster(file_name)
        values_terrain = grid_terrain.read_raster(file_name)
    else:
        raise NotImplementedError('Data type is not supported yet')

    values_terrain_pit_filled = grid_terrain.fill_pits(values_terrain)
    values_terrain_flooded = grid_terrain.fill_depressions(values_terrain_pit_filled)
    values_terrain_inflated = grid_terrain.resolve_flats(values_terrain_flooded)

    # compute raster transformation info (from degree to meters)
    raster_in = gdal.Open(file_name)
    raster_out = gdal.Warp(destNameOrDestDS='', srcDSOrSrcDSTab=raster_in, format="MEM",
                           srcSRS=proj_in, dstSRS=proj_out)

    transform_in = raster_in.GetGeoTransform()
    transform_out = raster_out.GetGeoTransform()

    grid_transform = {'transform_degree': transform_in, 'transform_meters': transform_out}

    return grid_terrain, grid_transform, values_terrain_inflated

# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# method to get data generic
def get_data_generic(file_name):

    if file_name.endswith('txt'):
        grid_generic = Grid.from_ascii(file_name)
        values_generic = grid_generic.read_ascii(file_name)
    elif file_name.endswith('tif') or file_name.endswith('tiff'):
        grid_generic = Grid.from_raster(file_name)
        values_generic = grid_generic.read_raster(file_name)
    else:
        raise NotImplementedError('Data type is not supported yet')

    return grid_generic
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# Method to get flow directions data
def get_data_flow_directions(file_name=None, grid_terrain=None, values_terrain=None, map_fdir=None):

    if map_fdir is None:
        map_fdir = (8, 9, 6, 3, 2, 1, 4, 7)

    if (file_name is not None) and ((grid_terrain is None) and (values_terrain is None)):
        grid_fdir = Grid.from_ascii(file_name)
        values_fdir = grid_fdir.read_ascii(file_name)
        values_fdir = np.array(values_fdir).astype(int)

        view_finder = grid_fdir.viewfinder
        view_finder.nodata = 0
        raster_fdir = Raster(values_fdir, viewfinder=view_finder)

    elif (file_name is None) and ((grid_terrain is not None) and (values_terrain is not None)):

        grid_fdir = deepcopy(grid_terrain)
        values_fdir = grid_fdir.flowdir(values_terrain, dirmap=map_fdir)

    return grid_fdir, values_fdir, map_fdir
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# Method to convert array 2 raster
def convert_array_2_raster(grid, obj_array, no_data_array=0, obj_dtype=float):
    obj_array = obj_array.astype(obj_dtype)
    view_finder = grid.viewfinder
    view_finder.nodata = no_data_array
    obj_raster = Raster(obj_array, viewfinder=view_finder)
    return obj_raster
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# Method to convert raster to array
def convert_raster_2_array(obj_raster, obj_dtype=float):
    obj_array = np.array(obj_raster).astype(obj_dtype)
    return obj_array
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# Method to compute data flow accumulation
def compute_data_flow_accumulation(grid_fdir, fdir, mdir):
    acc = grid_fdir.accumulation(fdir, dirmap=mdir)
    return acc
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# Method to convert geographical coordinates to idxs coordinates
def convert_coords_geo2idx(grid, point_lon, point_lat):
    point_x, point_y = grid.nearest_cell(point_lon, point_lat)
    return point_x, point_y
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# Method to snap point coordinates to accumulation cell
def snap_coords_point(x, y, grid, values_acc, thr_acc=1000):
    # Specify pour point
    # x, y = 9.341, 44.314
    # Snap pour point to high accumulation cell
    x_snap, y_snap = grid.snap_to_mask(values_acc >= thr_acc, (x, y))
    return x_snap, y_snap
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# Method to compute catchment branches
def compute_data_river(grid_fdir, obj_fdir, map_fdir, obj_acc, thr_acc=1000):
    obj_branches = grid_fdir.extract_river_network(obj_fdir, obj_acc > thr_acc, dirmap=map_fdir)
    obj_streams = grid_fdir.stream_order(obj_fdir, obj_acc > thr_acc, dirmap=map_fdir)
    return obj_streams, obj_branches
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# Method to compute catchment mask (xy_type='coordinate' or 'index')
def compute_catchment_mask(x_out, y_out, grid_fdir, obj_fdir, map_fdir, xy_type='index'):
    # Delineate the catchment
    obj_catch = grid_fdir.catchment(x=x_out, y=y_out, fdir=obj_fdir, dirmap=map_fdir, xytype=xy_type)
    return obj_catch
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# method to compute catchment area
def compute_catchment_area(grid_values, grid_transform, unit_type='kilometers', decimal_round=2):

    grid_values[grid_values <= 0] = 0
    grid_values[grid_values > 0] = 1

    grid_n = np.sum(grid_values)
    grid_area = grid_n * np.abs(grid_transform[1]) * np.abs(grid_transform[5])

    if unit_type == 'kilometers':
        grid_area = grid_area / 1000000
    elif unit_type == 'meters':
        pass
    else:
        raise NotImplementedError('Unit type is not supported yet')

    grid_area = np.round(grid_area, decimal_round)

    return grid_area, grid_n
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# Method to clip data over catchment
def clip_catchment_mask(grid, catch):
    grid.clip_to(catch)
    return grid
# ----------------------------------------------------------------------------------------------------------------------
