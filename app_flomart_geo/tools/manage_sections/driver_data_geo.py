"""
Class Features

Name:          driver_data_geo
Author(s):     Fabio Delogu (fabio.delogu@cimafoundation.org)
Date:          '20241121'
Version:       '1.1.0'
"""

# ----------------------------------------------------------------------------------------------------------------------
# libraries
import logging
import os
import warnings

import pandas as pd

from copy import deepcopy
from osgeo import gdal, gdalconst

from lib_data_io_tiff import write_file_tiff
from lib_data_io_csv import write_file_csv

from lib_analysis_geo import (organize_data_section, organize_data_terrain,
                              organize_data_area, organize_data_area_cell, organize_data_q_index,
                              organize_data_flow_directions, organize_data_flow_accumulation,
                              organize_data_mask)

from lib_data_io_pickle import write_obj, read_obj
from lib_utils_io import fill_filename_tags, join_dframe, convert_string_separator
from lib_utils_system import convert_list2tuple

from lib_info_args import logger_name

# logging
log_stream = logging.getLogger(logger_name)
logging.getLogger('fiona').setLevel(logging.WARNING)
logging.getLogger('matplotlib').setLevel(logging.WARNING)
logging.getLogger('PIL').setLevel(logging.WARNING)

warnings.filterwarnings("ignore")

# debugging
# import matplotlib.pylab as plt
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# Class DriverGeo
class DriverGeo:

    # ------------------------------------------------------------------------------------------------------------------
    # Initialize class
    def __init__(self, src_dict, anc_dict, dst_dict,
                 alg_parameters=None, alg_template=None,
                 flag_type_raster='raster', flag_type_vector='vector',
                 flag_data_src_terrain='terrain', flag_data_src_flow_direction='flow_directions',
                 flag_data_src_channel_network='channel_network', flag_data_src_area='area',
                 flag_data_src_area_cell='area_cell', flag_data_src_q_idx='q_index',
                 flag_data_src_sections='sections',
                 flag_data_anc_geo_data='geo_data', flag_data_anc_geo_analysis='geo_analysis',
                 flag_data_anc_river='river',
                 flag_data_dst_mask='mask',
                 flag_data_dst_channel_network_order='channel_network_order',
                 flag_data_dst_channel_network_binary='channel_network_binary',
                 flag_data_dst_sections='sections',
                 flag_cleaning_ancillary_data=True, flag_cleaning_ancillary_analysis=True):

        self.alg_parameters = alg_parameters
        self.alg_template = alg_template

        self.flag_type_raster = flag_type_raster
        self.flag_type_vector = flag_type_vector

        self.flag_data_src_terrain = flag_data_src_terrain
        self.flag_data_src_flow_direction = flag_data_src_flow_direction
        self.flag_data_src_channel_network = flag_data_src_channel_network
        self.flag_data_src_area_cell = flag_data_src_area_cell
        self.flag_data_src_area = flag_data_src_area
        self.flag_data_src_q_idx = flag_data_src_q_idx
        self.flag_data_src_sections = flag_data_src_sections

        self.flag_data_anc_geo_data = flag_data_anc_geo_data
        self.flag_data_anc_geo_anls = flag_data_anc_geo_analysis
        self.flag_data_anc_river = flag_data_anc_river

        self.flag_data_dst_mask = flag_data_dst_mask
        self.flag_data_dst_channel_network_order = flag_data_dst_channel_network_order
        self.flag_data_dst_channel_network_binary = flag_data_dst_channel_network_binary
        self.flag_data_dst_sections = flag_data_dst_sections

        self.file_name_tag = 'file_name'
        self.folder_name_tag = 'folder_name'

        self.folder_name_src_terrain = src_dict[self.flag_type_raster][self.flag_data_src_terrain][self.folder_name_tag]
        self.file_name_src_terrain = src_dict[self.flag_type_raster][self.flag_data_src_terrain][self.file_name_tag]
        self.file_path_src_terrain = os.path.join(self.folder_name_src_terrain, self.file_name_src_terrain)

        self.folder_name_src_fdir = src_dict[self.flag_type_raster][self.flag_data_src_flow_direction][self.folder_name_tag]
        self.file_name_src_fdir = src_dict[self.flag_type_raster][self.flag_data_src_flow_direction][self.file_name_tag]
        self.file_path_src_fdir = os.path.join(self.folder_name_src_fdir, self.file_name_src_fdir)

        self.folder_name_src_cnet = src_dict[self.flag_type_raster][self.flag_data_src_channel_network][self.folder_name_tag]
        self.file_name_src_cnet = src_dict[self.flag_type_raster][self.flag_data_src_channel_network][self.file_name_tag]
        self.file_path_src_cnet = os.path.join(self.folder_name_src_cnet, self.file_name_src_cnet)

        self.folder_name_src_area_cell = src_dict[self.flag_type_raster][self.flag_data_src_area_cell][self.folder_name_tag]
        self.file_name_src_area_cell = src_dict[self.flag_type_raster][self.flag_data_src_area_cell][self.file_name_tag]
        self.file_path_src_area_cell = os.path.join(self.folder_name_src_area_cell, self.file_name_src_area_cell)

        self.folder_name_src_area = src_dict[self.flag_type_raster][self.flag_data_src_area][self.folder_name_tag]
        self.file_name_src_area = src_dict[self.flag_type_raster][self.flag_data_src_area][self.file_name_tag]
        self.file_path_src_area = os.path.join(self.folder_name_src_area, self.file_name_src_area)

        self.folder_name_src_q_idx = src_dict[self.flag_type_raster][self.flag_data_src_q_idx][self.folder_name_tag]
        self.file_name_src_q_idx = src_dict[self.flag_type_raster][self.flag_data_src_q_idx][self.file_name_tag]
        self.file_path_src_q_idx = os.path.join(self.folder_name_src_q_idx, self.file_name_src_q_idx)

        self.folder_name_src_sections = src_dict[self.flag_type_vector][self.flag_data_src_sections][self.folder_name_tag]
        self.file_name_src_sections = src_dict[self.flag_type_vector][self.flag_data_src_sections][self.file_name_tag]
        self.file_path_src_sections = os.path.join(self.folder_name_src_sections, self.file_name_src_sections)

        self.folder_name_anc_geo_data = anc_dict[self.flag_data_anc_geo_data][self.folder_name_tag]
        self.file_name_anc_geo_data = anc_dict[self.flag_data_anc_geo_data][self.file_name_tag]
        self.file_path_anc_geo_data = os.path.join(self.folder_name_anc_geo_data, self.file_name_anc_geo_data)

        self.folder_name_anc_geo_anls = anc_dict[self.flag_data_anc_geo_anls][self.folder_name_tag]
        self.file_name_anc_geo_anls = anc_dict[self.flag_data_anc_geo_anls][self.file_name_tag]
        self.file_path_anc_geo_anls = os.path.join(self.folder_name_anc_geo_anls, self.file_name_anc_geo_anls)

        self.folder_name_anc_river = anc_dict[self.flag_data_anc_river][self.folder_name_tag]
        self.file_name_anc_river = anc_dict[self.flag_data_anc_river][self.file_name_tag]
        self.file_path_anc_river = os.path.join(self.folder_name_anc_river, self.file_name_anc_river)

        self.folder_name_dst_mask = dst_dict[self.flag_type_raster][self.flag_data_dst_mask][self.folder_name_tag]
        self.file_name_dst_mask = dst_dict[self.flag_type_raster][self.flag_data_dst_mask][self.file_name_tag]
        self.file_path_dst_mask = os.path.join(self.folder_name_dst_mask, self.file_name_dst_mask)

        self.folder_name_dst_cnet_order = dst_dict[self.flag_type_raster][self.flag_data_dst_channel_network_order][self.folder_name_tag]
        self.file_name_dst_cnet_order = dst_dict[self.flag_type_raster][self.flag_data_dst_channel_network_order][self.file_name_tag]
        self.file_path_dst_cnet_order = os.path.join(self.folder_name_dst_cnet_order, self.file_name_dst_cnet_order)

        self.folder_name_dst_cnet_binary = dst_dict[self.flag_type_raster][self.flag_data_dst_channel_network_binary][self.folder_name_tag]
        self.file_name_dst_cnet_binary = dst_dict[self.flag_type_raster][self.flag_data_dst_channel_network_binary][self.file_name_tag]
        self.file_path_dst_cnet_binary = os.path.join(self.folder_name_dst_cnet_binary, self.file_name_dst_cnet_binary)

        self.folder_name_dst_sections = dst_dict[self.flag_type_vector][self.flag_data_dst_sections][self.folder_name_tag]
        self.file_name_dst_sections = dst_dict[self.flag_type_vector][self.flag_data_dst_sections][self.file_name_tag]
        self.file_path_dst_sections = os.path.join(self.folder_name_dst_sections, self.file_name_dst_sections)

        self.alg_parameter_fdir_map = convert_list2tuple(self.alg_parameters['flow_direction_map'])
        self.alg_parameter_acc_thr = self.alg_parameters['acc_thr']
        self.alg_parameter_proj_degree = self.alg_parameters['proj_degree']
        self.alg_parameter_proj_meters = self.alg_parameters['proj_meters']

        self.flag_cleaning_ancillary_data = flag_cleaning_ancillary_data
        self.flag_cleaning_ancillary_analysis = flag_cleaning_ancillary_analysis

    # ------------------------------------------------------------------------------------------------------------------

    # ------------------------------------------------------------------------------------------------------------------
    # method to dump data
    def dump_data(self, data_collections, analysis_collections):

        # info start dump data
        log_stream.info(' ---> Dump geographical datasets ... ')

        # get data sections and grid
        data_sections = data_collections['section']
        data_grid = data_collections['map']['terrain_grid']
        # get analysis metrics and info
        anls_mask_metrics = analysis_collections['mask_metrics']
        anls_mask_info = analysis_collections['mask_info']

        # get file path(s)
        file_path_dst_mask = self.file_path_dst_mask
        file_path_dst_cnet_order = self.file_path_dst_cnet_order
        file_path_dst_cnet_binary = self.file_path_dst_cnet_binary
        file_path_dst_sections = self.file_path_dst_sections

        # define grid information
        grid_height, grid_width = data_grid.shape
        grid_transform, grid_crs = data_grid.affine, data_grid.crs

        # dump start point data
        log_stream.info(' ----> Point datasets ... ')

        # section analysis metrics and data
        dframe_analysis_section = pd.DataFrame.from_dict(anls_mask_info, orient='index')
        dframe_data_section = pd.DataFrame.from_dict(data_sections, orient='index')
        # join dataframes
        dframe_common_sections = join_dframe(
            dframe_data_section, dframe_analysis_section, join_by='index',
            column_ref=None, column_suffix='_analysis')

        # Save information to tiff for mask
        folder_name_dst, file_name_dst = os.path.split(file_path_dst_sections)
        os.makedirs(folder_name_dst, exist_ok=True)

        write_file_csv(file_path_dst_sections, dframe_common_sections, dframe_index_format=None)

        # dump end point data
        log_stream.info(' ----> Point datasets ... DONE')

        # dump start map data
        log_stream.info(' ----> Map datasets ... ')

        # iterate over section(s)
        for section_key, section_fields in data_sections.items():

            # get and parse section data
            section_name = convert_string_separator(section_key)

            # section analysis
            section_catch_values = anls_mask_metrics[section_key]['mask']
            section_streams_values = anls_mask_metrics[section_key]['channel_network_order']
            section_streams_binary = anls_mask_metrics[section_key]['channel_network_binary']

            # define filename(s)
            file_name_dst_mask = fill_filename_tags(
                file_path_dst_mask,
                template_tags=self.alg_template, template_values={'section_name': section_name})

            file_name_dst_cnet_order = fill_filename_tags(
                file_path_dst_cnet_order,
                template_tags=self.alg_template, template_values={'section_name': section_name})

            file_name_dst_cnet_binary = fill_filename_tags(
                file_path_dst_cnet_binary,
                template_tags=self.alg_template, template_values={'section_name': section_name})

            # Save information to tiff for mask
            folder_name_dst, file_name_dst = os.path.split(file_name_dst_mask)
            os.makedirs(folder_name_dst, exist_ok=True)

            write_file_tiff(file_name_dst_mask, section_catch_values,
                            grid_width, grid_height, grid_transform,
                            file_format=gdalconst.GDT_Int32)

            # Save information to tiff in order format
            folder_name_dst, file_name_dst = os.path.split(file_name_dst_cnet_order)
            os.makedirs(folder_name_dst, exist_ok=True)

            write_file_tiff(file_name_dst_cnet_order, section_streams_values,
                            grid_width, grid_height, grid_transform,
                            file_format=gdalconst.GDT_Int32)

            # Save information to tiff in binary format
            folder_name_dst, file_name_dst = os.path.split(file_name_dst_cnet_binary)
            os.makedirs(folder_name_dst, exist_ok=True)

            write_file_tiff(file_name_dst_cnet_binary, section_streams_binary,
                            grid_width, grid_height, grid_transform,
                            file_format=gdalconst.GDT_Int32)

        # dump end map data
        log_stream.info(' ----> Map datasets ... DONE')

        # info end dump data
        log_stream.info(' ---> Dump geographical datasets ... ')
    # ------------------------------------------------------------------------------------------------------------------

    # ------------------------------------------------------------------------------------------------------------------
    # method to analyze data
    def analyze_data(self, data_collections):

        # info start analyze data
        log_stream.info(' ---> Analyze geographical datasets ... ')

        # get data map and section
        data_map, data_sections = data_collections['map'], data_collections['section']

        data_terrain_grid, data_terrain_raster = data_map['terrain_grid'], data_map['terrain_raster']
        data_terrain_transform = data_map['terrain_transform']['transform_meters']
        data_fdir_grid, data_fdir_raster = data_map['flow_direction_grid'], data_map['flow_direction_raster']
        data_facc_raster = data_map['flow_accumulation_raster']

        # get file path(s)
        file_path_anc_anls = self.file_path_anc_geo_anls

        # delete ancillary file(s) if required
        if self.flag_cleaning_ancillary_analysis:
            if os.path.exists(file_path_anc_anls):
                os.remove(file_path_anc_anls)

        # check ancillary file(s) availability
        if not os.path.exists(file_path_anc_anls):

            # organize data mask
            data_section_mask_metrics, data_section_mask_info = organize_data_mask(
                data_sections, data_terrain_grid, data_terrain_transform,
                data_fdir_grid, data_fdir_raster, data_facc_raster,
                fdir_map=self.alg_parameter_fdir_map, acc_thr=self.alg_parameter_acc_thr)

            # organize data collection
            data_collection = {
                'mask_metrics': data_section_mask_metrics,
                "mask_info": data_section_mask_info
            }

            # save ancillary file
            folder_name_anc, file_name_anc = os.path.split(file_path_anc_anls)
            os.makedirs(folder_name_anc, exist_ok=True)
            write_obj(file_path_anc_anls, data_collection)

        else:
            # read ancillary file(s)
            data_collection = read_obj(file_path_anc_anls)

        # info end analyze data
        log_stream.info(' ---> Analyze geographical datasets ... DONE')

        return data_collection
    # ------------------------------------------------------------------------------------------------------------------

    # ------------------------------------------------------------------------------------------------------------------
    # method to organize data
    def organize_data(self):

        # info start organize data
        log_stream.info(' ---> Organize geographical datasets ... ')

        # get file path(s) source
        file_path_src_sections = self.file_path_src_sections
        file_path_src_terrain, file_path_src_fdir = self.file_path_src_terrain, self.file_name_src_fdir
        file_path_src_area_cell, file_path_src_area = self.file_path_src_area_cell, self.file_path_src_area
        file_path_src_q_idx = self.file_path_src_q_idx
        # get file path(s) ancillary
        file_path_anc_data, file_path_anc_anls = self.file_path_anc_geo_data, self.file_path_anc_geo_anls

        # delete ancillary file(s) if required
        if self.flag_cleaning_ancillary_data or self.flag_cleaning_ancillary_analysis:
            if os.path.exists(file_path_anc_data):
                os.remove(file_path_anc_data)
            if os.path.exists(file_path_anc_anls):
                os.remove(file_path_anc_anls)

        # check ancillary file(s) availability
        if not os.path.exists(file_path_anc_data):

            # organize data sections
            data_sections_db = organize_data_section(
                file_path_src_sections, section_domain=self.alg_parameters.get('section_domain'))

            # organize data terrain
            data_terrain_grid, data_terrain_raster, data_terrain_transform = organize_data_terrain(
                file_path_src_terrain, proj_in=self.alg_parameter_proj_degree, proj_out=self.alg_parameter_proj_meters)

            # organize data flow directions
            data_fdir_grid, data_fdir_raster = organize_data_flow_directions(
                file_path_src_fdir, data_terrain_grid, data_terrain_raster)

            # organize data area
            data_area_grid = organize_data_area(file_path_src_area)

            # organize data area
            data_area_cell_grid = organize_data_area_cell(file_path_src_area_cell)

            # organize data q index
            data_q_index = organize_data_q_index(file_path_src_q_idx)

            # organize data flow accumulation
            data_facc_raster = organize_data_flow_accumulation(
                data_fdir_grid, data_fdir_raster, fdir_map=self.alg_parameter_fdir_map)

            # organize data collection
            data_collection = {
                'map': {
                    'terrain_grid': data_terrain_grid, 'terrain_raster': data_terrain_raster,
                    'terrain_transform': data_terrain_transform,
                    'area_grid': data_area_grid, 'area_cell_grid': data_area_cell_grid,
                    'q_index': data_q_index,
                    'flow_direction_grid': data_fdir_grid, 'flow_direction_raster': data_fdir_raster,
                    'flow_accumulation_raster': data_facc_raster},
                "section": data_sections_db
            }

            # save ancillary file
            folder_name_anc, file_name_anc = os.path.split(file_path_anc_data)
            os.makedirs(folder_name_anc, exist_ok=True)
            write_obj(file_path_anc_data, data_collection)

        else:
            # read ancillary file(s)
            data_collection = read_obj(file_path_anc_data)

        # info end organize data
        log_stream.info(' ---> Organize geographical datasets ... DONE')

        return data_collection
    # ------------------------------------------------------------------------------------------------------------------

# ----------------------------------------------------------------------------------------------------------------------
