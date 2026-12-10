"""
Class Features

Name:          driver_graph_river
Author(s):     Fabio Delogu (fabio.delogu@cimafoundation.org)
Date:          '20220701'
Version:       '1.0.0'
"""

######################################################################################
# Library
import logging
import os
import numpy as np

from rivgraph.classes import river
from rivgraph.mask_to_graph import simplify_skel
from rivgraph import geo_utils
from rivgraph.rivers import river_utils
from rivgraph.io_utils import pickle_links_and_nodes, unpickle_links_and_nodes

from copy import deepcopy

from lib_data_io_tiff import write_obj, read_obj
from lib_utils_io import fill_filename_tags
from lib_utils_system import convert_list2tuple, make_folder

from lib_info_args import logger_name

logging.getLogger('fiona').setLevel(logging.WARNING)

# Logging
log_stream = logging.getLogger(logger_name)

# Debug
# import matplotlib.pylab as plt
######################################################################################


# -------------------------------------------------------------------------------------
# Class DriverRiver
class DriverRiver:

    # -------------------------------------------------------------------------------------
    # Initialize class
    def __init__(self, src_dict, anc_dict, dst_dict,
                 geo_collection=None,
                 alg_parameters=None, alg_template=None,
                 flag_data_anc_collection_river='collection_river',
                 flag_data_dst_channel_network_skeleton='channel_network_skeleton',
                 flag_data_dst_channel_network_connections='channel_network_connection',
                 flag_cleaning_ancillary_data=True):

        self.geo_collection = geo_collection

        self.alg_parameters = alg_parameters
        self.alg_template = alg_template

        self.flag_data_anc_collection_river = flag_data_anc_collection_river

        self.flag_data_dst_channel_network_connections = flag_data_dst_channel_network_connections
        self.flag_data_dst_channel_network_skeleton = flag_data_dst_channel_network_skeleton

        self.file_name_tag = 'file_name'
        self.folder_name_tag = 'folder_name'

        self.folder_name_anc_collects_river = anc_dict[self.flag_data_anc_collection_river][self.folder_name_tag]
        self.file_name_anc_collects_river = anc_dict[self.flag_data_anc_collection_river][self.file_name_tag]
        self.file_path_anc_collects_river = os.path.join(self.folder_name_anc_collects_river, self.file_name_anc_collects_river)

        self.folder_name_dst_cnet_skel = dst_dict[self.flag_data_dst_channel_network_skeleton][self.folder_name_tag]
        self.file_name_dst_cnet_skel = dst_dict[self.flag_data_dst_channel_network_skeleton][self.file_name_tag]
        self.file_path_dst_cnet_skel = os.path.join(self.folder_name_dst_cnet_skel, self.file_name_dst_cnet_skel)

        self.folder_name_dst_cnet_connects = dst_dict[self.flag_data_dst_channel_network_connections][self.folder_name_tag]
        self.file_name_dst_cnet_connects = dst_dict[self.flag_data_dst_channel_network_connections][self.file_name_tag]
        self.file_path_dst_cnet_connects = os.path.join(self.folder_name_dst_cnet_connects, self.file_name_dst_cnet_connects)

        self.alg_parameter_fdir_map = convert_list2tuple(self.alg_parameters['flow_direction_map'])
        self.alg_parameter_acc_thr = self.alg_parameters['acc_thr']
        self.alg_parameter_exit_sides = self.alg_parameters['exit_sides']

        self.section_db = self.geo_collection['section']['db']
        self.section_channel_network = self.geo_collection['section']['channel_network']

        self.flag_cleaning_ancillary_data = flag_cleaning_ancillary_data

    # -------------------------------------------------------------------------------------

    # -------------------------------------------------------------------------------------
    # Method to parse section name
    @staticmethod
    def parse_section_name(section_name):
        section_name = section_name.lower().replace(':', '_')
        return section_name
    # -------------------------------------------------------------------------------------

    # -------------------------------------------------------------------------------------
    # Method to initialize obj river
    def initialize_river_obj(self, section_name, section_file_path_mask, verbose_object=False):

        section_folder_name, _ = os.path.split(section_file_path_mask)

        obj_river = river(section_name, section_file_path_mask, section_folder_name,
                          exit_sides=self.alg_parameter_exit_sides, verbose=verbose_object)

        return obj_river
    # -------------------------------------------------------------------------------------

    # -------------------------------------------------------------------------------------
    # Method to compute river skeleton
    @staticmethod
    def compute_river_skeleton(obj_river, section_file_path_skel=None):

        if section_file_path_skel is not None:
            obj_river.paths['Iskel'] = section_file_path_skel
        file_path_skeleton = obj_river.paths['Iskel']

        section_folder_name, _ = os.path.split(file_path_skeleton)
        make_folder(section_folder_name)

        if os.path.exists(file_path_skeleton):
            os.remove(file_path_skeleton)

        obj_river.skeletonize()
        obj_river.Iskel = simplify_skel(obj_river.Iskel)
        obj_river.to_geotiff('skeleton')

        return file_path_skeleton

    # -------------------------------------------------------------------------------------

    # -------------------------------------------------------------------------------------
    # Method to compute river network
    @staticmethod
    def compute_river_network(obj_river):
        # Compute and save river network
        obj_river.compute_network()
        obj_river.to_geovectors('network', ftype='json')

        file_path_links = obj_river.paths['links']
        file_path_nodes = obj_river.paths['nodes']

        return file_path_links, file_path_nodes

    # -------------------------------------------------------------------------------------

    # -------------------------------------------------------------------------------------
    # Method to compute river metrics
    @staticmethod
    def compute_river_metrics(obj_river, section_file_path_connects):

        section_folder_name, _ = os.path.split(section_file_path_connects)
        make_folder(section_folder_name)

        if os.path.exists(section_file_path_connects):
            os.remove(section_file_path_connects)

        # Compute morphologic metrics
        obj_river.compute_link_width_and_length()
        adj_w_river = obj_river.adjacency_matrix(weight='len_adj', normalized=True)

        # Save nodes and links in pickle format
        node_river, link_river = obj_river.nodes, obj_river.links
        image_gt, image_crs, image_shape = obj_river.gt, obj_river.crs, obj_river.imshape
        common_idx, common_id = node_river['idx'], node_river['id']

        pickle_links_and_nodes(node_river, link_river, path_out=section_file_path_connects)

        river_metrics = {
            'river_node': node_river, 'river_link': link_river,
            'river_image_gt': image_gt, 'river_image_crs': image_crs, 'river_image_shape': image_shape,
            'river_common_idx': common_idx, 'river_common_id': common_id
        }

        return river_metrics

    # -------------------------------------------------------------------------------------

    # -------------------------------------------------------------------------------------
    # Method to compute river centerline
    @staticmethod
    def compute_river_centerline(obj_river):

        centerline_pix, valley_centerline_widths = river_utils.mask_to_centerline(obj_river.Iskel, obj_river.exit_sides)
        max_valley_width_pixels = np.max(valley_centerline_widths)
        centerline = geo_utils.xy_to_coords(centerline_pix[:, 0], centerline_pix[:, 1], obj_river.gt)
        obj_river.centerline = centerline

        obj_river.to_geovectors('centerline', ftype='json')
    # -------------------------------------------------------------------------------------

    # -------------------------------------------------------------------------------------
    # Method to organize data river
    def organize_data_river(self):

        log_stream.info(' ----> Organize river connections ... ')

        section_db = self.section_db
        section_channel_network = self.section_channel_network

        section_river_file, section_river_metrics = {}, {}
        for section_key, section_fields in section_db.items():

            log_stream.info(' -----> River Section "' + section_key + '" ... ')

            # section_key = 'Metauro:FoceMetauro'

            section_name = self.parse_section_name(section_key)
            section_file_path_mask = section_channel_network[section_key]['channel_network_binary']

            section_file_path_cnet_connects = fill_filename_tags(
                self.file_path_dst_cnet_connects,
                template_tags=self.alg_template, template_values={'section_name': section_name})

            section_file_path_cnet_skel = fill_filename_tags(
                self.file_path_dst_cnet_skel,
                template_tags=self.alg_template, template_values={'section_name': section_name})

            # Initialize river obj
            obj_river = self.initialize_river_obj(section_name, section_file_path_mask)
            # Compute river skeleton
            section_file_path_cnet_skel = self.compute_river_skeleton(obj_river, section_file_path_cnet_skel)
            # Compute river network
            section_file_path_cnet_links, section_file_path_cnet_nodes = self.compute_river_network(obj_river)
            # Compute river metrics
            section_metrics = self.compute_river_metrics(obj_river, section_file_path_cnet_connects)

            section_river_file[section_key] = {
                'channel_network_links': section_file_path_cnet_links,
                'channel_network_nodes': section_file_path_cnet_nodes,
                'channel_network_skeleton': section_file_path_cnet_skel,
                'channel_network_connection': section_file_path_cnet_connects,
            }

            section_river_metrics[section_key] = section_metrics

            obj_river = None
            log_stream.info(' -----> River Section "' + section_key + '" ... DONE')

        log_stream.info(' ----> Organize river connections ... DONE')

        return section_river_file, section_river_metrics

    # -------------------------------------------------------------------------------------

    # -------------------------------------------------------------------------------------
    # Method to merge data
    def merge_data_river(self, river_collection_file, river_collection_metrics):

        data_collection = deepcopy(self.geo_collection)
        section_collection = self.section_channel_network

        tmp_collection = {}
        for river_key, river_fields in river_collection_file.items():

            if river_key in list(section_collection.keys()):

                section_fields = section_collection[river_key]
                data_fields = {**section_fields, **river_fields}
                tmp_collection[river_key] = data_fields

        data_collection['section']['channel_network'] = tmp_collection
        data_collection['section']['river_metrics'] = river_collection_metrics

        return data_collection

    # -------------------------------------------------------------------------------------

    # -------------------------------------------------------------------------------------
    # Method to organize data
    def organize_data(self):

        log_stream.info(' ---> Organize river datasets ... ')

        if self.flag_cleaning_ancillary_data:
            if os.path.exists(self.file_path_anc_collects_river):
                os.remove(self.file_path_anc_collects_river)

        if not os.path.exists(self.file_path_anc_collects_river):

            river_collection_file, river_collection_metrics = self.organize_data_river()
            data_collection = self.merge_data_river(river_collection_file, river_collection_metrics)

            folder_name_anc, file_name_anc = os.path.split(self.file_path_anc_collects_river)
            make_folder(folder_name_anc)

            write_obj(self.file_path_anc_collects_river, data_collection)

        else:

            data_collection = read_obj(self.file_path_anc_collects_river)

        log_stream.info(' ---> Organize river datasets ... DONE')

        return data_collection
    # -------------------------------------------------------------------------------------

# -------------------------------------------------------------------------------------
