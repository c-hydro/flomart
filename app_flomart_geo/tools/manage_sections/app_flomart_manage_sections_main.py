#!/usr/bin/python3
"""
FLOMART - Manage Sections

__date__ = '20241126'
__version__ = '1.0.0'
__author__ =
        'Fabio Delogu (fabio.delogu@cimafoundation.org)'
__library__ = 'flomart'

General command line:
python3 app_flomart_manage_sections_main.py -settings_file configuration.json

Version(s):
20241126 (1.0.0) --> Beta version
"""

# ----------------------------------------------------------------------------------------------------------------------
# libraries
import json
import logging
import os
import time

from argparse import ArgumentParser
from pathlib import Path
# ----------------------------------------------------------------------------------------------------------------------

# ----------------------------------------------------------------------------------------------------------------------
# Algorithm information
project_name = 'flomart'
alg_name = 'Application for computing information file'
alg_type = 'Package'
alg_version = '1.0.0'
alg_release = '2024-11-15'
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# Script Main
def main():

    # ------------------------------------------------------------------------------------------------------------------
    # Get algorithm settings
    args = get_args()
    settings_path = Path(args.alg_settings).resolve()
    with settings_path.open(encoding='utf-8') as settings_file:
        data_settings = json.load(settings_file)

    if data_settings.get('mode') == 'assignment_areas':
        from lib_info_assignment import write_hydraulic_info

        start_time = time.monotonic()
        print(f' ==> FLOMART INFO - {data_settings["domain"]} ... START')
        try:
            destination, count = write_hydraulic_info(data_settings, settings_path.parent, args.overwrite)
        except (OSError, ValueError, KeyError) as error:
            raise SystemExit(f'FloMart INFO failed: {error}') from error
        print(f' ==> Saved {count} sections to {destination}')
        print(f' ==> TIME ELAPSED: {time.monotonic() - start_time:.1f} seconds')
        print(' ==> ... END')
        return

    run_legacy(data_settings)


def run_legacy(data_settings):
    from driver_data_geo import DriverGeo
    from lib_utils_logging import set_logging_file
    from lib_info_args import logger_name, logger_format

    log_stream = logging.getLogger(logger_name)

    # Set algorithm logging
    set_logging_file(
        logger_name=logger_name,
        logger_formatter=logger_format,
        logger_file=os.path.join(data_settings['log']['folder_name'], data_settings['log']['file_name']))
    # ------------------------------------------------------------------------------------------------------------------

    # ------------------------------------------------------------------------------------------------------------------
    # Info algorithm
    log_stream.info(' ============================================================================ ')
    log_stream.info(' ==> ' + alg_name + ' (Version: ' + alg_version + ' Release_Date: ' + alg_release + ')')
    log_stream.info(' ==> START ... ')
    log_stream.info(' ')

    # Time algorithm information
    start_time = time.time()
    # ------------------------------------------------------------------------------------------------------------------

    # ------------------------------------------------------------------------------------------------------------------
    # geographical datasets driver
    driver_data_geo = DriverGeo(
        src_dict=data_settings['data']['source'],
        anc_dict=data_settings['data']['ancillary'],
        dst_dict=data_settings['data']['destination'],
        alg_parameters=data_settings['parameters'], alg_template=data_settings['template'],
        flag_cleaning_ancillary_data=data_settings['flag']['flag_cleaning_ancillary_geo_data'],
        flag_cleaning_ancillary_analysis=data_settings['flag']['flag_cleaning_ancillary_geo_analysis'])
    # method to organize geo data
    geo_data_collection = driver_data_geo.organize_data()
    # method to analyze geo data
    geo_analysis_collection = driver_data_geo.analyze_data(geo_data_collection)
    # method to dump geo data
    driver_data_geo.dump_data(geo_data_collection, geo_analysis_collection)

    # river datasets driver
    if data_settings['parameters'].get('exit_sides'):
        from driver_data_river import DriverRiver

        driver_graph_river = DriverRiver(
            src_dict=data_settings['data']['source'],
            anc_dict=data_settings['data']['ancillary'],
            dst_dict=data_settings['data']['destination'],
            geo_collection=geo_data_collection,
            alg_parameters=data_settings['parameters'], alg_template=data_settings['template'],
            flag_cleaning_ancillary_data=data_settings['flag']['flag_cleaning_ancillary_river_data'])
        driver_graph_river.organize_data()
    # ------------------------------------------------------------------------------------------------------------------

    # ------------------------------------------------------------------------------------------------------------------
    # Info algorithm
    time_elapsed = round(time.time() - start_time, 1)

    log_stream.info(' ')
    log_stream.info(' ==> ' + alg_name + ' (Version: ' + alg_version + ' Release_Date: ' + alg_release + ')')
    log_stream.info(' ==> TIME ELAPSED: ' + str(time_elapsed) + ' seconds')
    log_stream.info(' ==> ... END')
    log_stream.info(' ==> Bye, Bye')
    log_stream.info(' ============================================================================ ')
    # ------------------------------------------------------------------------------------------------------------------

# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# Method to get script argument(s)
def get_args():
    parser_handle = ArgumentParser()
    parser_handle.add_argument('-settings_file', dest='alg_settings', default='configuration.json')
    parser_handle.add_argument('--overwrite', action='store_true',
                               help='Replace the generated Assignment Areas hydraulic JSON')
    return parser_handle.parse_args()
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# Call script from external library
if __name__ == '__main__':
    main()
# ----------------------------------------------------------------------------------------------------------------------
