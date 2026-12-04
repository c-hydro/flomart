"""
Library Features:

Name:          lib_data_io_json
Author(s):     Fabio Delogu (fabio.delogu@cimafoundation.org)
Date:          '20241121'
Version:       '1.0.0'
"""

# ----------------------------------------------------------------------------------------------------------------------
# libraries
import logging
import json

from lib_info_args import logger_name

# Logging
log_stream = logging.getLogger(logger_name)
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# method to read json file
def read_file_json(file_name):
    with open(file_name) as file_handle:
        file_data = json.load(file_handle)  #, encoding='utf-8')
    return file_data
# ----------------------------------------------------------------------------------------------------------------------
