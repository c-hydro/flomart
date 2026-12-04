"""
Library Features:

Name:          lib_utils_plot
Author(s):     Fabio Delogu (fabio.delogu@cimafoundation.org)
Date:          '20241121'
Version:       '1.0.0'
"""

# ----------------------------------------------------------------------------------------------------------------------
# Libraries
import numpy as np

import matplotlib
matplotlib.use('TkAgg')

from matplotlib import colors
import matplotlib.pyplot as plt
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# method to plot array
def plot_array(array):
    plt.figure(figsize=(8.5, 6.5))
    plt.imshow(array)
    plt.colorbar()
    plt.show()
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# Method to plot river network
def plot_river_network(grid, branches):

    fig, ax = plt.subplots(figsize=(8.5, 6.5))

    plt.xlim(grid.bbox[0], grid.bbox[2])
    plt.ylim(grid.bbox[1], grid.bbox[3])
    ax.set_aspect('equal')

    for branch in branches['features']:
        line = np.asarray(branch['geometry']['coordinates'])
        plt.plot(line[:, 0], line[:, 1])

    _ = plt.title('D8 channels', size=14)
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# Method to plot data catchment
def plot_river_catchment(grid_catch, obj_catch):
    fig, ax = plt.subplots(figsize=(8, 6))
    fig.patch.set_alpha(0)

    plt.grid('on', zorder=0)
    im = ax.imshow(np.where(obj_catch, obj_catch, np.nan), extent=grid_catch.extent,
                   zorder=1, cmap='Greys_r')

    plt.xlabel('Longitude')
    plt.ylabel('Latitude')
    plt.title('Delineated Catchment', size=14)
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# Method to plot data nodes
def plot_river_nodes(grid_nodes, obj_nodes, obj_map):
    fig = plt.figure(figsize=(8,6))
    fig.patch.set_alpha(0)

    plt.imshow(obj_nodes, extent=grid_nodes.extent, cmap='viridis', zorder=2)
    boundaries = ([0] + sorted(list(obj_map)))
    plt.colorbar(boundaries= boundaries,
                 values=sorted(obj_map))
    plt.xlabel('Longitude')
    plt.ylabel('Latitude')
    plt.title('nodes grid', size=14)
    plt.grid(zorder=-1)
    plt.tight_layout()
# ----------------------------------------------------------------------------------------------------------------------


# ----------------------------------------------------------------------------------------------------------------------
# Method to plot data accumulation
def plot_river_accumulation(grid_acc, obj_acc):
    fig, ax = plt.subplots(figsize=(8, 6))
    fig.patch.set_alpha(0)
    plt.grid('on', zorder=0)
    im = ax.imshow(obj_acc, extent=grid_acc.extent, zorder=2,
                   cmap='cubehelix',
                   norm=colors.LogNorm(1, obj_acc.max()),
                   interpolation='bilinear')
    plt.colorbar(im, ax=ax, label='Upstream Cells')
    plt.title('Flow Accumulation', size=14)
    plt.xlabel('Longitude')
    plt.ylabel('Latitude')
    plt.tight_layout()
# ----------------------------------------------------------------------------------------------------------------------
