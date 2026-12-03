"""Save visual checks for the source crop, section labels and hydraulic grid."""

import numpy as np
import rasterio
from matplotlib import colormaps
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.colors import BoundaryNorm, ListedColormap, LogNorm
from matplotlib.figure import Figure
from matplotlib.patches import Patch, Rectangle
from rasterio.transform import array_bounds


def checkpoint_names(domain, geometry_only=False):
    final_stage = "projected_grid" if geometry_only else "hydraulic_grid"
    return [f"{domain}_check_{stage}.png" for stage in
            ("crop", "delineation", "outlet_overrides", final_stage)]


def new_figure(domain, panels=1):
    figure = Figure(figsize=(7 * panels, 6.8), layout="constrained")
    FigureCanvasAgg(figure)
    figure.suptitle(domain, fontsize=15, fontweight="bold")
    return figure, figure.subplots(1, panels, squeeze=False)[0]


def source_image(ax, values, title, **style):
    rows, cols = values.shape
    image = ax.imshow(values, extent=(0.5, cols + 0.5, rows + 0.5, 0.5),
                      origin="upper", interpolation="nearest", **style)
    ax.set(title=title, xlabel="Crop column (1-based)", ylabel="Crop row (1-based)")
    return image


def mark_sections(ax, cells, order, channels):
    if channels is not None:
        rows, cols = np.nonzero(channels)
        ax.scatter(cols + 1, rows + 1, marker=".", s=5, color="#263238", alpha=0.55)
    for label, index in enumerate(order, 1):
        row, col = cells[index]
        ax.annotate(str(label), (col + 1, row + 1), ha="center", va="center", fontsize=7,
                    color="white", bbox=dict(boxstyle="circle,pad=0.22", fc="#263238",
                                             ec="white", lw=0.7))


def draw_boxes(ax, overrides):
    for box in overrides:
        top, bottom = box["rows"]
        left, right = box["columns"]
        ax.add_patch(Rectangle((left - 0.5, top - 0.5), right - left + 1, bottom - top + 1,
                               fill=False, edgecolor="#17212b", linewidth=1.5, linestyle="--"))


def section_checkpoint(folder, domain, sections, order, hazard_path, coverage):
    fig, (map_ax, key_ax) = new_figure(domain, panels=2)
    with rasterio.open(hazard_path) as hazard:
        ratio = min(1.0, 1400 / max(hazard.width, hazard.height))
        shape = (max(1, round(hazard.height * ratio)), max(1, round(hazard.width * ratio)))
        depth = hazard.read(1, out_shape=shape, masked=True)
        west, south, east, north = hazard.bounds
    wet = (np.isfinite(depth) & (depth > 0)).filled(False)
    map_ax.imshow(wet, extent=(west, east, south, north),
                  cmap=ListedColormap(["#f1f3f5", "#3c83ad"]), interpolation="nearest")
    map_ax.add_patch(Rectangle((west, south), east - west, north - south,
                               fill=False, edgecolor="#17212b", linewidth=1.2))
    for label, index in enumerate(order, 1):
        section = sections[index]
        x, y = section["registry_x"], section["registry_y"]
        cx, cy = section["channel_x"], section["channel_y"]
        map_ax.plot([x, cx], [y, cy], color="#343a40", lw=1, zorder=2)
        map_ax.scatter(cx, cy, marker="x", color="#101820", s=28, zorder=3)
        map_ax.annotate(str(label), (x, y), xytext=(3, 5), textcoords="offset points", color="white",
                        fontsize=8, bbox=dict(boxstyle="circle,pad=0.2", fc="#263238", ec="white", lw=0.7))
    map_ax.set(title="Flood-PROOFS sections inside the hydraulic bounding box",
               xlabel="Easting (m)", ylabel="Northing (m)")
    map_ax.ticklabel_format(style="plain", useOffset=False)
    key_ax.axis("off")
    key_ax.set_title("Registry sections and hydraulic coverage")
    _, wet_counts = coverage
    rows = [[label, sections[index]["description"], f"{wet_counts[label]:,}"]
            for label, index in enumerate(order, 1)]
    table = key_ax.table(cellText=rows, colLabels=["ID", "Section", "Wet pixels"], loc="center",
                         colWidths=[0.1, 0.62, 0.21], cellLoc="left")
    table.auto_set_font_size(False)
    table.set_fontsize(9)
    table.scale(1, 1.55)
    key_ax.text(0.5, 0.07, f"Wet pixels outside all sections: {wet_counts[0]:,}",
                ha="center", transform=key_ax.transAxes)
    fig.savefig(folder / f"{domain}_check_sections.png", dpi=150)


def hand_checkpoint(folder, domain, results):
    hand, dem_transform, added, affine, _, summary = results
    fig, (left, right) = new_figure(domain, panels=2)
    west, south, east, north = array_bounds(*hand.shape, dem_transform)
    image = left.imshow(hand, extent=(west, east, south, north), vmin=0,
                        vmax=max(summary["max_height_m"], 1), cmap="viridis")
    left.set_title(f"Height above connected drainage (threshold {summary['max_height_m']:g} m)")
    fig.colorbar(image, ax=left, shrink=0.75, label="Height above drainage (m)", extend="max")
    west, south, east, north = array_bounds(*added.shape, affine)
    right.imshow(added, extent=(west, east, south, north), interpolation="nearest", vmin=0, vmax=1,
                 cmap=ListedColormap(["#f1f3f5", "#197049"]))
    right.set_title(f"Added to {summary['section']} ({summary['added_wet_pixels']:,} wet pixels)")
    for ax in (left, right):
        ax.set(xlabel="Easting (m)", ylabel="Northing (m)")
        ax.ticklabel_format(style="plain", useOffset=False)
    fig.savefig(folder / f"{domain}_check_outlet_hand.png", dpi=150)


def write_checkpoints(folder, domain, area, labels, before, expanded, cells, order,
                      overrides, channels, hazard_path, units):
    crop_path, delineation_path, outlet_path, hydraulic_path = (
        folder / name for name in checkpoint_names(domain, hazard_path is None)
    )
    background = "#f1f3f5"
    colors = ListedColormap([background, *(colormaps["tab20"].colors[i % 20]
                                           for i in range(len(order)))])
    label_style = dict(cmap=colors, norm=BoundaryNorm(np.arange(len(order) + 2) - 0.5, colors.N))
    ticks = list(range(len(order) + 1)) if len(order) <= 15 else None

    fig, (ax,) = new_figure(domain)
    positive = np.ma.masked_invalid(np.ma.masked_less_equal(area, 0))
    image = source_image(ax, positive, "Cropped drainage area and control sections",
                         cmap="Blues", norm=LogNorm() if positive.count() else None)
    mark_sections(ax, cells, order, channels)
    fig.colorbar(image, ax=ax, shrink=0.75,
                 label="Upstream drainage area (cells)" if units == "cells" else "Drainage area (km²)")
    fig.savefig(crop_path, dpi=150)

    fig, (ax,) = new_figure(domain)
    image = source_image(ax, labels, "Upstream delineation", **label_style)
    mark_sections(ax, cells, order, channels)
    fig.colorbar(image, ax=ax, shrink=0.75, ticks=ticks, label="Section ID (0 = unassigned)")
    fig.savefig(delineation_path, dpi=150)

    fig, (left, right) = new_figure(domain, panels=2)
    source_image(left, before, "After edge expansion", **label_style)
    title = "After outlet box overrides" if overrides else "Final competence labels"
    image = source_image(right, expanded, title, **label_style)
    for ax in (left, right):
        draw_boxes(ax, overrides)
        mark_sections(ax, cells, order, None)
    if overrides:
        rows, cols = np.nonzero(before != expanded)
        right.scatter(cols + 1, rows + 1, marker=".", s=6, color="#202020",
                      label=f"Relabelled cells ({len(rows):,})")
        right.legend(loc="best", framealpha=0.95)
    fig.colorbar(image, ax=[left, right], shrink=0.75, ticks=ticks,
                 label="Section ID (0 = unassigned)")
    fig.savefig(outlet_path, dpi=150)

    with rasterio.open(folder / f"prova_area{domain}.tif") as zones:
        factor = min(1.0, 1200 / max(zones.width, zones.height))
        shape = (max(1, round(zones.height * factor)), max(1, round(zones.width * factor)))
        sample = zones.read(1, out_shape=shape)
        west, south, east, north = zones.bounds
        extent = (west, east, south, north)

    if hazard_path is None:
        fig, (ax,) = new_figure(domain)
        image = ax.imshow(sample, extent=extent, interpolation="nearest", **label_style)
        ax.set(title="Competence areas on the projected source grid",
               xlabel="Easting (m)", ylabel="Northing (m)")
        ax.ticklabel_format(style="plain", useOffset=False)
        fig.colorbar(image, ax=ax, shrink=0.75, ticks=ticks, label="Section ID (0 = unassigned)")
        fig.savefig(hydraulic_path, dpi=150)
        return

    with rasterio.open(hazard_path) as hazard:
        depth = hazard.read(1, out_shape=shape, masked=True)
        wet = (np.isfinite(depth) & (depth > 0)).filled(False)
    fig, (left, right) = new_figure(domain, panels=2)
    image = left.imshow(sample, extent=extent, interpolation="nearest", **label_style)
    left.set_title("Competence areas on the hydraulic grid")
    fig.colorbar(image, ax=left, shrink=0.75, ticks=ticks, label="Section ID (0 = unassigned)")
    coverage = np.where(wet, np.where(sample > 0, 1, 2), 0)
    coverage_colors = (background, "#2569a6", "#ce5a14")
    right.imshow(coverage, extent=extent, interpolation="nearest",
                 cmap=ListedColormap(coverage_colors), vmin=0, vmax=2)
    right.set_title("Wet cells in the reference hazard raster")
    right.legend(handles=[Patch(color=color, label=label) for color, label in zip(
        coverage_colors[1:], ("Assigned to a section", "Outside all sections"))], loc="best")
    for ax in (left, right):
        ax.set(xlabel="Easting (m)", ylabel="Northing (m)")
        ax.ticklabel_format(style="plain", useOffset=False)
    fig.savefig(hydraulic_path, dpi=150)
