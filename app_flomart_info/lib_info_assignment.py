"""Build FloMart hydraulic metadata from selected Assignment Areas sections."""

import csv
import json
import math
import os
from pathlib import Path
from tempfile import TemporaryDirectory

import rasterio


# Continuum keypad codes and downstream offsets (row, column).
DOWNSTREAM = {
    1: (1, -1), 2: (1, 0), 3: (1, 1),
    4: (0, -1), 6: (0, 1),
    7: (-1, -1), 8: (-1, 0), 9: (-1, 1),
}


def next_section(cell, pointers, name_by_cell):
    height, width = pointers.shape
    visited = set()
    while 0 <= cell[0] < height and 0 <= cell[1] < width:
        if cell in visited:
            raise ValueError(f'Cycle in Continuum pointers at grid cell {cell}')
        visited.add(cell)
        offset = DOWNSTREAM.get(pointers[cell])
        if offset is None:
            return None
        cell = (cell[0] + offset[0], cell[1] + offset[1])
        if cell in name_by_cell:
            if cell in visited:
                raise ValueError(f'Cycle in Continuum pointers at grid cell {cell}')
            return name_by_cell[cell]
    return None


def write_hydraulic_info(settings, base_directory, overwrite=False):
    """Write the hydraulic JSON read by app_flomart_main."""
    source = settings['source']
    destination = (base_directory / settings['destination']['hydraulic_info']).resolve()
    with (base_directory / source['sections']).open(encoding='utf-8', newline='') as stream:
        rows = sorted(csv.DictReader(stream), key=lambda row: int(row['label']))
    with rasterio.open(base_directory / source['pointers']) as grid:
        pointers = grid.read(1, masked=True).astype(float).filled(math.nan)

    if not rows:
        raise ValueError('The selected-section CSV is empty')

    observed = settings.get('observed_sections', {})
    sections = {}
    name_by_cell = {}
    cells_by_name = {}
    labels = set()
    for row in rows:
        label = int(row['label'])
        name = row['description'].strip()
        cell = (int(row['row']), int(row['column']))
        drainage_area = float(row['drainage_area_km2'])
        if label < 1 or label in labels or not name or name in sections or cell in name_by_cell:
            raise ValueError(f'Invalid or duplicate section label, description or grid cell for {name!r}')
        if not (0 <= cell[0] < pointers.shape[0] and 0 <= cell[1] < pointers.shape[1]):
            raise ValueError(f'Section {name!r} has grid cell {cell} outside the pointer grid')
        if not math.isfinite(drainage_area) or drainage_area <= 0:
            raise ValueError(f'Section {name!r} must have a positive drainage area')
        sections[name] = {
            'id_area': label,
            'name_point_outlet': name,
            'name_point_upstream': None,
            'name_point_downstream': None,
            'name_point_obs': observed.get(name),
            'description': name,
            'alias': None,
            'drainage_area': drainage_area,
        }
        name_by_cell[cell] = name
        cells_by_name[name] = cell
        labels.add(label)

    if unknown := observed.keys() - sections.keys():
        raise ValueError(f'Unknown section names in observed_sections: {sorted(unknown)}')

    for name, cell in cells_by_name.items():
        downstream = next_section(cell, pointers, name_by_cell)
        if downstream is not None:
            sections[name]['name_point_downstream'] = [downstream]
            upstream = sections[downstream]['name_point_upstream'] or []
            sections[downstream]['name_point_upstream'] = [*upstream, name]

    for name in sections:
        downstream = sections[name]['name_point_downstream']
        visited = {name}
        while downstream:
            next_name = downstream[0]
            if next_name in visited:
                raise ValueError(f'Cycle in section links at {next_name!r}')
            visited.add(next_name)
            downstream = sections[next_name]['name_point_downstream']

    result = {
        'domain_name': settings['domain'],
        'domain_sections': {f'section_{item["id_area"]}': item for item in sections.values()},
    }
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=destination.parent) as temp_directory:
        staged = Path(temp_directory) / destination.name
        staged.write_text(json.dumps(result, indent=2) + '\n', encoding='utf-8')
        if overwrite:
            staged.replace(destination)
        else:
            os.link(staged, destination)
    return destination, len(sections)
