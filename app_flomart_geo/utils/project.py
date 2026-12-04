"""Shared configuration and prepared mask metadata for both workflow stages."""

import json
import math
import os
from pathlib import Path

import numpy as np
from rasterio.transform import array_bounds

PREPARED_MASK_VERSION = 4

def positive(value, name):
    if type(value) not in (int, float) or not math.isfinite(value) or value <= 0:
        raise ValueError(f"{name} must be a positive number")
    return value


def gap_keys(order):
    return [f"{down}_{up}" for down, up in zip(order, order[1:])]


# method to search domain fields
def domain_fields(config):
    domain = config.get("domain")
    if "domain" not in config:
        return {}
    if (not isinstance(domain, str) or not domain
            or any(not (char.isascii() and (char.isalnum() or char in "_-")) for char in domain)):
        raise ValueError("domain must contain only ASCII letters, digits, underscores or hyphens")
    return {"domain": domain, "domain_lower": domain.lower()}

# method to define relative path
def relative_path(config_path, template, fields):
    return (config_path.resolve().parent / Path(template.format(**fields)).expanduser()).resolve()


def river_settings(config_path, config):
    settings = config["waterways"]
    fields = domain_fields(config)
    directory = relative_path(config_path, settings["file_directory"], fields)
    name = settings.get("name", config.get("domain"))
    return (directory / settings["file_layers"].format(**fields)).resolve(), name.format(**fields) if name else None


def configured_orders(config):
    times = config["times"]
    # Older projects defined an order separately for each return period.
    if isinstance(times, dict):
        return {time: settings["order"] for time, settings in times.items()}
    if (not isinstance(times, list) or not times
            or any(type(time) is not int or time < 0 for time in times)
            or len(set(times)) != len(times)):
        raise ValueError("times must be a list of distinct nonnegative integers")
    return dict.fromkeys(map(str, times), config["order"])


def read_cases(config_path, config, selected_times):
    fields = domain_fields(config)
    orders = configured_orders(config)
    selection = list(map(str, selected_times)) if selected_times else list(orders)
    if len(set(selection)) != len(selection) or any(time not in orders for time in selection):
        raise ValueError("Select distinct times listed in the JSON file")
    keys = set()
    for time, identifiers in orders.items():
        if not isinstance(identifiers, list):
            raise ValueError(f"Time {time}: order must be a list of layer IDs")
        order = [str(identifier) for identifier in identifiers]
        if not order or len(order) > np.iinfo(np.uint16).max or len(set(order)) != len(order):
            raise ValueError(f"Time {time}: order must contain distinct layer IDs")
        orders[time] = order
        keys.update(gap_keys(order))
    if unmatched := sorted(set(config.get("gaps", {})) - keys):
        raise ValueError(f"Gap keys must match adjacent downstream_upstream layers: {', '.join(unmatched)}")
    input_dir = relative_path(config_path, config["input_directory"], fields)
    cases = []
    for time in selection:
        order = orders[time]
        paths = [(input_dir / config["layers"][identifier].format(T=time, **fields)).resolve()
                 for identifier in order]
        if len(set(paths)) != len(paths):
            raise ValueError(f"Time {time}: the layer paths must be distinct")
        cases.append((time, order, paths))
    return cases


def read_project(config_path, selected_times):
    config = json.loads(config_path.read_text(encoding="utf-8"))
    if "source" not in config:
        config = convert_combined_project(config)
    return config, project_cases(config_path, config, selected_times)


def project_cases(config_path, config, selected_times):
    source = config["source"]
    return read_cases(config_path, {
        **config, "input_directory": source["file_directory"], "layers": source["file_layers"],
        "order": source.get("order"), "times": source["times"],
    }, selected_times)


def convert_combined_project(config):
    """Translate the legacy combined prepare and merge JSON at the read boundary."""
    output = config["output"]
    network = config["river_network"]
    source = Path(network["file"])
    gaps = config.get("gaps", {})
    converted_gaps = {}
    for key, entry in gaps.items():
        converted = entry.copy()
        banks_from = converted.pop("banks_from", None)
        if entry.get("fill") and banks_from is not None:
            inherited = {name: value for name, value in gaps[banks_from].items() if name.endswith("_bank_m")}
            converted = inherited | converted
        if converted.get("reference") == "river_network_by_osm":
            converted["reference"] = "waterways_by_osm"
        converted_gaps[key] = converted
    prefix, _, _ = output["river_network"].partition("_Q{T}")
    templates = {
        "fill_zones": output.get("fill_zones", f"{prefix}_Q{{T}}_fill_zones.tif"),
        "river_network_map": output["river_network"],
        "river_network_manifest": output["network_manifest"],
        "references": output["references"],
    }
    return {
        **config,
        "source": {"file_directory": config["input_directory"], "file_layers": config["layers"],
                   "order": config.get("order"), "times": config["times"]},
        "waterways": {"file_directory": str(source.parent), "file_layers": source.name, "name": network.get("name")},
        "destination": {key: {"file_directory": output["directory"], "file_layers": template}
                        for key, template in templates.items()},
        "parameters": {**config.get("preparation", {}), "resolution_m": output["resolution_m"]},
        "gaps": converted_gaps,
    }


def require_source_files(cases):
    missing = []
    for time, _, paths in cases:
        absent = [str(path) for path in paths if not path.is_file()]
        if absent:
            missing.append(f"Q{time}: {', '.join(absent)}")
    if missing:
        raise FileNotFoundError("Missing source rasters:\n" + "\n".join(missing))


def source_inputs(paths):
    inputs = []
    for path in paths:
        info = path.stat()
        inputs.append([str(path), info.st_size, info.st_mtime_ns])
    return inputs


def output_path(directory, template, suffixes, **fields):
    path = directory / template.format(**fields)
    if path.suffix.lower() not in suffixes or path.parent != directory or path.is_symlink():
        raise ValueError(f"Invalid output filename: {path}")
    return path


def prepared_paths(config_path, config, time):
    destination = config["destination"]
    fields = dict(domain_fields(config), T=time)
    paths = []
    for key, suffixes in (("river_network_map", (".tif", ".tiff")),
                          ("river_network_manifest", (".json",)),
                          ("fill_zones", (".tif", ".tiff")),
                          ("references", (".geojson",))):
        settings = destination[key]
        directory = relative_path(config_path, settings["file_directory"], fields)
        paths.append(output_path(directory, settings["file_layers"], suffixes, **fields))
    return tuple(paths)


def serial_grid(grid):
    return {**grid, "crs": grid["crs"].to_string(), "transform": list(grid["transform"])}


def load_prepared_mask(mask, data, grid, input_bbox, name, time, signature=None):
    bbox = list(array_bounds(grid["height"], grid["width"], grid["transform"]))
    if (data["version"] not in (2, 3, PREPARED_MASK_VERSION)
            or data["time"] != time or data["grid"] != serial_grid(grid)
            or data["input_bbox"] != list(input_bbox) or data["bbox"] != bbox or data["river_name"] != name
            or (signature is not None and data["geometry_signature"] != signature)):
        raise ValueError(f"The prepared Q{time} masks do not match the layers or gap geometry. Run prepare again.")
    if (any(getattr(mask, field) != value for field, value in grid.items())
            or mask.tags().get("PREPARATION_ID") != data["preparation_id"]):
        raise ValueError(f"The Q{time} mask does not match its manifest. Run prepare again.")
    return data


def publish(stage, target, overwrite):
    if overwrite:
        stage.replace(target)
        if target.suffix.lower() in (".tif", ".tiff"):
            target.with_suffix(target.suffix + ".aux.xml").unlink(missing_ok=True)
    else:
        os.link(stage, target)
