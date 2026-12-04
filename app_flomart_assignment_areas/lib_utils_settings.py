"""Read Assignment Areas settings and resolve the configured file templates."""

import json
import logging
from pathlib import Path

LOG = logging.getLogger(__name__)


def enabled(settings):
    value = settings.get("enabled", False)
    if not isinstance(value, bool):
        raise ValueError("enabled settings must be boolean")
    return value


def read_settings(path):
    data = json.loads(path.read_text(encoding="utf-8"))
    domain = data["domain"]

    def resolve(value):
        if isinstance(value, dict):
            folder = value["file_directory"].format(domain=domain)
            name = value["file_layer"].format(domain=domain)
            value = Path(folder) / name
        return (path.parent / Path(value).expanduser()).resolve()

    if "parameters" not in data:
        return data, resolve

    params, outlets, source, destination = (data[key] for key in ("parameters", "outlet", "source", "destination"))
    inputs = source["sections"]
    registry = inputs.get("registry_points", {})
    manual = inputs.get("user_points", {}).get("database_by_info", {})
    automatic = inputs.get("user_points", {}).get("database_by_areas", {})
    area_output = destination["assignment_areas"]
    config = {
        "domain": domain, "epsg": params["epsg"]["destination"], "source_epsg": params["epsg"].get("source"),
        "grid": data["geo"], "area_units": params["area_units"], "output_dir": area_output["file_directory"],
        "output_tags": area_output.get("tags", {}), "output_template": area_output.get("file_layer", "{domain}_{tag}.{extension}"),
        "sections": [value for key, value in manual.items() if key.startswith("point:")] if enabled(manual) else [],
        "section_row_origin": manual.get("origin", "north"),
        "area_overrides": [],
    }
    for key in ("bounds", "regrid_method", "geometry_only", "projected_bounds", "expanded_shape"):
        if key in params:
            config[key] = params[key]

    hazard = source.get("hazard", {})
    if "hazard_time_reference" in hazard:
        config["hazard_reference"] = hazard["hazard_time_reference"]
        config["zero_output"] = resolve(hazard["hazard_time_zero"])
        config["zero_hazard_name"] = config["zero_output"].name
    settings = source.get("q_index") or {}
    if settings:
        config["qindex"] = settings
    if source.get("discharge_quantiles"):
        config["discharge_quantiles"] = source["discharge_quantiles"]

    if enabled(registry):
        config["section_registry"] = {"path": registry, "max_snap_m": registry["max_snap_m"]}
    if enabled(automatic):
        config["automatic_sections"] = automatic

    updated = destination.get("registry_points", {})
    if enabled(updated):
        config["updated_registry"] = resolve(updated)
        if "section_registry" in config:
            config["updated_registry_source"] = resolve(registry)

    overrides, hand = outlets.get("area_by_overrides", {}), outlets.get("area_by_hand", {})
    use_overrides = enabled({"enabled": bool(overrides.get("areas")), **overrides})
    use_hand = enabled(hand)
    if use_overrides:
        if use_hand:
            LOG.warning("Both outlet methods are enabled. Applying overrides only.")
        config["area_overrides"] = list(overrides["areas"].values())
        LOG.info("Outlet extension: configured overrides")
    elif use_hand:
        config["outlet_hand"] = {**hand, "waterway_ids": hand["waterways"]["ids"]}
        LOG.info("Outlet extension: HAND")
    else:
        LOG.info("Outlet extension disabled. Both outlet flags are false.")
    return config, resolve
