"""Download complete OpenStreetMap waterway geometries for a WGS84 extent."""

import json
import logging
import math
from urllib.parse import urlencode
from urllib.request import Request, urlopen

from .river_network import OSM_CLASSES

LOG = logging.getLogger(__name__)
ENDPOINTS = ("https://overpass-api.de/api/interpreter", "https://overpass.private.coffee/api/interpreter")

# method to create waterways query
def waterway_query(bounds, timeout):
    west, south, east, north = bounds
    if not (-180 <= west < east <= 180 and -90 <= south < north <= 90):
        raise ValueError(f"Invalid WGS84 bounding box for a single Overpass query: {bounds}")
    scale = 10**8
    south, west = (math.floor(value * scale) / scale for value in (south, west))
    north, east = (math.ceil(value * scale) / scale for value in (north, east))
    box = ",".join(f"{coordinate:.8f}" for coordinate in (south, west, north, east))
    classes = "|".join(OSM_CLASSES)
    return f'[out:json][timeout:{timeout}];way["waterway"~"^({classes})$"]["area"!="yes"]({box});out geom;'

# method to fetch waterways
def fetch_waterways(query, endpoints=ENDPOINTS, timeout=35):
    errors = []
    for endpoint in endpoints:
        LOG.info(" ::: Requesting OpenStreetMap waterways from %s", endpoint)
        params = urlencode({"data": query})
        request = Request(f"{endpoint}?{params}",
                          headers={"User-Agent": "FloMart hazard waterways", "Accept": "application/json"})
        try:
            with urlopen(request, timeout=timeout + 10) as response:
                data = json.load(response)
            if not isinstance(data, dict):
                raise ValueError("Invalid Overpass JSON response")
            if data.get("remark"):
                raise ValueError(data["remark"])
            if not isinstance(data.get("elements"), list) or not data["elements"]:
                raise ValueError("No river or stream ways returned")
            return data, endpoint
        except (OSError, ValueError) as error:
            LOG.warning(" ===> OpenStreetMap request failed at %s: %s", endpoint, error)
            errors.append(f"{endpoint}: {error}")
    raise ValueError("Unable to download OpenStreetMap waterways. " + "; ".join(errors))
