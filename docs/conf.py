"""Sphinx configuration for the FloMart user guide."""

project = "FloMart"
author = "CIMA Hydrology and Hydraulics"
version = "0.1.0"
release = version
language = "en"
root_doc = "index"
nitpicky = True
exclude_patterns = ["_build"]
html_theme = "alabaster"
html_title = f"{project} {release}"
