"""Sphinx configuration for the FloMart user guide."""

project = "FloMart"
author = "CIMA Hydrology and Hydraulics"
version = "0.5.1"
release = version
language = "en"
root_doc = "index"
nitpicky = True
exclude_patterns = ["_build"]
html_theme = "sphinx_rtd_theme"
html_theme_options = {
    "collapse_navigation": False,
    "navigation_depth": 4,
    "sticky_navigation": True,
}
html_static_path = ["_static"]
html_css_files = ["flomart.css"]
html_logo = "logo/cima-logo-white.png"
html_title = f"{project} {release}"
