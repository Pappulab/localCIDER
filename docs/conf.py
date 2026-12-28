"""Sphinx configuration for the localCIDER documentation."""

import sys
from pathlib import Path

from packaging.version import Version

import localcider

# so Sphinx can find the extensions which are part of these docs
sys.path.insert(0, str(Path(__file__).parent / "_ext"))

project = "localCIDER"
author = "Alex Holehouse and the localCIDER development team"
copyright = "2014 - 2027, the localCIDER development team"
release = localcider.localCIDER_version
# the last release, without the commit details added between releases (0.2.0, not 0.2.0.post1+g1234abc)
version = Version(release).base_version

extensions = [
    "localcider_docstrings",
    "matplotlib.sphinxext.plot_directive",
    "myst_parser",
    "sphinx.ext.autodoc",
    "sphinx.ext.napoleon",
]

# webpage.md is the text of the old single-page website
exclude_patterns = ["_build", "webpage.md"]

# warn about links to functions which don't exist
nitpicky = True

# list functions in the order they're found in the code, where they're grouped by topic
autodoc_member_order = "bysource"

# keep quotes as they are, so code in docstrings can be copied
smartquotes = False

# add links to section headings, so pages can link to them
myst_heading_anchors = 3

# allow lists of terms and their definitions
myst_enable_extensions = ["deflist"]

# figures are drawn by localCIDER each time the docs are built
plot_formats = [("png", 150)]
plot_html_show_formats = False
plot_html_show_source_link = False
plot_include_source = True

# make sure axis labels aren't cut off
plot_rcparams = {"savefig.bbox": "tight"}
plot_apply_rcparams = True

html_theme = "sphinx_rtd_theme"
html_title = "localCIDER " + version
html_static_path = ["_static"]
html_css_files = ["custom.css"]
