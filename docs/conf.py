import os
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, ROOT)

project = "Auralis"
author = "Auralis contributors"
copyright = "2026, Auralis contributors"

extensions = [
    "myst_nb",
    "sphinx_immaterial",
    "sphinx.ext.autodoc",
    "sphinx.ext.napoleon",
    "sphinx.ext.mathjax",
    "sphinx.ext.viewcode",
]
myst_enable_extensions = ["dollarmath", "colon_fence", "deflist"]
myst_heading_anchors = 3
source_suffix = {".md": "myst-nb", ".ipynb": "myst-nb", ".rst": "restructuredtext"}
# the tutorial notebooks are stored with their outputs: they need a CPU run of a few
# minutes each, which Read the Docs should not repeat
nb_execution_mode = "off"
master_doc = "index"
# the project journal is in French and stays outside the docs
exclude_patterns = ["_build", "*.fr.md", "Thumbs.db", ".DS_Store"]

html_theme = "sphinx_immaterial"
html_title = "Auralis"
html_logo = "_static/auralis.svg"
html_favicon = html_logo
html_static_path = ["_static"]
html_extra_path = ["_extra/search.html"]
html_css_files = ["auralis.css"]
html_js_files = ["sections.js"]
html_theme_options = {
    "font": False,
    "toc_title": "On this page",
    "features": ["navigation.tabs", "navigation.footer"],
    "globaltoc_collapse": False,
    "palette": [
        {
            "media": "(prefers-color-scheme: light)",
            "scheme": "default",
            "primary": "white",
            "accent": "amber",
            "toggle": {"icon": "material/weather-night", "name": "Use dark mode"},
        },
        {
            "media": "(prefers-color-scheme: dark)",
            "scheme": "slate",
            "primary": "black",
            "accent": "amber",
            "toggle": {"icon": "material/weather-sunny", "name": "Use light mode"},
        },
    ],
}

# List API groups in the sidebar. Individual methods stay searchable.
object_description_options = [
    ("py:.*", {"include_in_toc": False, "include_fields_in_toc": False}),
]

autodoc_member_order = "bysource"
autodoc_typehints = "none"
autodoc_default_options = {"members": True, "undoc-members": False}
# the native C++ and CUDA libraries are not built on Read the Docs
os.environ.setdefault("AURALIS_GPU", "0")
