import os
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, ROOT)

project = "Auralis"
author = "Auralis contributors"
copyright = "2026, Auralis contributors"

extensions = [
    "myst_nb",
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
exclude_patterns = ["_build", "*.fr.md"]

html_theme = "basic"
html_title = "Auralis"
autodoc_member_order = "bysource"
autodoc_typehints = "none"
autodoc_default_options = {"members": True, "undoc-members": False}
# the native C++ and CUDA libraries are not built on Read the Docs
os.environ.setdefault("AURALIS_GPU", "0")


def function_links(app, doctree):
    """Use short function names in the outline and keep source links working."""
    from sphinx.addnodes import desc_signature

    for signature in doctree.findall(desc_signature):
        if signature.parent.get("objtype") == "function" and signature.get("fullname"):
            name = signature["fullname"].split(".")[-1]
            signature["toc_title"] = name
            # Viewcode uses one import path for all objects in a source file.
            module = signature.get("module")
            if module in ("auralis.study", "auralis.io.roomgen"):
                signature["ids"].append(module.rsplit(".", 1)[0] + "." + name)


def setup(app):
    app.connect("doctree-read", function_links, priority=400)

    sys.path.insert(0, os.path.dirname(__file__))
    from site_theme import publish, write_article

    app.connect("html-page-context", write_article)
    app.connect("build-finished", publish)
