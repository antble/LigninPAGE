"""Sphinx configuration for the reinvent-lignin documentation."""

import importlib.util


project = "reinvent-lignin"
copyright = "2026"
release = "4.7.15"

extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.autosummary",
    "sphinx.ext.napoleon",
]

have_rtd_theme = importlib.util.find_spec("sphinx_rtd_theme") is not None
if have_rtd_theme:
    extensions.append("sphinx_rtd_theme")

autosummary_generate = True
autodoc_typehints = "description"
autodoc_member_order = "bysource"
napoleon_google_docstring = True
napoleon_numpy_docstring = True

templates_path = ["_templates"]
exclude_patterns = ["_build", "Thumbs.db", ".DS_Store"]

html_theme = "sphinx_rtd_theme" if have_rtd_theme else "alabaster"
html_static_path = ["_static"]
html_title = "reinvent-lignin documentation"
