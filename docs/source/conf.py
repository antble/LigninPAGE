"""Sphinx configuration for the LigninPAGE documentation."""

import importlib.util
import sys
from pathlib import Path

# Import the package from this checkout, so autodoc works even when Sphinx
# runs in an environment where LigninPAGE is not installed.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))


project = "LigninPAGE"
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
html_title = "LigninPAGE documentation"
