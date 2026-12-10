"""Sphinx configuration for the ampliconflow manual."""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parents[1] / "src"))

project = "ampliconflow"
author = "Heather MacGregor"
copyright = "2026, Heather MacGregor"

try:
    from ampliconflow import __version__ as release
except Exception:  # the package may not be importable in a docs-only environment
    release = "unknown"

extensions = [
    "myst_parser",
    "sphinx.ext.autodoc",
    "sphinx.ext.napoleon",
    "sphinx.ext.viewcode",
    "sphinx.ext.intersphinx",
    "sphinx.ext.mathjax",
    "sphinx_click",
    "sphinx_design",
]

myst_enable_extensions = ["colon_fence", "deflist", "dollarmath", "amsmath"]
source_suffix = {".md": "markdown", ".rst": "restructuredtext"}
master_doc = "index"
exclude_patterns = ["_build"]

autodoc_typehints = "description"
autodoc_member_order = "bysource"
math_number_all = False
# Sphinx renders display math as \[...\] and inline math as \(...\). A config that lists
# only $$ for display leaves every display block untouched, which is exactly what happened:
# inline symbols rendered and the numbered equation stayed as raw LaTeX.
mathjax3_config = {
    "tex": {
        "inlineMath": [["$", "$"], ["\\(", "\\)"]],
        "displayMath": [["$$", "$$"], ["\\[", "\\]"]],
    }
}
napoleon_google_docstring = True
napoleon_numpy_docstring = False

# Pin the MathJax build. Sphinx 8+ defaults to v4, whose CDN asset is served with a
# cross-origin policy that blocks a font file; v3 is the version every Sphinx manual in the
# wild is tested against and it loads the same configuration.
mathjax_path = "https://cdn.jsdelivr.net/npm/mathjax@3/es5/tex-mml-chtml.js"

html_static_path = ["_static"]
html_css_files = ["custom.css"]
html_theme = "pydata_sphinx_theme"
html_title = "ampliconflow"
html_short_title = "ampliconflow"

# The navbar keeps the first four entries as links and puts the rest in a More dropdown,
# the way the scikit-learn manual is organised.
html_theme_options = {
    "logo": {"text": "ampliconflow"},
    "github_url": "https://github.com/heathermacgregor/ampliconflow",
    "header_links_before_dropdown": 4,
    "navigation_depth": 3,
    "show_toc_level": 3,
    "show_prev_next": True,
    "use_edit_page_button": False,
    "footer_start": ["copyright"],
    "footer_end": ["sphinx-version", "theme-version"],
}

intersphinx_mapping = {"python": ("https://docs.python.org/3", None)}

# Let Sphinx own the MathJax configuration. With MyST managing it, MyST marks
# container sections mathjax_ignore and MathJax skips the whole page.
myst_update_mathjax = False
