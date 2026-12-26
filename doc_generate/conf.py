import os
import sys
import subprocess
import glob

from typing import List

# pylint: disable=all

def multi_glob(*glob_patterns: str) -> List[str]:
    """Expand the glob_patterns to a list of matching files/directories.

    :return: A list of matching files/directories.
    :rtype: List[str]
    """
    result = []
    for p in glob_patterns:
        for path in glob.glob(p):
            result.append(path)
    return result

sys.path.append(os.path.abspath("."))

# -- Project information -----------------------------------------------------
project             = "Clothoids"
author              = "Enrico Bertolazzi"
html_show_copyright = False

# The version info for the project you're documenting, acts as replacement for
# |version| and |release|, also used in various other places throughout the
# built documents.
try:
  version = subprocess.check_output(["git", "describe", "--abbrev=0"], stderr=subprocess.DEVNULL).decode("utf-8").strip()
except (subprocess.CalledProcessError, OSError):
  version = "unknown"  # no git checkout or no tag (e.g. source tarball)
release = "3.0"

# -- General configuration ---------------------------------------------------
needs_sphinx   = "7.0"
source_suffix = {
    '.rst': 'restructuredtext',
    '.md':  'markdown',
    '.txt': 'markdown',
}
master_doc     = "index"
language       = "en"

# List of patterns, relative to source directory, that match files and
# directories to ignore when looking for source files.
# This pattern also affects html_static_path and html_extra_path .
exclude_patterns = multi_glob(
  ".*",
  "_*",
  "build",
  "README-DOC.md",
  "tutorial.md",  # Doxygen mainpage, published as doxygen/html/index
  "matlab_mainpage.md",  # Doxygen mainpage, published as doxygen2/html/index
  "doxygen-doc-env.yml"
)

# -- Options for HTML output -------------------------------------------------
# pydata-sphinx-theme: top navigation bar, light/dark switch, search,
# right-hand "on this page". doxysphinx scopes the Doxygen stylesheets under
# `.doxygen-content`, so they do not clash with the theme; the Doxygen dark
# palette is bound to the theme switch in _static/doxygen-dark.css.
html_theme       = "pydata_sphinx_theme"
html_title       = "Clothoids"
html_logo        = "../logo.png"
html_static_path = ["_static/"]
html_css_files   = ["custom.css", "doxygen-dark.css"]
html_last_updated_fmt = None

html_theme_options = {
  "logo": {
    "text": "Clothoids",
    "alt_text": "Clothoids - home",
  },
  "github_url": "https://github.com/ebertolazzi/Clothoids",
  "icon_links": [
    {
      "name": "Releases (MATLAB toolbox)",
      "url": "https://github.com/ebertolazzi/Clothoids/releases",
      "icon": "fa-solid fa-box-open",
    },
  ],
  "navbar_align": "left",
  "navbar_end": ["theme-switcher", "navbar-icon-links"],
  "header_links_before_dropdown": 6,
  "show_nav_level": 1,
  "navigation_depth": 3,
  "show_toc_level": 2,
  "secondary_sidebar_items": ["page-toc"],
  "footer_start": ["copyright"],
  "footer_center": [],
  "footer_end": ["sphinx-version"],
  "show_prev_next": False,
  "back_to_top_button": True,
  "pygments_light_style": "tango",
  "pygments_dark_style": "monokai",
}

# the landing page has no left sidebar (the cards are the navigation)
html_sidebars = {
  "index": [],
}

html_context = {
  "default_mode": "auto",  # follow the OS preference, switchable from the navbar
}

# -- Sphinx extensions -------------------------------------------------------
extensions = [
    "sphinx.ext.mathjax",
    "sphinx.ext.graphviz",
    "sphinx.ext.todo",
    "sphinx_copybutton",
    "myst_parser",
    "sphinx_design",
]

# copy only the code, not the prompts
copybutton_prompt_text      = r"\$ |>>> |\.\.\. "
copybutton_prompt_is_regexp = True

# Myst
myst_enable_extensions = [
    "amsmath",
    "attrs_inline",
    "colon_fence",
    "deflist",
    "dollarmath",
    "fieldlist",
    "html_admonition",
    "html_image",
    "smartquotes",
    "strikethrough",
    "tasklist",
]
myst_heading_anchors = 4
