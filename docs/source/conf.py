# Configuration file for the Sphinx documentation builder.
#
# For the full list of options see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

import os
import re
import shutil
import sys

DOCS_DIRECTORY = os.path.dirname(os.path.abspath(__file__))
REPO_DIRECTORY = os.path.abspath(os.path.join(DOCS_DIRECTORY, '..', '..'))

# -- Project information -----------------------------------------------------

project = 'pss-export'
copyright = '2024-2026 National Institute of Biology, Slovenia'
author = 'Carissa Bleker'

# The version, from pyproject.toml (the installed package's metadata can be older, e.g. an editable install)
with open(os.path.join(REPO_DIRECTORY, 'pyproject.toml')) as f:
    release = re.search(r'^version\s*=\s*"([^"]+)"', f.read(), re.MULTILINE).group(1)


# -- General configuration ---------------------------------------------------

# _ext/pss_docs.py: directives that write parts of the docs from the code (the format registry, the
# columns, the interaction rules, docstrings). They import pss_export, so it must be installed.
sys.path.insert(0, os.path.join(DOCS_DIRECTORY, '_ext'))

extensions = [
    'autoapi.extension',
    'sphinx.ext.napoleon',
    'sphinx.ext.autosummary',
    'sphinx_rtd_theme',
    'sphinx.ext.todo',
    'sphinx.ext.intersphinx',
    'sphinx.ext.extlinks',
    'sphinx_click',
    'pss_docs',
]

# Autoapi settings
# AutoAPI parses the source without importing it (the optional dependencies aren't needed).
autoapi_dirs = ['../../pss_export']
# external/ is no package (not part of pss-export's API)
autoapi_ignore = ['*/external/*']
autoapi_options = [
    'members', 'undoc-members', 'show-inheritance',
    'show-module-summary', 'special-members',
]

# Napoleon settings
napoleon_google_docstring = False
napoleon_numpy_docstring = True

# Intersphinx settings
intersphinx_mapping = {
    'python': ('https://docs.python.org/3', None),
    'networkx': ('https://networkx.org/documentation/stable/', None),
}

# :source:`path` links to a file of the repository
extlinks = {
    'source': ('https://github.com/NIB-SI/skm-pss-export/blob/main/%s', '%s'),
}

# ----------------------------------------------------------------------------

# List of patterns, relative to source directory, that match files and
# directories to ignore when looking for source files.
exclude_patterns = []


# -- Options for HTML output -------------------------------------------------

html_theme = 'sphinx_rtd_theme'

html_theme_options = {
    'style_nav_header_background': '#009739',
}

html_logo = '../figures/logo.png'
html_favicon = '../figures/icon.ico'

html_static_path = ['_static']
html_css_files = ['custom.css']


# -- The projection document --------------------------------------------------

# docs/projections/index.html (made by docs/projection_figures.py, which needs the
# database) is copied as it is to projections/ in the built site: it is never
# regenerated here. (html_extra_path would copy the folder's contents to the root.)
PROJECTIONS = os.path.join(DOCS_DIRECTORY, '..', 'projections')


def copy_projections(app, exception):
    if exception is None and app.builder.format == 'html':
        target = os.path.join(app.outdir, 'projections')
        shutil.rmtree(target, ignore_errors=True)
        shutil.copytree(PROJECTIONS, target, ignore=shutil.ignore_patterns('.gitignore', '*.svg', '*.png'))


def setup(app):
    app.connect('build-finished', copy_projections)
