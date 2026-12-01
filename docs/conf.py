# -*- coding: utf-8 -*-
#
# Configuration file for the Sphinx documentation builder.
#
# This file does only contain a selection of the most common options. For a
# full list see the documentation:
# http://www.sphinx-doc.org/en/master/config

# -- Path setup --------------------------------------------------------------

# If extensions (or modules to document with autodoc) are in another directory,
# add these directories to sys.path here. If the directory is relative to the
# documentation root, use os.path.abspath to make it absolute, like shown here.
#
import os
from os.path import relpath, dirname
import re
import sys
import warnings
from datetime import date
from docutils import nodes
from docutils.parsers.rst import Directive
import sphinx_rtd_theme

from intersphinx_registry import get_intersphinx_mapping
from numpydoc.docscrape_sphinx import SphinxDocString

try:
    # Available from Sphinx 2.0
    from sphinx.builders.dirhtml import DirectoryHTMLBuilder
    from sphinx.builders.html import StandaloneHTMLBuilder
    from sphinx.builders.singlehtml import SingleFileHTMLBuilder
except ImportError:
    from sphinx.builders.html import (
        DirectoryHTMLBuilder,
        SingleFileHTMLBuilder,
        StandaloneHTMLBuilder,
    )
# Repo root so `import gospl` (and `from gospl.tools.constants import ...`, used
# throughout the package) resolves — gospl is NOT pip-installed on Read the Docs,
# so without this every module that imports from the `gospl` package failed to
# import under autodoc and rendered as an EMPTY API page.
sys.path.insert(0, os.path.abspath(".."))
# `../gospl/` keeps the legacy top-level module paths (e.g. ``sed.hillslope``)
# used by the ``.. autoclass::`` directives in docs/api_ref/*.rst.
sys.path.insert(0, os.path.abspath("../gospl/"))

# Redefine supported_image_types for the HTML builder
html_img_types = ["image/gif", "image/svg+xml", "image/png", "image/jpeg"]
StandaloneHTMLBuilder.supported_image_types = html_img_types
DirectoryHTMLBuilder.supported_image_types = html_img_types
SingleFileHTMLBuilder.supported_image_types = html_img_types


# -- Project information -----------------------------------------------------

project = "gospl"
copyright = '%s, goSPL @ QuESt-lab' % date.today().year
author = "Tristan Salles"

# version = '%s r%s' % (pandas.__version__, svn_version())
# version = str(gospl.__version__)
# The full version, including alpha/beta/rc tags.
# release = version

# The short X.Y version
version = "2026.7.14"
# The full version, including alpha/beta/rc tags
release = version

# -- General configuration ---------------------------------------------------

# If your documentation needs a minimal Sphinx version, state it here.
#
# needs_sphinx = '1.0'

sys.path.insert(0, os.path.abspath(os.path.dirname(__file__)))

import numpydoc.docscrape as np_docscrape  # noqa: E402

# Add any Sphinx extension module names here, as strings. They can be
# extensions coming with Sphinx (named 'sphinx.ext.*') or your custom
# ones.
extensions = [
    'sphinx.ext.autodoc',
    'sphinx.ext.autosummary',
    'sphinx.ext.coverage',
    'sphinx.ext.mathjax',
    'sphinx.ext.intersphinx',
    'numpydoc',
    'sphinx_design',
    'myst_nb',
    'jupyterlite_sphinx',
    'sphinx.ext.viewcode',
    'sphinx.ext.extlinks',
]
bibtex_bibfiles = ["refs.bib"]

# nbsphinx do not use requirejs (breaks bootstrap)
nbsphinx_requirejs_path = ""

numfig = True

# Add any paths that contain templates here, relative to this directory.
templates_path = ["_templates"]

# The suffix(es) of source filenames.
# You can specify multiple suffix as a list of string:
#
# source_suffix = ['.rst', '.md']
source_suffix = {".rst": "restructuredtext", ".md": "myst-nb", ".ipynb": "myst-nb"}

# The examples gallery: built from goSPL-examples at every build
# (docs/examples/build_gallery.py; GOSPL_EXAMPLES_DIR uses a local copy).
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "examples"))
import build_gallery  # noqa: E402
build_gallery.RELEASE = release
build_gallery.build()

# The reference pages of the user guide (units and ranges of the inputs and
# outputs, the module chooser), built from docs/user_guide/reference/*.json.
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "user_guide"))
import build_reference  # noqa: E402
build_reference.build()

# Links to goSPL-examples follow the docs version (the same branch or tag as
# the gallery): :examples:`path` and :examples_raw:`path` in the pages,
# |examples_ref| in parsed-literal blocks.
examples_ref = build_gallery._branch(release)
extlinks = {
    "examples": ("https://github.com/Geodels/goSPL-examples/tree/%s/%%s" % examples_ref, "%s"),
    "examples_raw": ("https://raw.githubusercontent.com/Geodels/goSPL-examples/%s/%%s"
                     % examples_ref, "%s"),
}
extlinks["gospl"] = ("https://github.com/Geodels/gospl/tree/%s/%%s" % examples_ref, "%s")
rst_epilog = (".. |examples_ref| replace:: %s\n"
              ".. |examples_env| replace:: https://raw.githubusercontent.com/Geodels/"
              "goSPL-examples/%s/environment.yml\n" % (examples_ref, examples_ref))

# The example notebooks are shown as they were last run, never executed here.
nb_execution_mode = "off"
myst_enable_extensions = ["colon_fence", "dollarmath"]
myst_heading_anchors = 3

# The master toctree document.
master_doc = "index"

# The language for content autogenerated by Sphinx. Refer to documentation
# for a list of supported languages.
#
# This is also used if you do content translation via gettext catalogs.
# Usually you set "language" from the command line for these cases.
language = 'en'

# List of patterns, relative to source directory, that match files and
# directories to ignore when looking for source files.
# This pattern also affects html_static_path and html_extra_path.
exclude_patterns = ["_build", "Thumbs.db", ".DS_Store", "_examples_src",
                    "*.md", "dev", "examples/build_gallery.py", "user_guide/build_reference.py",
                    "examples/generated/gallery.rst"]
# the example notebooks start at H2 or skip levels: not worth a warning each
suppress_warnings = ["myst.header"]

# The name of the Pygments (syntax highlighting) style to use.
pygments_style = "sphinx"
# pygments_style = "monokai"
# pygments_style = "default"
sphinxemoji_style = "twemoji"

# If true, `todo` and `todoList` produce output, else they produce nothing.
todo_include_todos = False

# -- Options for HTML output -------------------------------------------------

# The theme to use for HTML and HTML Help pages.  See the documentation for
# a list of builtin themes.
#
# html_theme = "classic"
# html_theme = "sphinx_rtd_theme"
html_theme = "pydata_sphinx_theme"
html_logo = "_static/gospl_logo.svg"
html_favicon = "_static/favicon.ico"


html_sidebars = {
    "index": ["search-button-field"],
    "**": ["search-button-field", "sidebar-nav-bs"]
}

# html_theme_path = [sphinx_rtd_theme.get_html_theme_path()]
html_theme_options = {
    # footer: copyright and Sphinx version on the left; the QuESt-lab logo on
    # the right, above the theme version
    "footer_start": ["copyright", "sphinx-version"],
    "footer_end": ["quest-logo", "theme-version"],
    "search_bar_text": "Search goSPL docs ...",
    "header_links_before_dropdown": 7,
    # the round GitHub icon, as SciPy (github_url gives the square one)
    "icon_links": [
        {
            "name": "GitHub",
            "url": "https://github.com/Geodels/gospl",
            "icon": "fa-brands fa-github",
        },
    ],
    "logo": {
        "text": "goSPL",
    },
    "navbar_start": ["navbar-logo"],
    "navbar_end": ["version-switcher", "theme-switcher", "navbar-icon-links"],
    "navbar_persistent": ["search-button"],
    "switcher": {
        # The list of the development docs, like SciPy's devdocs: one list
        # for every version, updated without a release.
        "json_url": "https://gospl.readthedocs.io/en/dev/_static/version_switch.json",
        "version_match": version,
    },
    "show_version_warning_banner": False,
    "secondary_sidebar_items": ["page-toc"],
    # The service https://plausible.io is used to gather simple
    # and privacy-friendly analytics for the site. The dashboard can be accessed
    # at https://analytics.scientific-python.org/docs.scipy.org
    # The Scientific-Python community is hosting and managing the account.
    # "analytics": {
    #     "plausible_analytics_domain": "docs.scipy.org",
    #     "plausible_analytics_url": "https://views.scientific-python.org/js/script.js",
    # },
}

# Which entry of docs/_static/version_switch.json this build is. On Read the
# Docs the release number is the same on `dev` and on the latest release, so
# the RTD version name decides: `dev`/`latest` are the development docs, a
# feature branch its own entry, `stable` and the tags the release number.
_rtd = os.environ.get("READTHEDOCS_VERSION", "")
if _rtd in ("dev", "latest") or 'dev' in version or 'rc' in version:
    # Development and release-candidate builds both live on the `dev`
    # branch (RCs are tagged on dev).
    html_theme_options["switcher"]["version_match"] = "development"
elif _rtd.startswith("feat"):
    html_theme_options["switcher"]["version_match"] = "feature"
html_theme_options["show_version_warning_banner"] = (
    html_theme_options["switcher"]["version_match"] not in ("development", "feature"))

# The version shown on the pages (main page, title) follows the docs being
# built: the release number only for a release; the development and feature
# docs say what they are (the release number in conf.py is the last release).
_branch_name = _rtd
if not _branch_name:                            # local build: the git branch
    try:
        import subprocess
        _branch_name = subprocess.run(["git", "rev-parse", "--abbrev-ref", "HEAD"],
                                      cwd=os.path.dirname(os.path.abspath(__file__)),
                                      capture_output=True, text=True, timeout=10).stdout.strip()
    except Exception:
        _branch_name = ""
if html_theme_options["switcher"]["version_match"] == "development" or _branch_name in ("dev", "latest"):
    doc_version = "development (dev branch, after %s)" % version
elif _branch_name.startswith("feat"):
    # the branch name (Read the Docs' version name has dashes: `feat-...`)
    doc_version = "feature branch %s (based on %s)" % (examples_ref, version)
else:
    doc_version = version
rst_epilog = globals().get("rst_epilog", "") + ".. |docversion| replace:: %s\n" % doc_version

# Documentation of a branch with no conda/PyPI/Docker package (dev, a feature
# branch): the Getting started pages show how to install that branch
# (getting_started/branch_install.inc, `.. only:: branchdocs`); release docs do
# not. |gospl_env| is the branch's environment.yml (AGENTS.md > "Docs of a
# branch without packages").
_branch_docs = (html_theme_options["switcher"]["version_match"] in ("development", "feature")
                or _branch_name in ("dev", "latest") or _branch_name.startswith("feat"))
if _branch_docs:
    tags.add("branchdocs")  # noqa: F821  (Sphinx provides `tags` to conf.py)
rst_epilog += (".. |gospl_env| replace:: https://raw.githubusercontent.com/Geodels/"
               "gospl/%s/environment.yml\n" % examples_ref)

if 'versionwarning' in tags:  # noqa: F821
    # Specific to docs.scipy.org deployment.
    # See https://github.com/scipy/docs.scipy.org/blob/main/_static/versionwarning.js_t
    src = ('var script = document.createElement("script");\n'
           'script.type = "text/javascript";\n'
           'script.src = "/doc/_static/versionwarning.js";\n'
           'document.head.appendChild(script);')
    html_context = {
        'VERSIONCHECK_JS': src
    }
    html_js_files = ['versioncheck.js']

# Add any paths that contain custom static files (such as style sheets) here,
# relative to this directory. They are copied after the builtin static files,
# so a file named "default.css" will overwrite the builtin "default.css".
html_static_path = ["_static"]

html_title = f"{project} {doc_version if doc_version != version else 'v' + version} Manual"
html_static_path = ['_static']
html_last_updated_fmt = '%b %d, %Y'

# Section navigation: one branch open at a time (_static/navfold.js)
html_js_files = globals().get("html_js_files", []) + ["navfold.js"]

html_css_files = [
    "gospl.css",
    "try_examples.css",
]

html_additional_pages = {}
html_use_modindex = True
html_domain_indices = False
html_copy_source = False
html_file_suffix = '.html'

html_show_sourcelink = True

# Output file base name for HTML help builder.
htmlhelp_basename = "gospl"


# -- Options for LaTeX output ------------------------------------------------

latex_elements = {
    # The paper size ('letterpaper' or 'a4paper').
    #
    # 'papersize': 'letterpaper',
    # The font size ('10pt', '11pt' or '12pt').
    #
    # 'pointsize': '10pt',
    # Additional stuff for the LaTeX preamble.
    #
    # 'preamble': '',
    # Latex figure (float) alignment
    #
    # 'figure_align': 'htbp',
}

# Grouping the document tree into LaTeX files. List of tuples
# (source start file, target name, title,
#  author, documentclass [howto, manual, or own class]).
latex_documents = [
    (master_doc, "gospl.tex", "gospl Documentation", "Tristan Salles", "manual"),
]


# -- Options for manual page output ------------------------------------------

# One entry per manual page. List of tuples
# (source start file, name, description, authors, manual section).
man_pages = [(master_doc, "gospl", "gospl Documentation", [author], 1)]


# -- Options for Texinfo output ----------------------------------------------

# Grouping the document tree into Texinfo files. List of tuples
# (source start file, target name, title, author,
#  dir menu entry, description, category)
texinfo_documents = [
    (
        master_doc,
        "gospl",
        "gospl Documentation",
        author,
        "gospl",
        "Global Landscape Evolution Model.",
        "Miscellaneous",
    ),
]


# -- Options for Epub output -------------------------------------------------

# Bibliographic Dublin Core info.
epub_title = project

# The unique identifier of the text. This can be a ISBN number
# or the project homepage.
#
# epub_identifier = ''

# A unique identification for the text.
#
# epub_uid = ''

# A list of files that should not be packed into the epub file.
epub_exclude_files = ["search.html"]


# -- Mock the compiled / MPI-linked dependencies that Read the Docs cannot
# install or load, so autodoc can import every gospl module to extract its
# docstrings. autodoc_mock_imports also covers SUBMODULES (e.g. vtk.util,
# vtk.util), which the previous manual ``sys.modules[m] = Mock()`` approach did
# not — and that manual approach also shadowed packages docs/requirements.txt
# DOES install (numpy, scipy, pandas, numpy-indexed, ruamel.yaml), breaking
# e.g. ``from scipy.special import ...`` and rendering most API pages empty.
# Those installed packages are now left REAL; only the genuinely-absent ones,
# plus the in-tree compiled extension ``gospl._fortran``, are mocked.
# See https://www.sphinx-doc.org/en/master/usage/extensions/autodoc.html#confval-autodoc_mock_imports
autodoc_mock_imports = [
    "h5py",
    "mpi4py",
    "petsc4py",
    "vtk",
    "pyshtools",
    "gospl._fortran",
]


def skip(app, what, name, obj, would_skip, options):
    if name == "__init__":
        return False
    return would_skip


def setup(app):
    app.connect("autodoc-skip-member", skip)


# Generate the API documentation when building
autosummary_generate = True
autosummary_imported_members = True
numpydoc_show_class_members = True
class_members_toctree = True
numpydoc_show_inherited_class_members = True
numpydoc_use_plots = True
myst_update_mathjax = False


nbsphinx_prolog = r"""
{% set docname = env.doc2path(env.docname, base=None) %}

.. only:: html

    .. role:: raw-html(raw)
        :format: html

    .. note::

        | This page was generated from `{{ docname }}`__.
        | The binder version is quite slow due to memory and CPUs limitations
        | accordingly provided examples have been slightly simplified...
        | Interactive online version: :raw-html:`<a href="https://mybinder.org/v2/gh/Geodels/gospl/binder?urlpath=tree/{{ docname }}"><img alt="Binder badge" src="https://mybinder.org/badge_logo.svg" style="vertical-align:text-bottom"></a>`

        __ https://github.com/Geodels/gospl/blob/master/docs/{{ docname }}
"""
# nbsphinx_prolog = r"""
# """


def linkcode_resolve(domain, info):
    def find_source():
        # try to find the file and line number, based on code from numpy:
        # https://github.com/numpy/numpy/blob/master/doc/source/conf.py#L286
        obj = sys.modules[info["module"]]
        for part in info["fullname"].split("."):
            obj = getattr(obj, part)
        import inspect
        import os

        fn = inspect.getsourcefile(obj)
        filepath = os.path.dirname(__file__)
        relativepath = "/".join(filepath.split("/")[:-1]) + "/gospl"
        fn = os.path.relpath(fn, start=relativepath)
        source, lineno = inspect.getsourcelines(obj)

        return fn, lineno, lineno + len(source) - 1

    if domain != "py" or not info["module"]:
        return None
    try:
        filename = "%s#L%d-L%d" % find_source()
    except Exception:
        filename = info["module"].replace(".", "/") + ".py"
    tag = "master" if "+" in release else ("v" + release)
    tag = "master"

    return "https://github.com/Geodels/gospl/blob/%s/gospl/%s" % (tag, filename)
