#!/usr/bin/env python3
import os
import sys


def _project_version():
    """The project version is the single line of the root version.txt."""
    version_txt = os.path.join(
        os.path.dirname(os.path.abspath(__file__)), os.pardir, os.pardir, "version.txt"
    )
    with open(version_txt, encoding="ascii") as handle:
        return handle.read().strip()


project = "cpmdc"
copyright = "2026-present, cpmdc developers"
author = "Rohit Goswami"
release = _project_version()
version = release

doxyrest_prefix = os.environ.get("CONDA_PREFIX")
extensions = [
    "sphinx.ext.intersphinx",
    "sphinx_sitemap",
]
if doxyrest_prefix:
    sys.path.insert(0, os.path.join(doxyrest_prefix, "share", "doxyrest", "sphinx"))
    try:
        import doxyrest  # noqa: F401
        extensions = ["doxyrest", "cpplexer"] + extensions
    except ImportError:
        pass

templates_path = ["_templates"]
exclude_patterns = ["_build", "Thumbs.db", ".DS_Store", "xml"]
# A warning is a failed book.
warningiserror = True


def _reference_well():
    """Draw the reference-well figure before Sphinx reads the how-to."""
    import importlib.util

    script = os.path.join(
        os.path.dirname(os.path.abspath(__file__)), os.pardir, "render_reference_well.py"
    )
    spec = importlib.util.spec_from_file_location("render_reference_well", script)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    dest = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_static", "reference-well.svg")
    if module.main(["--out", dest, "--check"]) != 0:
        raise SystemExit("reference well was not drawn")


def _constant_cutoff_npt():
    """Draw the NPT density figure from bench/results before Sphinx reads the page."""
    import importlib.util

    here = os.path.dirname(os.path.abspath(__file__))
    script = os.path.join(here, os.pardir, "render_constant_cutoff_npt.py")
    spec = importlib.util.spec_from_file_location("render_constant_cutoff_npt", script)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    dest = os.path.join(here, "_static", "constant-cutoff-npt.svg")
    if module.main(["--out", dest]) != 0:
        raise SystemExit("constant-cutoff NPT figure was not drawn")


def _api_stub():
    """Keep the C API toctree resolvable before Doxygen has run."""
    api = os.path.join(os.path.dirname(os.path.abspath(__file__)), "api", "index.rst")
    if os.path.isfile(api):
        return
    os.makedirs(os.path.dirname(api), exist_ok=True)
    with open(api, "w", encoding="utf-8") as handle:
        handle.write(
            "C API\n"
            "=====\n"
            "\n"
            "These pages are filled by Doxygen and Doxyrest.\n"
            "Until that step has run, the headers under ``include/`` are the API.\n"
        )


_reference_well()
_constant_cutoff_npt()
_api_stub()
source_suffix = {".rst": "restructuredtext"}

intersphinx_mapping = {"python": ("https://docs.python.org/3", None)}

html_theme = "shibuya"
html_static_path = ["_static"]
html_baseurl = "https://cpmdc.rgoswami.me/"
html_extra_path = ["robots.txt", "../../llms.txt", "../../llms-full.txt"]
# Sphinx sets language to "en". The default sitemap scheme is
# {lang}{version}{link}, so every page would be published under /en/.
sitemap_url_scheme = "{link}"
sitemap_excludes = ["tutorials/quickstart.html"]
# Navbar falls back to html_logo when light_logo/dark_logo are unset.
# The badge reads on both headers; the wordmarks are the page hero.
html_logo = "_static/icon.svg"

html_theme_options = {
    "github_url": "https://github.com/OmniPotentRPC/cpmdc",
    "accent_color": "violet",
    "dark_code": True,
    "globaltoc_expand_depth": 1,
    # Shibuya toggles .light-logo / .dark-logo with color mode.
    "light_logo": "_static/icon.svg",
    "dark_logo": "_static/icon.svg",
    "nav_links": [
        {"title": "Stats", "url": "stats"},
        {
            "title": "Ecosystem",
            "children": [
                {
                    "title": "Research Portal",
                    "url": "https://research.rgoswami.me/software/",
                    "summary": "Catalog of research software",
                },
                {
                    "title": "SciMap",
                    "url": "https://scimap.rgoswami.me/",
                    "summary": "Cross-section of repositories, features, and dependencies",
                },
                {
                    "title": "eOn",
                    "url": "https://eondocs.org/",
                    "summary": "Adaptive kinetic Monte Carlo for long-timescale dynamics",
                },
                {
                    "title": "GPRidge",
                    "url": "https://gpridge.rgoswami.me/",
                    "summary": "Gaussian-process surrogate engine using Q16.112 GPU Cholesky",
                },
                {
                    "title": "rgpot",
                    "url": "https://rgpot.rgoswami.me/",
                    "summary": "Potential-energy library and Cap'n Proto RPC server",
                },
                {
                    "title": "rgconf",
                    "url": "https://rgconf.rgoswami.me/",
                    "summary": "Layered Cap'n Proto configuration and RFC 9162 provenance",
                },
                {
                    "title": "rgdesc",
                    "url": "https://rgdesc.rgoswami.me/",
                    "summary": "Atomistic structural descriptors (SOAP, ACE, pair)",
                },
                {
                    "title": "rgmin",
                    "url": "https://rgmin.rgoswami.me/",
                    "summary": "Local first-order minimization over eindir objectives",
                },
                {
                    "title": "rgsaddle",
                    "url": "https://rgsaddle.rgoswami.me/",
                    "summary": "Band, minimum-mode, and IRC saddle sessions over rgmin",
                },
                {
                    "title": "rgsafemath",
                    "url": "https://rgsafemath.rgoswami.me/",
                    "summary": "Certified IEEE-754 kernels, ReproAcc, and Q16.112 Ozaki-II GEMM",
                },
                {
                    "title": "d-SEAMS",
                    "url": "https://docs.dseams.info/",
                    "summary": "Ice, clathrate, and ring topology for molecular simulation",
                },
                {
                    "title": "rgpycrumbs",
                    "url": "https://rgpycrumbs.rgoswami.me/",
                    "summary": "Analytical and computational suite for chemical physics",
                },
                {
                    "title": "chemparseplot",
                    "url": "https://chemparseplot.rgoswami.me/",
                    "summary": "Parsers and plots for computational chemistry output",
                },
                {
                    "title": "anneal",
                    "url": "https://anneal.rgoswami.me/",
                    "summary": "Simulated annealing and quenching components",
                },
                {
                    "title": "rsx-rs",
                    "url": "https://rsx.rgoswami.me/",
                    "summary": "Exact Gram and certified statistical genetics kernels",
                },
            ],
        },
    ],
}

html_context = {
    "source_type": "github",
    "source_user": "OmniPotentRPC",
    "source_repo": "cpmdc",
    "source_version": "main",
    "source_docs_path": "/docs/orgmode/",
}

html_sidebars = {
    "**": [
        "sidebars/localtoc.html",
        "sidebars/repo-stats.html",
        "sidebars/edit-this-page.html",
    ],
}

html_css_files = ["custom.css"]
html_favicon = "_static/favicons/favicon.svg"


def _link_org_chapter(app, pagename, templatename, context, doctree):
    """Point the edit link at the chapter, omitting generated reference pages."""
    from pathlib import Path

    chapter = Path(app.srcdir).parent / "orgmode" / f"{pagename}.org"
    if context.get("page_source_suffix"):
        context["page_source_suffix"] = ".org" if chapter.is_file() else None


def setup(app):
    app.connect("html-page-context", _link_org_chapter)
