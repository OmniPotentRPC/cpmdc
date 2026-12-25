#!/usr/bin/env python3
"""Sphinx configuration for cpmdc."""

import importlib.util
import os
import sys
from pathlib import Path

extensions = ["meerkat.sphinx_site"]
doxyrest_prefix = os.environ.get("CONDA_PREFIX")
if doxyrest_prefix:
    sys.path.insert(0, os.path.join(doxyrest_prefix, "share", "doxyrest", "sphinx"))
    try:
        import doxyrest  # noqa: F401

        extensions = ["doxyrest", "cpplexer"] + extensions
    except ImportError:
        pass

copyright = "2026-present, cpmdc developers"
exclude_patterns = ["_build", "Thumbs.db", ".DS_Store", "xml"]
warningiserror = True


def _reference_well():
    """Draw the reference-well figure before Sphinx reads the how-to."""
    here = Path(__file__).resolve().parent
    script = here.parent / "render_reference_well.py"
    spec = importlib.util.spec_from_file_location("render_reference_well", script)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    dest = here / "_static" / "reference-well.svg"
    if module.main(["--out", str(dest), "--check"]) != 0:
        raise SystemExit("reference well was not drawn")


def _constant_cutoff_npt():
    """Draw the NPT density figure from bench/results before Sphinx reads the page."""
    here = Path(__file__).resolve().parent
    script = here.parent / "render_constant_cutoff_npt.py"
    spec = importlib.util.spec_from_file_location("render_constant_cutoff_npt", script)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    dest = here / "_static" / "constant-cutoff-npt.svg"
    if module.main(["--out", str(dest)]) != 0:
        raise SystemExit("constant-cutoff NPT figure was not drawn")


def _api_stub():
    """Keep the C API toctree resolvable before Doxygen has run."""
    api = Path(__file__).resolve().parent / "api" / "index.rst"
    if api.is_file():
        return
    api.parent.mkdir(parents=True, exist_ok=True)
    api.write_text(
        "C API\n"
        "=====\n"
        "\n"
        "These pages are filled by Doxygen and Doxyrest.\n"
        "Until that step has run, the headers under ``include/`` are the API.\n",
        encoding="utf-8",
    )


_reference_well()
_constant_cutoff_npt()
_api_stub()

intersphinx_mapping = {"python": ("https://docs.python.org/3", None)}
sitemap_excludes = [
    "search.html",
    "genindex.html",
    "404.html",
    "tutorials/quickstart.html",
]
html_logo = "_static/icon.svg"
html_favicon = "_static/favicons/favicon.svg"
html_theme_options = {
    "accent_color": "violet",
    "light_logo": "_static/icon.svg",
    "dark_logo": "_static/icon.svg",
}
meerkat_nav_links = [{"title": "Stats", "url": "stats"}]
