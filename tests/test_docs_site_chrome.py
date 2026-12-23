#!/usr/bin/env python3
"""Check the published-site chrome: logos, ecosystem menu, and docs CI."""

from __future__ import annotations

import re
import sys
import tomllib
from pathlib import Path


ECOSYSTEM = [
    (
        "Research Portal",
        "https://research.rgoswami.me/software/",
        "Catalog of research software",
    ),
    (
        "SciMap",
        "https://scimap.rgoswami.me/",
        "Cross-section of repositories, features, and dependencies",
    ),
    (
        "eOn",
        "https://eondocs.org/",
        "Adaptive kinetic Monte Carlo for long-timescale dynamics",
    ),
    (
        "GPRidge",
        "https://gpridge.rgoswami.me/",
        "Gaussian-process surrogate engine using Q16.112 GPU Cholesky",
    ),
    (
        "rgpot",
        "https://rgpot.rgoswami.me/",
        "Potential-energy library and Cap'n Proto RPC server",
    ),
    (
        "rgconf",
        "https://rgconf.rgoswami.me/",
        "Layered Cap'n Proto configuration and RFC 9162 provenance",
    ),
    (
        "rgdesc",
        "https://rgdesc.rgoswami.me/",
        "Atomistic structural descriptors (SOAP, ACE, pair)",
    ),
    (
        "rgmin",
        "https://rgmin.rgoswami.me/",
        "Local first-order minimization over eindir objectives",
    ),
    (
        "rgsaddle",
        "https://rgsaddle.rgoswami.me/",
        "Band, minimum-mode, and IRC saddle sessions over rgmin",
    ),
    (
        "rgsafemath",
        "https://rgsafemath.rgoswami.me/",
        "Certified IEEE-754 kernels, ReproAcc, and Q16.112 Ozaki-II GEMM",
    ),
    (
        "d-SEAMS",
        "https://docs.dseams.info/",
        "Ice, clathrate, and ring topology for molecular simulation",
    ),
    (
        "rgpycrumbs",
        "https://rgpycrumbs.rgoswami.me/",
        "Analytical and computational suite for chemical physics",
    ),
    (
        "chemparseplot",
        "https://chemparseplot.rgoswami.me/",
        "Parsers and plots for computational chemistry output",
    ),
    (
        "anneal",
        "https://anneal.rgoswami.me/",
        "Simulated annealing and quenching components",
    ),
    (
        "rsx-rs",
        "https://rsx.rgoswami.me/",
        "Exact Gram and certified statistical genetics kernels",
    ),
]


def main() -> int:
    if len(sys.argv) != 2:
        print("usage: test_docs_site_chrome.py SOURCE_ROOT", file=sys.stderr)
        return 2

    root = Path(sys.argv[1])
    failures: list[str] = []

    conf = (root / "docs/source/conf.py").read_text(encoding="utf-8")
    for needle in (
        '"light_logo": "_static/icon.svg"',
        '"dark_logo": "_static/icon.svg"',
        'html_favicon = "_static/favicons/favicon.svg"',
        "sidebars/localtoc.html",
        "sidebars/repo-stats.html",
        "sidebars/edit-this-page.html",
        'sitemap_url_scheme = "{link}"',
    ):
        if needle not in conf:
            failures.append(f"conf.py missing {needle}")
    menu = re.findall(
        r'\{\s*"title": "([^"]+)",\s*"url": "([^"]+)",\s*"summary": "([^"]+)",',
        conf,
    )
    if menu != ECOSYSTEM:
        failures.append(f"ecosystem menu is {menu}, expected {ECOSYSTEM}")
    if '"title": "cpmdc"' in conf:
        failures.append("conf.py lists cpmdc in its own ecosystem menu")
    if "HaoZeke/readcon" in conf:
        failures.append("conf.py still points readcon at HaoZeke")

    for relative in (
        "docs/source/_static/icon.svg",
        "docs/source/_static/logo-light.svg",
        "docs/source/_static/logo-dark.svg",
        "docs/source/_static/logo-light.webp",
        "docs/source/_static/logo-dark.webp",
        "branding/logo/icon.svg",
        "branding/logo/icon-16.svg",
        "branding/logo/icon-32.svg",
        "branding/logo/logo-light.svg",
        "branding/logo/logo-dark.svg",
        "branding/logo/logo-light.webp",
        "branding/logo/logo-dark.webp",
        "branding/logo/favicon/favicon.svg",
        "docs/source/_static/favicons/favicon.svg",
        "docs/source/_static/favicons/favicon-16x16.png",
        "docs/source/_static/favicons/favicon-32x32.png",
        "docs/source/_static/favicons/apple-touch-icon.png",
        "docs/source/_static/favicons/android-chrome-192x192.png",
        "docs/source/_static/favicons/android-chrome-512x512.png",
        "docs/source/_static/favicons/site.webmanifest",
    ):
        if not (root / relative).is_file():
            failures.append(f"missing logo {relative}")

    head = (root / "docs/source/_templates/partials/extra-head.html").read_text(
        encoding="utf-8"
    )
    for needle in (
        "favicon-16x16.png",
        "favicon-32x32.png",
        "android-chrome-192x192.png",
        "android-chrome-512x512.png",
        "apple-touch-icon.png",
        "site.webmanifest",
    ):
        if needle not in head:
            failures.append(f"extra-head.html missing {needle}")

    footer = (root / "docs/source/_templates/partials/site-foot.html").read_text(
        encoding="utf-8"
    )
    for needle in ("antics.turtletech.us", "TurtleTech ehf"):
        if needle not in footer:
            failures.append(f"site-foot.html missing {needle}")

    gitignore = (root / ".gitignore").read_text(encoding="utf-8")
    if "/docs/source/**/*.rst" not in gitignore:
        failures.append("gitignore does not ignore generated rst")

    export_el = (root / "docs/export.el").read_text(encoding="utf-8")
    for needle in ("ox-rst", "CPMDC_ORG_EXPORT", "cpmdc-publish-with-pandoc"):
        if needle not in export_el:
            failures.append(f"export.el missing {needle}")
    if 'getenv "CPMDC_ORG_EXPORT"' not in export_el.replace("(", " ").replace(")", " "):
        # The gate is (getenv "CPMDC_ORG_EXPORT").
        if '(getenv "CPMDC_ORG_EXPORT")' not in export_el:
            failures.append("export.el does not gate pandoc on CPMDC_ORG_EXPORT")

    workflow = (root / ".github/workflows/ci_docs.yml").read_text(encoding="utf-8")
    build, marker, deploy = workflow.partition("deploy_docs:")
    if not marker:
        failures.append("ci_docs.yml has no deploy_docs job")
    else:
        if "contents: write" in build:
            failures.append("ci_docs.yml grants contents: write on the build job")
        if "contents: write" not in deploy:
            failures.append("ci_docs.yml deploy job lacks contents: write")
        if "github.event_name == 'push'" not in deploy:
            failures.append("ci_docs.yml deploy job is not push-only")
    for use in re.findall(r"uses:\s*(\S+)", workflow):
        if not re.search(r"@[0-9a-f]{40}\b", use):
            failures.append(f"ci_docs.yml action is not SHA-pinned: {use}")
    if "cname: cpmdc.rgoswami.me" not in workflow:
        failures.append("ci_docs.yml lost the cpmdc CNAME")
    if "taiki-e/install-action" in workflow and "lychee" in workflow:
        failures.append("ci_docs.yml installs lychee outside pixi")
    if "pixi run -e docs lychee" not in workflow:
        failures.append("ci_docs.yml does not run pixi run -e docs lychee")

    pixi = tomllib.loads((root / "pixi.toml").read_text(encoding="utf-8"))
    docs_deps = pixi.get("feature", {}).get("docs", {}).get("dependencies", {})
    lychee_pin = docs_deps.get("lychee", "")
    if "0.24.2" not in str(lychee_pin):
        failures.append("pixi docs feature does not pin lychee 0.24.2")
    tasks = pixi.get("feature", {}).get("docs", {}).get("tasks", {})
    if "lychee" not in tasks:
        failures.append("pixi lychee task is not in feature.docs.tasks")

    commenter = (root / ".github/workflows/ci_doc_commenter.yml").read_text(
        encoding="utf-8"
    )
    for needle in (
        "Build and Deploy Documentation",
        "HaoZeke/doc-previewer@",
        "artifact_name: documentation",
    ):
        if needle not in commenter:
            failures.append(f"ci_doc_commenter.yml missing {needle}")
    for use in re.findall(r"uses:\s*(\S+)", commenter):
        if not re.search(r"@[0-9a-f]{40}\b", use):
            failures.append(f"ci_doc_commenter.yml action is not SHA-pinned: {use}")

    if failures:
        print("docs site chrome check failed:", file=sys.stderr)
        print("\n".join(failures), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
