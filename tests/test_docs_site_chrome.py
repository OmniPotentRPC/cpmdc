#!/usr/bin/env python3
"""Check the published-site chrome: logos, shared Sphinx site module, and docs CI."""

from __future__ import annotations

import re
import sys
import tomllib
from pathlib import Path


def main() -> int:
    if len(sys.argv) != 2:
        print("usage: test_docs_site_chrome.py SOURCE_ROOT", file=sys.stderr)
        return 2

    root = Path(sys.argv[1])
    failures: list[str] = []

    conf = (root / "docs/source/conf.py").read_text(encoding="utf-8")
    for needle in (
        '"meerkat.sphinx_site"',
        'html_logo = "_static/icon.svg"',
        '"light_logo": "_static/icon.svg"',
        '"dark_logo": "_static/icon.svg"',
        'meerkat_nav_links = [{"title": "Stats", "url": "stats"}]',
    ):
        if needle not in conf:
            failures.append(f"conf.py missing {needle}")
    if "HaoZeke/readcon" in conf:
        failures.append("conf.py still points readcon at HaoZeke")
    if '"title": "Ecosystem"' in conf:
        failures.append("conf.py duplicates the ecosystem menu owned by meerkat.sphinx_site")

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

    meerkat = tomllib.loads((root / "meerkat.toml").read_text(encoding="utf-8"))
    antics = meerkat.get("antics", {})
    if not antics.get("site_token"):
        failures.append("meerkat.toml [antics] missing site_token")
    if "antics.turtletech.us" not in str(antics.get("dashboard_url", "")):
        failures.append("meerkat.toml [antics] missing antics.turtletech.us dashboard_url")

    gitignore = (root / ".gitignore").read_text(encoding="utf-8")
    if "/docs/source/**/*.rst" not in gitignore:
        failures.append("gitignore does not ignore generated rst")

    workflow = (root / ".github/workflows/docs.yml").read_text(encoding="utf-8")
    if "stackhands/.github/.github/workflows/docs-branch.yml@" not in workflow:
        failures.append("docs.yml does not call stackhands/.github docs-branch.yml")
    for use in re.findall(r"uses:\s*(\S+)", workflow):
        if not re.search(r"@[0-9a-f]{40}\b", use):
            failures.append(f"docs.yml action is not SHA-pinned: {use}")
    if "cname: cpmdc.rgoswami.me" not in workflow:
        failures.append("docs.yml lost the cpmdc CNAME")

    pixi = tomllib.loads((root / "pixi.toml").read_text(encoding="utf-8"))
    docs_deps = pixi.get("feature", {}).get("docs", {}).get("dependencies", {})
    lychee_pin = docs_deps.get("lychee", "")
    if "0.24.2" not in str(lychee_pin):
        failures.append("pixi docs feature does not pin lychee 0.24.2")
    pypi_deps = pixi.get("feature", {}).get("docs", {}).get("pypi-dependencies", {})
    if "meerkat-stats" not in pypi_deps:
        failures.append("pixi docs feature missing meerkat-stats")
    tasks = pixi.get("feature", {}).get("docs", {}).get("tasks", {})
    for task in ("lychee", "docbld"):
        if task not in tasks:
            failures.append(f"pixi {task} task is not in feature.docs.tasks")

    commenter = (root / ".github/workflows/ci_doc_commenter.yml").read_text(
        encoding="utf-8"
    )
    for needle in (
        "workflows: [docs]",
        "stackhands/.github/.github/workflows/docs-preview.yml@",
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
