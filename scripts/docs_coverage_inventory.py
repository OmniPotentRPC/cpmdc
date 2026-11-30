#!/usr/bin/env python3
"""Report documentation coverage for public C symbols, params, and Python exports."""

from __future__ import annotations

import ast
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

DOC_PAGES = {
    "c_abi": ROOT / "docs/orgmode/reference/c-abi.org",
    "contracts": ROOT / "docs/orgmode/reference/contracts.org",
    "python": ROOT / "docs/orgmode/reference/python.org",
    "cpmd_options": ROOT / "docs/orgmode/reference/cpmd-options.org",
    "embedding": ROOT / "docs/orgmode/howto/embedding.org",
    "pwscale": ROOT / "docs/orgmode/reference/pwscale.org",
    "csvr": ROOT / "docs/orgmode/reference/csvr.org",
    "damp": ROOT / "docs/orgmode/reference/damp.org",
    "rattle": ROOT / "docs/orgmode/reference/rattle.org",
    "gle": ROOT / "docs/orgmode/reference/gle.org",
    "langevin": ROOT / "docs/orgmode/reference/langevin.org",
    "fire": ROOT / "docs/orgmode/reference/fire.org",
    "lbfgs": ROOT / "docs/orgmode/reference/lbfgs.org",
    "bfgs": ROOT / "docs/orgmode/reference/bfgs.org",
    "cg": ROOT / "docs/orgmode/reference/cg.org",
    "steep": ROOT / "docs/orgmode/reference/steep.org",
    "baoab": ROOT / "docs/orgmode/reference/baoab.org",
    "d3": ROOT / "docs/orgmode/reference/d3.org",
    "rdf": ROOT / "docs/orgmode/reference/rdf.org",
    "neb": ROOT / "docs/orgmode/reference/neb.org",
}


def load_headers() -> set[str]:
    names: set[str] = set()
    for header in ("cpmdc.h", "cpmdc_features.h", "cpmdc_restart.h"):
        text = (ROOT / "include" / header).read_text(encoding="utf-8")
        text = re.sub(r"/\*.*?\*/", " ", text, flags=re.S)
        text = re.sub(r"//[^\n]*", " ", text)
        names |= set(re.findall(r"\b(cpmdc_\w+)\s*\(", text))
    pw = ROOT / "include/cpmdc_pwscale.h"
    if pw.is_file():
        text = re.sub(r"/\*.*?\*/", " ", pw.read_text(encoding="utf-8"), flags=re.S)
        names |= set(re.findall(r"\b(cpmdc_pwscale_\w+)\s*\(", text))
    csvr = ROOT / "include/cpmdc_csvr.h"
    if csvr.is_file():
        text = re.sub(r"/\*.*?\*/", " ", csvr.read_text(encoding="utf-8"), flags=re.S)
        names |= set(re.findall(r"\b(cpmdc_csvr_\w+)\s*\(", text))
    damp = ROOT / "include/cpmdc_damp.h"
    if damp.is_file():
        text = re.sub(r"/\*.*?\*/", " ", damp.read_text(encoding="utf-8"), flags=re.S)
        names |= set(re.findall(r"\b(cpmdc_damp_\w+)\s*\(", text))
    rattle = ROOT / "include/cpmdc_rattle.h"
    if rattle.is_file():
        text = re.sub(r"/\*.*?\*/", " ", rattle.read_text(encoding="utf-8"), flags=re.S)
        names |= set(re.findall(r"\b(cpmdc_rattle_\w+)\s*\(", text))
    gle = ROOT / "include/cpmdc_gle.h"
    if gle.is_file():
        text = re.sub(r"/\*.*?\*/", " ", gle.read_text(encoding="utf-8"), flags=re.S)
        names |= set(re.findall(r"\b(cpmdc_gle_\w+)\s*\(", text))
    langevin = ROOT / "include/cpmdc_langevin.h"
    if langevin.is_file():
        text = re.sub(r"/\*.*?\*/", " ", langevin.read_text(encoding="utf-8"), flags=re.S)
        names |= set(re.findall(r"\b(cpmdc_langevin_\w+)\s*\(", text))
    fire = ROOT / "include/cpmdc_fire.h"
    if fire.is_file():
        text = re.sub(r"/\*.*?\*/", " ", fire.read_text(encoding="utf-8"), flags=re.S)
        names |= set(re.findall(r"\b(cpmdc_fire_\w+)\s*\(", text))
    lbfgs = ROOT / "include/cpmdc_lbfgs.h"
    if lbfgs.is_file():
        text = re.sub(r"/\*.*?\*/", " ", lbfgs.read_text(encoding="utf-8"), flags=re.S)
        names |= set(re.findall(r"\b(cpmdc_lbfgs_\w+)\s*\(", text))
    bfgs = ROOT / "include/cpmdc_bfgs.h"
    if bfgs.is_file():
        text = re.sub(r"/\*.*?\*/", " ", bfgs.read_text(encoding="utf-8"), flags=re.S)
        names |= set(re.findall(r"\b(cpmdc_bfgs_\w+)\s*\(", text))
    cg = ROOT / "include/cpmdc_cg.h"
    if cg.is_file():
        text = re.sub(r"/\*.*?\*/", " ", cg.read_text(encoding="utf-8"), flags=re.S)
        names |= set(re.findall(r"\b(cpmdc_cg_\w+)\s*\(", text))
    steep = ROOT / "include/cpmdc_steep.h"
    if steep.is_file():
        text = re.sub(r"/\*.*?\*/", " ", steep.read_text(encoding="utf-8"), flags=re.S)
        names |= set(re.findall(r"\b(cpmdc_steep_\w+)\s*\(", text))
    baoab = ROOT / "include/cpmdc_baoab.h"
    if baoab.is_file():
        text = re.sub(r"/\*.*?\*/", " ", baoab.read_text(encoding="utf-8"), flags=re.S)
        names |= set(re.findall(r"\b(cpmdc_baoab_\w+)\s*\(", text))
    d3 = ROOT / "include/cpmdc_d3.h"
    if d3.is_file():
        text = re.sub(r"/\*.*?\*/", " ", d3.read_text(encoding="utf-8"), flags=re.S)
        names |= set(re.findall(r"\b(cpmdc_d3_\w+)\s*\(", text))
    rdf = ROOT / "include/cpmdc_rdf.h"
    if rdf.is_file():
        text = re.sub(r"/\*.*?\*/", " ", rdf.read_text(encoding="utf-8"), flags=re.S)
        names |= set(re.findall(r"\b(cpmdc_rdf)\s*\(", text))
    neb = ROOT / "include/cpmdc_neb.h"
    if neb.is_file():
        text = re.sub(r"/\*.*?\*/", " ", neb.read_text(encoding="utf-8"), flags=re.S)
        names |= set(re.findall(r"\b(cpmdc_neb_\w+)\s*\(", text))
    return names


def python_exported() -> set[str]:
    names: set[str] = set()
    for path in (ROOT / "python" / "cpmdc").glob("*.py"):
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
        if path.name == "__init__.py":
            for node in tree.body:
                if isinstance(node, ast.Assign):
                    for target in node.targets:
                        if isinstance(target, ast.Name) and target.id == "__all__":
                            if isinstance(node.value, (ast.List, ast.Tuple)):
                                for elt in node.value.elts:
                                    if isinstance(elt, ast.Constant) and isinstance(elt.value, str):
                                        names.add(elt.value)
        for node in tree.body:
            if isinstance(node, ast.ClassDef) and not node.name.startswith("_"):
                names.add(node.name)
            if isinstance(node, ast.FunctionDef) and not node.name.startswith("_"):
                names.add(f"{path.stem}.{node.name}" if path.name != "__init__.py" else node.name)
    names.add("CPMDCCalculator")
    return names


def param_feature_ids() -> list[str]:
    data = json.loads((ROOT / "schema/inventory/cpmd_features.json").read_text())
    return sorted(
        f["feature_id"]
        for f in data.get("features", [])
        if f.get("kind") == "params_field" or str(f.get("feature_id", "")).startswith("params.")
    )


def mention(haystack: str, needle: str) -> bool:
    return needle in haystack


def report() -> dict[str, object]:
    c_docs = (
        DOC_PAGES["c_abi"].read_text(encoding="utf-8")
        + DOC_PAGES["contracts"].read_text(encoding="utf-8")
        + DOC_PAGES["pwscale"].read_text(encoding="utf-8")
        + DOC_PAGES["csvr"].read_text(encoding="utf-8")
        + DOC_PAGES["damp"].read_text(encoding="utf-8")
        + DOC_PAGES["rattle"].read_text(encoding="utf-8")
        + DOC_PAGES["gle"].read_text(encoding="utf-8")
        + DOC_PAGES["langevin"].read_text(encoding="utf-8")
        + DOC_PAGES["fire"].read_text(encoding="utf-8")
        + DOC_PAGES["lbfgs"].read_text(encoding="utf-8")
        + DOC_PAGES["bfgs"].read_text(encoding="utf-8")
        + DOC_PAGES["cg"].read_text(encoding="utf-8")
        + DOC_PAGES["steep"].read_text(encoding="utf-8")
        + DOC_PAGES["baoab"].read_text(encoding="utf-8")
        + DOC_PAGES["d3"].read_text(encoding="utf-8")
        + DOC_PAGES["rdf"].read_text(encoding="utf-8")
        + DOC_PAGES["neb"].read_text(encoding="utf-8")
    )
    py_docs = (
        DOC_PAGES["python"].read_text(encoding="utf-8")
        + (ROOT / "docs/orgmode/howto/python.org").read_text(encoding="utf-8")
    )
    opts = DOC_PAGES["cpmd_options"].read_text(encoding="utf-8")
    embed = DOC_PAGES["embedding"].read_text(encoding="utf-8")
    architecture = (ROOT / "docs/orgmode/explanation/architecture.org").read_text(
        encoding="utf-8"
    )

    c_symbols = sorted(load_headers())
    c_missing = [s for s in c_symbols if not mention(c_docs, s)]

    py_names = sorted(python_exported())
    py_missing = [n for n in py_names if not mention(py_docs, n.split(".")[-1])]

    params = param_feature_ids()
    params_missing = [p for p in params if not mention(opts, p)]

    embed_terms = [
        "cpmd_embed_c_api.F90",
        "cpmdc_embed_host",
        "memfd",
        "cpmdc_adopt_calculator_comm",
        "cpmdc_restart_read_mem",
        "cpmdc_pwscale_eval_cuda",
    ]
    embed_corpus = embed + architecture + c_docs
    embed_missing = [t for t in embed_terms if not mention(embed_corpus, t)]

    return {
        "c_symbols_total": len(c_symbols),
        "c_symbols_missing_docs": c_missing,
        "python_names_total": len(py_names),
        "python_names_missing_docs": py_missing,
        "params_total": len(params),
        "params_missing_cpmd_options": params_missing,
        "embedding_terms_missing": embed_missing,
    }


def main() -> int:
    data = report()
    gaps = (
        data["c_symbols_missing_docs"]
        or data["python_names_missing_docs"]
        or data["params_missing_cpmd_options"]
        or data["embedding_terms_missing"]
    )
    print(json.dumps(data, indent=2))
    return 1 if gaps else 0


if __name__ == "__main__":
    raise SystemExit(main())
