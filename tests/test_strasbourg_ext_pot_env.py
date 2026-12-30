#!/usr/bin/env python3
"""Check that examples/strasbourg_blyp_ext_pot resolves CPMDC_PSEUDO_DIR."""

from __future__ import annotations

import importlib.machinery
import importlib.util
import os
import sys
from pathlib import Path
from unittest.mock import patch


def _load(root: Path):
    path = root / "examples" / "strasbourg_blyp_ext_pot"
    loader = importlib.machinery.SourceFileLoader("strasbourg_blyp_ext_pot", str(path))
    spec = importlib.util.spec_from_loader(loader.name, loader)
    assert spec is not None
    module = importlib.util.module_from_spec(spec)
    loader.exec_module(module)
    return module


def main() -> int:
    if len(sys.argv) != 2:
        print("usage: test_strasbourg_ext_pot_env.py SOURCE_ROOT", file=sys.stderr)
        return 2
    root = Path(sys.argv[1])
    module = _load(root)

    clean = {
        k: v
        for k, v in os.environ.items()
        if k not in {"CPMDC_PSEUDO_DIR", "CPMD_PP", "CPMD_PP_LIBRARY_PATH", "PP_LIBRARY_PATH"}
    }

    with patch.dict(os.environ, {**clean, "CPMDC_PSEUDO_DIR": "/pp/dir"}, clear=True):
        assert module.pseudo_dir() == "/pp/dir/"

    with patch.dict(
        os.environ,
        {**clean, "CPMDC_PSEUDO_DIR": "/canonical", "CPMD_PP": "/legacy"},
        clear=True,
    ):
        assert module.pseudo_dir() == "/canonical/"

    with patch.dict(os.environ, {**clean, "CPMD_PP": "/legacy/"}, clear=True):
        assert module.pseudo_dir() == "/legacy/"

    with patch.dict(os.environ, clean, clear=True):
        try:
            module.pseudo_dir()
        except SystemExit as exc:
            assert "CPMDC_PSEUDO_DIR" in str(exc), str(exc)
        else:
            raise AssertionError("pseudo_dir() did not fail when all variables are unset")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
