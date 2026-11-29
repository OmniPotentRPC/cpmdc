"""An installed wheel uses its own package, library, and schema."""

from __future__ import annotations

import ctypes
from pathlib import Path

import pytest
from ase import Atoms
from conftest import INSTALLED, ROOT, WATER, packaged_gle_library

import cpmdc

pytestmark = pytest.mark.skipif(not INSTALLED, reason="CPMDC_TEST_INSTALLED=1 is not set")


@pytest.fixture(autouse=True)
def clear_lookup_overrides(monkeypatch):
    for name in (
        "CPMDC_LIBRARY",
        "RGPOT_CPMDC_ENGINE",
        "RGPOT_CPMD_ENGINE",
        "CPMDC_SCHEMA",
    ):
        monkeypatch.delenv(name, raising=False)


def test_wheel_carries_gle_loader():
    path = packaged_gle_library()
    assert path is not None
    package = Path(cpmdc.__file__).resolve().parent
    assert path.resolve().parent == package.parent / ".cpmdc.mesonpy.libs"
    loaded = ctypes.CDLL(str(path))
    assert hasattr(loaded, "cpmdc_gle_propagator")
    assert hasattr(loaded, "cpmdc_gle_apply")


def test_package_comes_from_site_packages():
    package = Path(cpmdc.__file__).resolve().parent
    assert not package.is_relative_to(ROOT)
    assert cpmdc.find_library().resolve().parent == package.parent / ".cpmdc.mesonpy.libs"
    assert cpmdc.find_schema().resolve() == package / "schema" / "Potentials.capnp"


def test_wheel_library_is_found_after_changing_directory(tmp_path, monkeypatch):
    package = Path(cpmdc.__file__).resolve().parent
    monkeypatch.chdir(tmp_path)
    assert cpmdc.find_library().resolve().parent == package.parent / ".cpmdc.mesonpy.libs"
    assert cpmdc.find_schema().resolve() == package / "schema" / "Potentials.capnp"


def test_wheel_library_loads_after_changing_directory(params, tmp_path, monkeypatch):
    package = Path(cpmdc.__file__).resolve().parent
    monkeypatch.chdir(tmp_path)
    assert cpmdc.find_library().resolve().parent == package.parent / ".cpmdc.mesonpy.libs"
    with cpmdc.Session(params) as session:
        assert session.version().startswith("cpmdc/")


def test_wheel_library_is_the_reference_build(params):
    with cpmdc.Session(params) as session:
        assert session.version().startswith("cpmdc/")
        assert not session.available()


def test_calculator_runs_from_the_wheel(params, periodic_params):
    from ase.calculators.calculator import get_calculator_class

    from cpmdc.ase import CPMDCCalculator

    assert get_calculator_class("cpmdc") is CPMDCCalculator
    cluster = Atoms("OHH", positions=WATER)
    with CPMDCCalculator(params) as calc:
        cluster.calc = calc
        assert cluster.get_forces().shape == (3, 3)
    periodic = Atoms("OHH", positions=WATER, cell=[10.0, 10.0, 10.0], pbc=True)
    with CPMDCCalculator(periodic_params) as calc:
        periodic.calc = calc
        assert periodic.get_stress().shape == (6,)


def test_wheel_exposes_ase_plugin_entry_point(params):
    from importlib.metadata import entry_points

    import cpmdc.ase as ase_mod

    eps = [ep for ep in entry_points(group="ase.plugins") if ep.name == "cpmdc"]
    assert len(eps) == 1
    assert eps[0].value == "cpmdc.ase"
    assert eps[0].load() is ase_mod
    pytest.importorskip("ase._4.plugins", reason="ASE v4 plugin API is not present")
    from ase._4.plugins import PluginCollection

    plugins = PluginCollection.from_entry_points().calculators
    by_name = {plugin.name: plugin for plugin in plugins}
    assert "cpmdc" in by_name
    cls = by_name["cpmdc"]()
    assert cls is ase_mod.CPMDCCalculator
    atoms = Atoms("OHH", positions=WATER)
    with cls(params) as calc:
        atoms.calc = calc
        assert atoms.get_forces().shape == (3, 3)
