"""Decks that diagonalize the Hamiltonian: free energies and fixed density.

At 1000 K neither H2 nor water has thermally excited electrons, so the free
energy is the energy of the filled orbitals and a deck without ``FREE ENERGY
FUNCTIONAL`` gives the reference. H2 has local pseudopotentials only, which
divided by zero in ``calc_alm``. The H atom has a spin channel without
electrons, where ``adjmu`` allowed no error at all. In a Krylov subspace of 16,
``krylov_ref`` turned the energy into NaN and the process ended. These cases
need a library linked to OpenCPMD and ``CPMDC_PSEUDO_DIR``; they skip otherwise.
"""

from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path

import pytest

from cpmdc import Session

ROOT = Path(__file__).resolve().parents[2]
SYSTEMS = {
    "H2": ([[2.5, 2.5, 2.1], [2.5, 2.5, 2.9]], [1, 1]),
    "H": ([[2.5, 2.5, 2.5]], [1]),
    "H2O": ([[2.5, 2.5, 2.5], [3.26, 3.09, 2.5], [1.74, 3.09, 2.5]], [8, 1, 1]),
}
PSEUDOPOTENTIALS = {
    "H2": '( element = "H", path = "H_CVB_BLYP.psp", lmax = 0 )',
    "H": '( element = "H", path = "H_CVB_BLYP.psp", lmax = 0 )',
    "H2O": '( element = "O", path = "O_MT_BLYP.psp", lmax = 1 ), '
    '( element = "H", path = "H_CVB_BLYP.psp", lmax = 0 )',
}
DECK = """( functional = "BLYP", cutOffRy = 25.0, task = "gradient",
  multiplicity = {multiplicity},
  inputSections = [
    ( cpmd = ( optimizeWavefunction = true, convergenceOrbitals = {target},
        maxIter = 400, directives = [ {directives} ] ) ),
    ( dft = ( functional = "BLYP" ) ),
    ( system = ( symmetry = 0, angstrom = true,
        cell = [5.0, 1.0, 1.0, 0.0, 0.0, 0.0],
        directives = [ ( keyword = "POISSON SOLVER HOCKNEY" ) ] ) ),
    ( atoms = ( pseudopotentials = [ {pseudopotentials} ] ) ) ] )"""
CENTER_OFF = '( keyword = "CENTER MOLECULE OFF" )'
FREE_ENERGY = (
    '( keyword = "FREE ENERGY FUNCTIONAL" ), '
    '( keyword = "TEMPERATURE ELECTRON", args = ["1000"] )'
)


@pytest.fixture(autouse=True)
def _needs_opencpmd(opencpmd):
    if not opencpmd:
        pytest.skip("the reference well has no electrons")
    if not os.environ.get("CPMDC_PSEUDO_DIR"):
        pytest.skip("CPMDC_PSEUDO_DIR is not set")


def _session(system: str, *directives: str, target: float = 1.0e-6) -> Session:
    capnp = shutil.which("capnp")
    if capnp is None:
        pytest.skip("put capnp on PATH to encode the deck")
    text = DECK.format(
        target=target,
        multiplicity=2 if system == "H" else 1,
        directives=", ".join((CENTER_OFF, *directives)),
        pseudopotentials=PSEUDOPOTENTIALS[system],
    )
    params = subprocess.run(
        [capnp, "encode", str(ROOT / "schema" / "Potentials.capnp"), "CPMDParams"],
        input=text.encode(),
        stdout=subprocess.PIPE,
        check=True,
    ).stdout
    return Session(params)


def _energy(system: str, *directives: str, target: float = 1.0e-6) -> float:
    with _session(system, *directives, target=target) as session:
        return session.energy_forces(*SYSTEMS[system]).energy_h


@pytest.mark.parametrize("system", ["H", "H2", "H2O"])
def test_free_energy_functional_matches_the_filled_orbitals(system):
    assert abs(_energy(system, FREE_ENERGY) - _energy(system)) < 1.0e-4


def test_a_long_krylov_subspace_keeps_the_energy_finite():
    # Iterations, Krylov subspace, block size, and largest residual norm squared.
    long_subspace = (
        '( keyword = "LANCZOS PARAMETERS N=1", args = ["100 16 24 1.D-17"] )'
    )
    energy = _energy("H2O", FREE_ENERGY, long_subspace)
    assert abs(energy - _energy("H2O")) < 1.0e-4


def test_the_next_call_starts_from_the_stored_orbitals():
    positions, numbers = SYSTEMS["H2"]
    moved = [[x, y, z + 0.02 * i] for i, (x, y, z) in enumerate(positions)]
    with _session("H2", FREE_ENERGY) as session:
        session.energy_forces(positions, numbers)
        warm = session.energy_forces(moved, numbers).energy_h
    with _session("H2") as session:
        assert abs(session.energy_forces(moved, numbers).energy_h - warm) < 1.0e-4


def test_fixed_density_optimization_has_eigenvalues():
    fixed = _energy("H2", '( keyword = "FIXRHO UPWFN" )', target=1.0e-4)
    assert abs(fixed - _energy("H2")) < 1.0e-4
