"""The spin multiplicity against the electron count of the pseudopotentials.

CPMD fills the orbitals from both. An odd count in a restricted singlet gave
the energy of a half-filled orbital, and more unpaired electrons than
electrons wrote outside the occupation array. Both are refused before the
SCF. These cases need a library linked to OpenCPMD and ``CPMDC_PSEUDO_DIR``;
they skip otherwise.
"""

from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path

import pytest

from cpmdc import CPMDCInvalidArgument, Session

ROOT = Path(__file__).resolve().parents[2]
ATOM = [[3.0, 3.0, 3.0]]
MOLECULE = [[3.0, 3.0, 2.6], [3.0, 3.0, 3.4]]
DECK = """( functional = "BLYP", cutOffRy = 30.0, charge = {charge},
  multiplicity = {multiplicity}, task = "gradient",
  inputSections = [
    ( cpmd = ( optimizeWavefunction = true, convergenceOrbitals = 1.0e-6,
        directives = [ ( keyword = "CENTER MOLECULE OFF", args = [] ) ] ) ),
    ( dft = ( functional = "BLYP", lsd = {lsd} ) ),
    ( system = ( symmetry = 0, angstrom = true,
        cell = [6.0, 1.0, 1.0, 0.0, 0.0, 0.0],
        directives = [ ( keyword = "POISSON SOLVER HOCKNEY", args = [] ) ] ) ),
    ( atoms = ( pseudopotentials = [
        ( element = "H", path = "H_CVB_BLYP.psp", lmax = 0 ) ] ) ) ] )"""


@pytest.fixture(autouse=True)
def _needs_opencpmd(opencpmd):
    if not opencpmd:
        pytest.skip("the reference well has no electrons")
    if not os.environ.get("CPMDC_PSEUDO_DIR"):
        pytest.skip("CPMDC_PSEUDO_DIR is not set")


def _hydrogen(charge: int = 0, multiplicity: int = 1, lsd: bool = False) -> bytes:
    capnp = shutil.which("capnp")
    if capnp is None:
        pytest.skip("put capnp on PATH to encode the hydrogen deck")
    text = DECK.format(charge=charge, multiplicity=multiplicity, lsd=str(lsd).lower())
    return subprocess.run(
        [capnp, "encode", str(ROOT / "schema" / "Potentials.capnp"), "CPMDParams"],
        input=text.encode(),
        stdout=subprocess.PIPE,
        check=True,
    ).stdout


def _energy(params: bytes, positions) -> float:
    with Session(params) as session:
        return session.energy_forces(positions, [1] * len(positions)).energy_h


@pytest.mark.parametrize("call", ["energy_forces", "hessian", "polarizability"])
@pytest.mark.parametrize(
    ("positions", "charge", "multiplicity", "reason"),
    [
        (ATOM, 0, 1, "multiplicity 1: .* charge 0 leave 1 electron, and an odd count"),
        (ATOM, 0, 3, "multiplicity 3: it needs 2 unpaired electrons, .* leave 1$"),
        (ATOM, 2, 1, "charge 2 removes more electrons than the pseudopotentials have"),
        (MOLECULE, 1, 1, "multiplicity 1: .* charge 1 leave 1 electron, and an odd count"),
        (MOLECULE, 0, 2, "multiplicity 2: .* leave 2 electrons, and an even count"),
        (MOLECULE, 0, 5, "multiplicity 5: it needs 4 unpaired electrons, .* leave 2$"),
    ],
)
def test_impossible_state_is_refused(call, positions, charge, multiplicity, reason):
    params = _hydrogen(charge, multiplicity)
    with Session(params) as session, pytest.raises(CPMDCInvalidArgument, match=reason):
        getattr(session, call)(positions, [1] * len(positions))


def test_a_refusal_leaves_the_next_evaluation_alone():
    singlet = _energy(_hydrogen(), MOLECULE)
    with pytest.raises(CPMDCInvalidArgument):
        _energy(_hydrogen(multiplicity=5), MOLECULE)
    assert abs(_energy(_hydrogen(), MOLECULE) - singlet) < 1.0e-7
    assert -1.3 < singlet < -1.0


def test_lsd_without_a_multiplicity_takes_the_doublet():
    doublet = _energy(_hydrogen(multiplicity=2), ATOM)
    assert abs(_energy(_hydrogen(lsd=True), ATOM) - doublet) < 1.0e-7


def test_no_electrons_is_a_singlet():
    assert abs(_energy(_hydrogen(charge=1), ATOM)) < 1.0e-6
