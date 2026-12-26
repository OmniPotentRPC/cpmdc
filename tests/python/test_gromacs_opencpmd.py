"""The stress and forces of libcpmdc_gromacs with OpenCPMD as the QM engine.

These cases need ``libcpmdc_gromacs`` linked to an OpenCPMD build of cpmdc
(``CPMDC_GROMACS_LIB``), ``capnp`` to encode the decks with a tight SCF, and
``CPMDC_PSEUDO_DIR``; they skip otherwise. The reference is a central
difference of the library's own energy, under strains of the cell (ASE's) or
displacements of one atom, as in the reference-evaluator cases of
``test_gromacs.py`` and ``test_gromacs_links.py``.
"""

from __future__ import annotations

import ctypes
import os
import re
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest
from ase import Atoms
from conftest import ROOT
from cpmdc import BOHR_TO_ANGSTROM, ConstantCutoff
from cpmdc.ase import CPMDCCalculator
from cpmdc.gromacs import BOHR_TO_NM, qmi_input
from test_gromacs import (
    LIB,
    MECHANICAL_TRICLINIC_NM,
    QM_CHARGES,
    QMMM_BOX_NM,
    QMMM_NM,
    Shim,
    ShimCalculator,
    ase_stress,
    gc,
    numerical_stress,
    setup_env,
)
from test_gromacs_links import LINK_BOX_NM, LINK_NM, LINK_SYMBOLS


# The libcpmdc that libcpmdc_gromacs links, which Meson builds and installs
# beside it; CPMDCCalculator would otherwise search CPMDC_LIBRARY and build/.
CPMDC_LIB = Path(LIB).parent / "libcpmdc.so" if LIB else None


def opencpmd_problem() -> str | None:
    if LIB is None:
        return "libcpmdc_gromacs is not built"
    if not ctypes.CDLL(str(LIB)).cpmdc_available():
        return f"{LIB} is not linked to OpenCPMD"
    if not CPMDC_LIB.is_file():
        return f"no libcpmdc beside {LIB}"
    if shutil.which("capnp") is None:
        return "capnp is not on PATH"
    if not os.environ.get("CPMDC_PSEUDO_DIR"):
        return "CPMDC_PSEUDO_DIR is not set"
    return None


PROBLEM = opencpmd_problem()
pytestmark = pytest.mark.skipif(PROBLEM is not None, reason=PROBLEM or "")

CONVERGENCE = 1e-8
# Each cell is a new setup at the deck's cutoff, so a plane wave that the
# strain takes across the cutoff changes the basis, and the energy, in a
# step; OpenCPMD's stress is the derivative at a fixed basis. A strain of
# 1e-6 crosses none in these cells (1e-4 does in the triclinic one). The
# cluster cell does not change; there the error of the difference goes as
# the strain squared and is up to 1.2e-5 of the stress at 1e-5.
PERIODIC_STRAIN = 1e-6
CLUSTER_STRAIN = 1e-5
WATER_NM = np.array([[0.50, 0.50, 0.51173], [0.50, 0.57572, 0.45308], [0.50, 0.42428, 0.45308]])
CUBE_NM = np.eye(3)
TRICLINIC_NM = np.array([[1.0, 0.0, 0.0], [0.13, 0.94, 0.0], [-0.075, 0.1, 1.04]])


def tight(source: str, tmp: Path, constant_cutoff: tuple[float, float, float] | None = None,
          charge: int = 0, convergence: float = CONVERGENCE) -> Path:
    """The message with a tight SCF, and system.constantCutoff = [A, sigma, E0] when given."""
    text = (ROOT / "tests" / source).read_text()
    text = text.replace("charge = 0,", f"charge = {charge},")
    text = re.sub(r"convergenceOrbitals = [0-9.eE+-]+", f"convergenceOrbitals = {convergence:g}", text)
    text = re.sub(r"maxStep = \d+", "maxStep = 300", text)
    text = re.sub(r"maxIter = \d+", "maxIter = 300", text)
    if constant_cutoff is not None:
        text = re.sub(r"(cell = \[[^\]]*\])", r"\1, constantCutoff = [%r, %r, %r]" % constant_cutoff, text)
    target = tmp / (Path(source).stem + ".bin")
    target.write_bytes(subprocess.run(
        ["capnp", "encode", str(ROOT / "schema" / "Potentials.capnp"), "CPMDParams"],
        input=text.encode(), stdout=subprocess.PIPE, check=True,
    ).stdout)
    return target


@pytest.fixture(scope="module")
def cluster_params(tmp_path_factory):
    return tight("water_blyp_params.capnp.txt", tmp_path_factory.mktemp("cluster"))


@pytest.fixture(scope="module")
def periodic_params(tmp_path_factory):
    return tight("water_blyp_periodic_params.capnp.txt", tmp_path_factory.mktemp("periodic"))


# A, sigma, and E0 in Ry, the order of system.constantCutoff.
CONSTANT_CUTOFF = (2000.0, 3.0, 30.0)


@pytest.fixture(scope="module")
def constant_cutoff_params(tmp_path_factory):
    return tight("water_blyp_periodic_params.capnp.txt", tmp_path_factory.mktemp("constant-cutoff"),
                 CONSTANT_CUTOFF)


def shim_and_strain_stress(inp: Path, out: Path, symbols: str, x_nm, box_nm, strain):
    """cp2k_get_stress_tensor and ASE's numerical stress of the same library, eV/Angstrom^3."""
    shim = Shim(inp, out)
    x = np.asarray(x_nm) / BOHR_TO_NM
    rows = np.asarray(box_nm) / BOHR_TO_NM
    shim.step(x, rows)
    stress, available = shim.stress()
    assert available == 1
    atoms = Atoms(symbols, positions=x * BOHR_TO_ANGSTROM, cell=rows * BOHR_TO_ANGSTROM, pbc=True)
    atoms.calc = ShimCalculator(shim)
    numeric = numerical_stress(atoms, eps=strain)
    shim.close()
    return ase_stress(stress), numeric


@pytest.mark.parametrize("box", [CUBE_NM, TRICLINIC_NM], ids=["cube", "triclinic"])
def test_opencpmd_whole_system_stress_matches_ase(box, periodic_params, tmp_path):
    """CELL PERIODIC: OpenCPMD's stress tensor, through the drop-in."""
    inp = setup_env(tmp_path, qmi_input(periodic_params), "OHH", [True] * 3, [0.0] * 3, WATER_NM)
    ours, numeric = shim_and_strain_stress(inp, tmp_path / "sys.out", "OHH", WATER_NM, box,
                                           PERIODIC_STRAIN)
    atoms = Atoms("OHH", positions=WATER_NM * 10.0, cell=box * 10.0, pbc=True)
    with CPMDCCalculator(periodic_params, library=CPMDC_LIB) as calc:
        atoms.calc = calc
        analytic = atoms.get_stress(voigt=False)
    scale = np.abs(numeric).max()
    np.testing.assert_allclose(ours, analytic, rtol=0, atol=1e-7 * scale)
    # At a strain of 1e-6 the difference resolves 1e-12 Hartree of energy,
    # which is the SCF's reproducibility: the cube is 1.5e-6 of the stress off.
    np.testing.assert_allclose(ours, numeric, rtol=0, atol=3e-6 * scale)


def test_opencpmd_constant_cutoff_stress_matches_ase(constant_cutoff_params, periodic_params, tmp_path):
    """system.constantCutoff through the drop-in: the stress GROMACS couples to.

    It is the stress of CPMDCCalculator with the same functional from its
    constant_cutoff keyword, and lies far from the fixed-basis stress of the
    plain deck, which carries the Pulay stress.
    """
    inp = setup_env(tmp_path, qmi_input(constant_cutoff_params), "OHH", [True] * 3, [0.0] * 3, WATER_NM)
    shim = Shim(inp, tmp_path / "sys.out")
    shim.step(WATER_NM / BOHR_TO_NM, CUBE_NM / BOHR_TO_NM)
    stress, available = shim.stress()
    shim.close()
    assert available == 1
    ours = ase_stress(stress)
    height, width, cutoff = CONSTANT_CUTOFF
    atoms = Atoms("OHH", positions=WATER_NM * 10.0, cell=CUBE_NM * 10.0, pbc=True)
    with CPMDCCalculator(periodic_params, library=CPMDC_LIB,
                         constant_cutoff=ConstantCutoff(cutoff, height_ry=height, width_ry=width)) as calc:
        atoms.calc = calc
        corrected = atoms.get_stress(voigt=False)
    with CPMDCCalculator(periodic_params, library=CPMDC_LIB) as calc:
        atoms.calc = calc
        fixed = atoms.get_stress(voigt=False)
    np.testing.assert_allclose(ours, corrected, rtol=0, atol=1e-7 * np.abs(corrected).max())
    assert np.trace(fixed - ours) / 3.0 > 1e-2


@pytest.mark.parametrize("box", [QMMM_BOX_NM, MECHANICAL_TRICLINIC_NM], ids=["cube", "triclinic"])
def test_opencpmd_qmmm_stress_matches_ase(box, cluster_params, tmp_path):
    """CELL NONE, mechanical embedding: sum x (x) f of the Hockney cluster and the Ewald term.

    The QM water sits at the centre of the deck's 10 Angstrom cluster box.
    """
    x_nm = QMMM_NM + 0.5
    qmi = qmi_input(cluster_params, embedding="MECHANICAL", qm_charges=QM_CHARGES, ewald_rcut=0.7,
                    ewald_precision=1e-12)
    inp = setup_env(tmp_path, qmi, "OHH" * 4, [True] * 3 + [False] * 9,
                    [0.0] * 3 + [gc.TIP3P[s] for s in "OHH" * 3], x_nm)
    ours, numeric = shim_and_strain_stress(inp, tmp_path / "sys.out", "OHH" * 4, x_nm, box,
                                           CLUSTER_STRAIN)
    scale = np.abs(numeric).max()
    np.testing.assert_allclose(ours, numeric, rtol=0, atol=3e-5 * scale)
    assert "backend opencpmd" in (tmp_path / "sys.out").read_text()


# An SCF at 1e-5 leaves errors in the energy that a displacement of 1e-4 Bohr
# turns into 1e-6 Hartree/Bohr and more. At a 1e-7 orbital gradient and 1e-3
# Bohr, force and difference agree within 2e-7 Hartree/Bohr, most of which is
# the third derivative of the energy. The last digit of CONVERGENCE would
# take two to four times as long and change nothing here.
FORCE_CONVERGENCE = 1e-7
DISPLACEMENT_BOHR = 1e-3
FORCE_TOLERANCE = 5e-7


@pytest.fixture(scope="module")
def force_params(tmp_path_factory):
    return tight("water_blyp_params.capnp.txt", tmp_path_factory.mktemp("force"),
                 convergence=FORCE_CONVERGENCE)


@pytest.fixture(scope="module")
def capped_force_params(tmp_path_factory):
    """The capped QM water is H3O+; see capped_params of test_gromacs.py."""
    return tight("water_blyp_params.capnp.txt", tmp_path_factory.mktemp("capped"), charge=1,
                 convergence=FORCE_CONVERGENCE)


def assert_forces_are_the_gradient(inp: Path, out: Path, x_nm, box_nm, picks) -> None:
    """The forces of one force environment against differences of its energy."""
    x = np.asarray(x_nm) / BOHR_TO_NM
    rows = np.asarray(box_nm) / BOHR_TO_NM
    shim = Shim(inp, out)
    _, forces = shim.step(x, rows)
    for atom, axis in picks:
        energies = []
        for sign in (1, -1):
            moved = x.copy()
            moved[atom, axis] += sign * DISPLACEMENT_BOHR
            energies.append(shim.step(moved, rows)[0])
        slope = (energies[0] - energies[1]) / (2 * DISPLACEMENT_BOHR)
        assert forces[atom, axis] == pytest.approx(-slope, rel=0, abs=FORCE_TOLERANCE), (atom, axis)
        assert abs(slope) > 20 * FORCE_TOLERANCE, (atom, axis)
    shim.close()
    assert "backend opencpmd" in out.read_text()


@pytest.mark.parametrize(
    "options",
    [
        {"embedding": "MECHANICAL", "qm_charges": QM_CHARGES, "epsilon_r": 3.25},
        {"embedding": "ELECTROSTATIC", "cell": "NONE", "mm_width": 0.025, "epsilon_r": 3.25},
    ],
    ids=["mechanical", "electrostatic"],
)
def test_opencpmd_embedding_forces_are_the_gradient(options, force_params, tmp_path):
    """Forces on QM and MM atoms are -dE/dx, with EPSILON_R.

    In the 1.7 nm box no MM atom is half a box from the QM oxygen, where a
    displacement changes its nearest image and the energy jumps.
    """
    inp = setup_env(tmp_path, qmi_input(force_params, **options), "OHH" * 4,
                    [True] * 3 + [False] * 9, [0.0] * 3 + [gc.TIP3P[s] for s in "OHH" * 3], QMMM_NM)
    assert_forces_are_the_gradient(inp, tmp_path / "sys.out", QMMM_NM, np.eye(3) * 1.7,
                                   [(0, 0), (2, 1), (4, 2)])


def test_opencpmd_link_forces_are_the_gradient(capped_force_params, tmp_path):
    """The force on the link hydrogen reaches both atoms of the cut bond."""
    qmi = qmi_input(capped_force_params, charge=1, embedding="NONE", links=[(1, 4)])
    inp = setup_env(tmp_path, qmi, LINK_SYMBOLS, [True] * 3 + [False] * 6, [0.0] * 9, LINK_NM)
    assert_forces_are_the_gradient(inp, tmp_path / "sys.out", LINK_NM, LINK_BOX_NM,
                                   [(0, 0), (1, 1), (3, 0), (3, 1)])
