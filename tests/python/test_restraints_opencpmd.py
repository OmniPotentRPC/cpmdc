"""Geometric restraints and fixed nuclei on the live OpenCPMD PEF path.

Verifies harmonic restraints (DIST, BEND, DIFFER, RESPOS), fixed atoms and
coordinate masks (FIX ATOM, FIX COORDINATES, FIX ELEMENT, FIX SEQUENCE),
ener_com%erestr export and folding into total energy, analytic vs central
finite-difference force parity, periodic stress suppression under restraints,
FREE ENERGY FUNCTIONAL (cntl%tdiag) parity, host relaxation with fixed nuclei,
warm moves, caller atom-order swaps, and clean teardown back to unconstrained
evaluations. Needs a library linked to OpenCPMD and CPMDC_PSEUDO_DIR; skips
otherwise.
"""

from __future__ import annotations

import ctypes
import math
import os
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest
from cpmdc import Session

ROOT = Path(__file__).resolve().parents[2]
BOHR_PER_ANG = 1.0 / 0.529177210903

# Interleaved caller order [H, O, H] with broken symmetry so all Cartesian
# force components are non-zero before masking; caller (1:H, 2:O, 3:H) maps
# to OpenCPMD (1:H, 2:H, 3:O).
H2O_POS = [
    [3.32, 3.09, 2.64],
    [2.50, 2.50, 2.50],
    [1.74, 3.09, 2.42],
]
H2O_Z = [1, 8, 1]

ISOLATED_DECK = """( functional = "BLYP", cutOffRy = 25.0, task = "gradient",
  multiplicity = 1,
  inputSections = [
    ( cpmd = ( optimizeWavefunction = true, convergenceOrbitals = {target},
        maxIter = 400, directives = [ {cpmd_directives} ] ) ),
    ( dft = ( functional = "BLYP" ) ),
    ( system = ( symmetry = 0, angstrom = true,
        cell = [5.0, 1.0, 1.0, 0.0, 0.0, 0.0],
        directives = [ ( keyword = "POISSON SOLVER HOCKNEY" ) ] ) ),
    ( atoms = ( pseudopotentials = [
        ( element = "H", path = "H_CVB_BLYP.psp", lmax = 0 ),
        ( element = "O", path = "O_MT_BLYP.psp", lmax = 1 )
      ]{atoms_extra} ) ) ] )"""

PERIODIC_DECK = """( functional = "BLYP", cutOffRy = 25.0, task = "gradient",
  multiplicity = 1,
  inputSections = [
    ( cpmd = ( optimizeWavefunction = true, convergenceOrbitals = {target},
        maxIter = 400, directives = [ {cpmd_directives} ] ) ),
    ( dft = ( functional = "BLYP" ) ),
    ( system = ( symmetry = 1, angstrom = true,
        cell = [5.0, 1.0, 1.0, 0.0, 0.0, 0.0] ) ),
    ( atoms = ( pseudopotentials = [
        ( element = "H", path = "H_CVB_BLYP.psp", lmax = 0 ),
        ( element = "O", path = "O_MT_BLYP.psp", lmax = 1 )
      ]{atoms_extra} ) ) ] )"""

CENTER_OFF = '( keyword = "CENTER MOLECULE OFF" )'
FREE_ENERGY = (
    '( keyword = "FREE ENERGY FUNCTIONAL" ), '
    '( keyword = "TEMPERATURE ELECTRON", args = ["1000"] )'
)


class _EnergyComponents(ctypes.Structure):
    _fields_ = [
        ("valid", ctypes.c_int),
        ("etot", ctypes.c_double),
        ("ekin", ctypes.c_double),
        ("epseu", ctypes.c_double),
        ("enl", ctypes.c_double),
        ("eht", ctypes.c_double),
        ("ehep", ctypes.c_double),
        ("ehee", ctypes.c_double),
        ("ehii", ctypes.c_double),
        ("exc", ctypes.c_double),
        ("vxc", ctypes.c_double),
        ("egc", ctypes.c_double),
        ("esr", ctypes.c_double),
        ("eeig", ctypes.c_double),
        ("eband", ctypes.c_double),
        ("entropy", ctypes.c_double),
        ("eself", ctypes.c_double),
        ("ecnstr", ctypes.c_double),
        ("amu", ctypes.c_double),
        ("ebogo", ctypes.c_double),
        ("eext", ctypes.c_double),
        ("etddft", ctypes.c_double),
        ("ehsic", ctypes.c_double),
        ("erestr", ctypes.c_double),
        ("eefield", ctypes.c_double),
    ]


@pytest.fixture(autouse=True)
def _needs_opencpmd(opencpmd):
    if not opencpmd:
        pytest.skip("the reference well has no electrons")
    if not os.environ.get("CPMDC_PSEUDO_DIR"):
        pytest.skip("CPMDC_PSEUDO_DIR is not set")


def _encode(text: str) -> bytes:
    capnp = shutil.which("capnp")
    if capnp is None:
        pytest.skip("put capnp on PATH to encode the deck")
    return subprocess.run(
        [capnp, "encode", str(ROOT / "schema" / "Potentials.capnp"), "CPMDParams"],
        input=text.encode(),
        stdout=subprocess.PIPE,
        check=True,
    ).stdout


def _constraints_directive(lines: list[str]) -> str:
    args = ", ".join(f'"{line}"' for line in [*lines, "END CONSTRAINTS"])
    return f', directives = [ ( keyword = "CONSTRAINTS", args = [ {args} ] ) ]'


def _session(
    *,
    periodic: bool = False,
    cpmd_directives: tuple[str, ...] = (),
    atoms_extra: str = "",
    target: float = 1.0e-7,
) -> Session:
    tmpl = PERIODIC_DECK if periodic else ISOLATED_DECK
    text = tmpl.format(
        target=target,
        cpmd_directives=", ".join((CENTER_OFF, *cpmd_directives)),
        atoms_extra=atoms_extra,
    )
    return Session(_encode(text))


def _energy_components(session: Session) -> _EnergyComponents:
    fn = session._lib.cpmdc_session_last_energy_components
    fn.argtypes = [ctypes.c_void_p, ctypes.POINTER(_EnergyComponents)]
    fn.restype = ctypes.c_int
    out = _EnergyComponents()
    rc = fn(session._handle, ctypes.byref(out))
    assert rc == 0
    assert out.valid != 0
    return out


def _central_fd_forces(
    session: Session,
    positions: list[list[float]],
    numbers: list[int],
    step_ang: float = 1.0e-4,
    cell: list[list[float]] | None = None,
) -> np.ndarray:
    n = len(positions)
    fd = np.zeros((n, 3), dtype=float)
    step_bohr = step_ang * BOHR_PER_ANG
    for i in range(n):
        for k in range(3):
            p_plus = [row[:] for row in positions]
            p_minus = [row[:] for row in positions]
            p_plus[i][k] += step_ang
            p_minus[i][k] -= step_ang
            e_plus = session.energy_forces(p_plus, numbers, cell=cell).energy_h
            e_minus = session.energy_forces(p_minus, numbers, cell=cell).energy_h
            fd[i, k] = -(e_plus - e_minus) / (2.0 * step_bohr)
    return fd


def test_dist_restraint_energy_and_fd_forces():
    # Caller atoms 1 (H) and 2 (O) in interleaved [H, O, H] order.
    r0_ang = 1.10
    k_au = 0.08
    atoms_extra = _constraints_directive(
        [" RESTRAINTS", " 1", f" DIST 1 2 {r0_ang:.6f} {k_au:.6f}"]
    )
    with _session() as ref_session:
        ref = ref_session.energy_forces(H2O_POS, H2O_Z)
        ref_ec = _energy_components(ref_session)
        assert ref_ec.erestr == 0.0

    with _session(atoms_extra=atoms_extra) as session:
        res = session.energy_forces(H2O_POS, H2O_Z)
        ec = _energy_components(session)
        r_ang = math.dist(H2O_POS[0], H2O_POS[1])
        expected_erestr = 0.5 * k_au * ((r_ang - r0_ang) * BOHR_PER_ANG) ** 2
        assert abs(ec.erestr - expected_erestr) < 1.0e-9
        assert abs((res.energy_h - ref.energy_h) - expected_erestr) < 1.0e-6

        fd = _central_fd_forces(session, H2O_POS, H2O_Z)
        analytic = np.asarray(res.forces_h_bohr, dtype=float)
        assert np.max(np.abs(analytic - fd)) < 5.0e-5


def test_bend_and_differ_restraints_fd_forces():
    atoms_extra = _constraints_directive(
        [
            " RESTRAINTS",
            " 2",
            " BEND 1 2 3 95.0 0.05",
            " DIFFER 1 2 3 0.15 0.06",
        ]
    )
    with _session() as ref_session:
        ref = ref_session.energy_forces(H2O_POS, H2O_Z)

    with _session(atoms_extra=atoms_extra) as session:
        res = session.energy_forces(H2O_POS, H2O_Z)
        ec = _energy_components(session)
        assert ec.erestr > 1.0e-4
        assert abs((res.energy_h - ref.energy_h) - ec.erestr) < 1.0e-6

        fd = _central_fd_forces(session, H2O_POS, H2O_Z)
        analytic = np.asarray(res.forces_h_bohr, dtype=float)
        assert np.max(np.abs(analytic - fd)) < 5.0e-5


def test_respos_angstrom_conversion_no_recenter_and_fd_forces():
    # Anchor caller atom 2 (O at [2.5, 2.5, 2.5]) to [2.35, 2.50, 2.50] A.
    # Disables cluster recentering so absolute Cartesian anchor is invariant.
    anchor = [2.35, 2.50, 2.50]
    k_au = 0.08
    atoms_extra = _constraints_directive(
        [
            " RESTRAINTS",
            " 1",
            f" RESPOS 2 {anchor[0]:.6f} {anchor[1]:.6f} {anchor[2]:.6f} 0.0 {k_au:.6f}",
        ]
    )
    with _session(atoms_extra=atoms_extra) as session:
        res = session.energy_forces(H2O_POS, H2O_Z)
        ec = _energy_components(session)
        dr_bohr = math.dist(H2O_POS[1], anchor) * BOHR_PER_ANG
        expected_erestr = 0.5 * k_au * dr_bohr * dr_bohr
        assert abs(ec.erestr - expected_erestr) < 1.0e-9

        fd = _central_fd_forces(session, H2O_POS, H2O_Z)
        analytic = np.asarray(res.forces_h_bohr, dtype=float)
        assert np.max(np.abs(analytic - fd)) < 5.0e-5


def test_periodic_restraint_suppresses_stress_and_matches_erestr():
    cell = [[5.0, 0.0, 0.0], [0.0, 5.0, 0.0], [0.0, 0.0, 5.0]]
    r0_ang = 1.10
    k_au = 0.08
    atoms_extra = _constraints_directive(
        [" RESTRAINTS", " 1", f" DIST 1 2 {r0_ang:.6f} {k_au:.6f}"]
    )
    with _session(periodic=True) as ref_session:
        ref = ref_session.energy_forces(H2O_POS, H2O_Z, cell=cell)
        assert ref.stress_h_bohr3 is not None

    with _session(periodic=True, atoms_extra=atoms_extra) as session:
        res = session.energy_forces(H2O_POS, H2O_Z, cell=cell)
        ec = _energy_components(session)
        r_ang = math.dist(H2O_POS[0], H2O_POS[1])
        expected_erestr = 0.5 * k_au * ((r_ang - r0_ang) * BOHR_PER_ANG) ** 2
        assert abs(ec.erestr - expected_erestr) < 1.0e-9
        assert abs((res.energy_h - ref.energy_h) - expected_erestr) < 1.0e-6
        assert res.stress_h_bohr3 is None


def test_fix_atom_coordinates_element_and_sequence_zero_forces():
    # Structured atoms.constraints FIX ATOM fixing caller atom 2 (O).
    structured_fix = ', constraints = [ ( kind = "FIX ATOM", atoms = [2] ) ]'
    with _session(atoms_extra=structured_fix) as session:
        res = session.energy_forces(H2O_POS, H2O_Z)
        forces = np.asarray(res.forces_h_bohr, dtype=float)
        assert np.all(forces[1] == 0.0)
        assert np.linalg.norm(forces[0]) > 1.0e-4
        assert np.linalg.norm(forces[2]) > 1.0e-4

        # Host steepest-descent smoke: fixed O stays stationary, energy drops.
        pos = np.asarray(H2O_POS, dtype=float)
        e0 = res.energy_h
        f = forces
        for _ in range(3):
            pos = pos + 0.15 * f
            step = session.energy_forces(pos.tolist(), H2O_Z)
            f = np.asarray(step.forces_h_bohr, dtype=float)
            assert np.all(f[1] == 0.0)
        assert np.allclose(pos[1], H2O_POS[1], atol=0.0, rtol=0.0)
        assert step.energy_h < e0

    # FIX COORDINATES: fix x and z of caller atom 2 (O), leave y free.
    fix_coor = _constraints_directive([" FIX COORDINATES", " 1", " 2 0 1 0"])
    with _session(atoms_extra=fix_coor) as session:
        forces = np.asarray(
            session.energy_forces(H2O_POS, H2O_Z).forces_h_bohr, dtype=float
        )
        assert forces[1, 0] == 0.0
        assert forces[1, 2] == 0.0
        assert abs(forces[1, 1]) > 1.0e-4

    # FIX ELEMENT 8 (O) and FIX SEQUENCE 1 2 (H1 and O in interleaved order).
    fix_elem = _constraints_directive([" FIX ELEMENT", " 8"])
    with _session(atoms_extra=fix_elem) as session:
        forces = np.asarray(
            session.energy_forces(H2O_POS, H2O_Z).forces_h_bohr, dtype=float
        )
        assert np.all(forces[1] == 0.0)
        assert np.linalg.norm(forces[0]) > 1.0e-4

    fix_seq = _constraints_directive([" FIX SEQUENCE", " 1 2"])
    with _session(atoms_extra=fix_seq) as session:
        forces = np.asarray(
            session.energy_forces(H2O_POS, H2O_Z).forces_h_bohr, dtype=float
        )
        assert np.all(forces[0] == 0.0)
        assert np.all(forces[1] == 0.0)
        assert np.linalg.norm(forces[2]) > 1.0e-4


def test_free_energy_tdiag_restraint_and_fix_atom():
    r0_ang = 1.10
    k_au = 0.08
    atoms_extra = _constraints_directive(
        [
            " FIX ATOM",
            " 1 3",
            " RESTRAINTS",
            " 1",
            f" DIST 1 2 {r0_ang:.6f} {k_au:.6f}",
        ]
    )
    # OpenCPMD's default FREE ENERGY FUNCTIONAL uses Trotter factorisation
    # (fint1%ttrot=.TRUE., betap=0.001), whose Trotter splitting error makes
    # etot differ from the exact Kohn-Sham Hellmann-Feynman force in updrho
    # by ~1.5e-4 Ha/Bohr regardless of tbogo. FIXRHO UPWFN keeps cntl%tdiag
    # and cntl%tfint active with fint1%ttrot=.FALSE. for strictly variational
    # central finite-difference force verification.
    variational_tdiag = (
        '( keyword = "FIXRHO UPWFN" )',
        '( keyword = "TEMPERATURE ELECTRON", args = ["1000"] )',
    )
    with _session(
        cpmd_directives=variational_tdiag, atoms_extra=atoms_extra
    ) as session:
        res = session.energy_forces(H2O_POS, H2O_Z)
        ec = _energy_components(session)
        r_ang = math.dist(H2O_POS[0], H2O_POS[1])
        expected_erestr = 0.5 * k_au * ((r_ang - r0_ang) * BOHR_PER_ANG) ** 2
        assert abs(ec.erestr - expected_erestr) < 1.0e-9
        forces = np.asarray(res.forces_h_bohr, dtype=float)
        assert np.all(forces[2] == 0.0)
        # FD on free atoms 0 (H) and 1 (O) matches analytic forces.
        step_ang = 1.0e-4
        step_bohr = step_ang * BOHR_PER_ANG
        for i in (0, 1):
            for k in range(3):
                p_plus = [row[:] for row in H2O_POS]
                p_minus = [row[:] for row in H2O_POS]
                p_plus[i][k] += step_ang
                p_minus[i][k] -= step_ang
                e_plus = session.energy_forces(p_plus, H2O_Z).energy_h
                e_minus = session.energy_forces(p_minus, H2O_Z).energy_h
                fd = -(e_plus - e_minus) / (2.0 * step_bohr)
                assert abs(forces[i, k] - fd) < 5.0e-5

    # Default FREE ENERGY FUNCTIONAL (with Bogoliubov correction enabled) also
    # adds the exact analytic harmonic restraint force and masks atom 3.
    with _session(cpmd_directives=(FREE_ENERGY,)) as ref_session:
        ref = ref_session.energy_forces(H2O_POS, H2O_Z)
        ref_forces = np.asarray(ref.forces_h_bohr, dtype=float)
    with _session(cpmd_directives=(FREE_ENERGY,), atoms_extra=atoms_extra) as session:
        res = session.energy_forces(H2O_POS, H2O_Z)
        ec = _energy_components(session)
        r_ang = math.dist(H2O_POS[0], H2O_POS[1])
        expected_erestr = 0.5 * k_au * ((r_ang - r0_ang) * BOHR_PER_ANG) ** 2
        assert abs(ec.erestr - expected_erestr) < 1.0e-9
        assert abs((res.energy_h - ref.energy_h) - expected_erestr) < 1.0e-5
        forces = np.asarray(res.forces_h_bohr, dtype=float)
        assert np.all(forces[2] == 0.0)
        d_bohr = (
            np.asarray(H2O_POS[0], dtype=float) - np.asarray(H2O_POS[1], dtype=float)
        ) * BOHR_PER_ANG
        r_bohr = float(np.linalg.norm(d_bohr))
        f_restr_0 = -k_au * (r_bohr - r0_ang * BOHR_PER_ANG) * (d_bohr / r_bohr)
        assert np.max(np.abs((forces[0] - ref_forces[0]) - f_restr_0)) < 1.0e-5
        assert np.max(np.abs((forces[1] - ref_forces[1]) + f_restr_0)) < 1.0e-5


def test_warm_move_order_swap_and_teardown_reset():
    r0_ang = 1.10
    k_au = 0.08
    atoms_extra = _constraints_directive(
        [
            " FIX ATOM",
            " 1 2",
            " RESTRAINTS",
            " 1",
            f" DIST 1 2 {r0_ang:.6f} {k_au:.6f}",
        ]
    )
    moved = [row[:] for row in H2O_POS]
    moved[0][0] += 0.05

    with _session(atoms_extra=atoms_extra) as session:
        session.energy_forces(H2O_POS, H2O_Z)
        # Warm move in same caller order keeps restraint and fix active.
        warm = session.energy_forces(moved, H2O_Z)
        ec_warm = _energy_components(session)
        r_moved = math.dist(moved[0], moved[1])
        expected_warm = 0.5 * k_au * ((r_moved - r0_ang) * BOHR_PER_ANG) ** 2
        assert abs(ec_warm.erestr - expected_warm) < 1.0e-9
        assert np.all(np.asarray(warm.forces_h_bohr)[1] == 0.0)

        # Swap caller atom order [H, O, H] -> [O, H, H]: forces cold setup so
        # FIX ATOM 2 now fixes caller atom 2 (first H, index 1).
        swapped_pos = [H2O_POS[1], H2O_POS[0], H2O_POS[2]]
        swapped_z = [8, 1, 1]
        swapped = session.energy_forces(swapped_pos, swapped_z)
        swapped_f = np.asarray(swapped.forces_h_bohr, dtype=float)
        assert np.all(swapped_f[1] == 0.0)
        assert np.linalg.norm(swapped_f[0]) > 1.0e-4

    # Subsequent unconstrained session must see clean teardown (erestr == 0, no
    # leftover lskcor fixing).
    with _session() as clean_session:
        clean = clean_session.energy_forces(H2O_POS, H2O_Z)
        ec_clean = _energy_components(clean_session)
        assert ec_clean.erestr == 0.0
        clean_f = np.asarray(clean.forces_h_bohr, dtype=float)
        assert np.linalg.norm(clean_f[1]) > 1.0e-4
