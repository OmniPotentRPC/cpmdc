"""Native OpenCPMD empirical, Wannier, and DCACP van der Waals forces on PEF.

Verifies the three dispersion families that OpenCPMD computes in-process on
the embedded potential-energy/force path:

1. Empirical Grimme DFT-D2, DFT-D3 (zero damping), and DFT-D3(BJ) via typed
   ``vdwParams`` and ``PotentialConfig`` common-overlay lowering, including
   attractive intermolecular force shifts, stress shifts, and central
   finite-difference force agreement.
2. Wavefunction ``VDW WANNIER`` (Ambrosetti-Silvestrelli) forces, warm-start
   Wannier-center refresh across moved geometries (matching a cold session),
   and zero scratch/Wannier file leaks into the host working directory.
3. Dispersion-corrected atom-centered potentials (``DCACP``) on BLYP numerical
   Kleinman-Bylander pseudopotentials, followed by full teardown invariance
   back to a non-dispersion baseline and a post-DFT-D3 analytic Hessian call
   confirming ``tdftd3`` is cleared.
4. ``updrho`` diagonalization paths: ``FREE ENERGY FUNCTIONAL`` with DFT-D3(BJ)
   matches ground-state dispersion, ``LANCZOS DIAGONALIZATION`` with
   ``VDW WANNIER`` produces momentum-conserving forces, and
   ``FREE ENERGY FUNCTIONAL`` with ``VDW WANNIER`` is cleanly refused before
   ``localize`` can mix occupied and empty orbitals.
"""

from __future__ import annotations

import ctypes
import os
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest
from cpmdc import BOHR_TO_ANGSTROM, CPMDCError, Session, _load, find_library

ROOT = Path(__file__).resolve().parents[2]
SCHEMA = ROOT / "schema" / "Potentials.capnp"

CELL_ANG = 8.0
DIMER_NUMBERS = [8, 1, 1, 8, 1, 1]
DIMER_POS = [
    [2.40, 4.00, 4.00],
    [1.81, 4.76, 4.00],
    [1.81, 3.24, 4.00],
    [5.40, 4.00, 4.00],
    [5.99, 4.00, 4.76],
    [5.99, 4.00, 3.24],
]

H2_NUMBERS = [1, 1]
H2_POS = [[2.50, 2.50, 2.13], [2.50, 2.50, 2.87]]

PP_WATER = (
    '( element = "O", path = "O_MT_BLYP.psp", lmax = 1 ), '
    '( element = "H", path = "H_CVB_BLYP.psp", lmax = 0 )'
)
PP_WATER_KB = (
    '( element = "O", path = "O_MT_BLYP.psp", lmax = 1, kleinmanBylander = true ), '
    '( element = "H", path = "H_MT_BLYP.psp", lmax = 0, kleinmanBylander = true )'
)
PP_H = '( element = "H", path = "H_CVB_BLYP.psp", lmax = 0 )'

FREE_ENERGY = (
    '( keyword = "FREE ENERGY FUNCTIONAL" ), '
    '( keyword = "TEMPERATURE ELECTRON", args = ["1000"] )'
)


@pytest.fixture(autouse=True)
def _needs_pseudo():
    if not os.environ.get("CPMDC_PSEUDO_DIR"):
        pytest.skip("CPMDC_PSEUDO_DIR is not set")


def _encode(struct_name: str, text: str) -> bytes:
    capnp = shutil.which("capnp")
    if capnp is None:
        pytest.skip("put capnp on PATH to encode the deck")
    return subprocess.run(
        [capnp, "encode", str(SCHEMA), struct_name],
        input=text.encode("utf-8"),
        stdout=subprocess.PIPE,
        check=True,
    ).stdout


def _dimer_params(
    *,
    cpmd_extra: str = "",
    cpmd_directives: str = "",
    extra_section: str = "",
    pseudopotentials: str = PP_WATER,
    target: float = 1.0e-7,
) -> bytes:
    directives_field = (
        f", directives = [ {cpmd_directives} ]" if cpmd_directives else ""
    )
    cpmd_fields = f", {cpmd_extra}" if cpmd_extra else ""
    extra = f",\n    {extra_section}" if extra_section else ""
    text = f"""( functional = "BLYP", cutOffRy = 25.0, task = "gradient",
  inputSections = [
    ( cpmd = ( optimizeWavefunction = true, convergenceOrbitals = {target},
        maxIter = 400{cpmd_fields}{directives_field} ) ),
    ( dft = ( functional = "BLYP" ) ),
    ( system = ( symmetry = 1, angstrom = true,
        cell = [{CELL_ANG}, 1.0, 1.0, 0.0, 0.0, 0.0] ) ),
    ( atoms = ( pseudopotentials = [ {pseudopotentials} ] ) ){extra}
  ] )"""
    return _encode("CPMDParams", text)


def _h2_isolated_params() -> bytes:
    text = f"""( functional = "BLYP", cutOffRy = 25.0, task = "gradient",
  inputSections = [
    ( cpmd = ( optimizeWavefunction = true, convergenceOrbitals = 1.0e-7,
        maxIter = 400,
        directives = [ ( keyword = "CENTER MOLECULE OFF" ) ] ) ),
    ( dft = ( functional = "BLYP" ) ),
    ( system = ( symmetry = 0, angstrom = true,
        cell = [5.0, 1.0, 1.0, 0.0, 0.0, 0.0],
        directives = [ ( keyword = "POISSON SOLVER HOCKNEY" ) ] ) ),
    ( atoms = ( pseudopotentials = [ {PP_H} ] ) )
  ] )"""
    return _encode("CPMDParams", text)


def _eval_dimer(params: bytes, positions=DIMER_POS):
    with Session(params) as session:
        return session.energy_forces(positions, DIMER_NUMBERS)


def _eval_from_config_periodic(
    config_bytes: bytes, positions, numbers, cell_ang: float
):
    lib = _load(find_library())
    lib.cpmdc_session_create_from_config.argtypes = [ctypes.c_void_p, ctypes.c_size_t]
    lib.cpmdc_session_create_from_config.restype = ctypes.c_void_p
    buf = ctypes.create_string_buffer(config_bytes, len(config_bytes))
    handle = lib.cpmdc_session_create_from_config(buf, len(config_bytes))
    assert handle, lib.cpmdc_last_error().decode("utf-8", "replace")
    try:
        n = len(numbers)
        pos_bohr = [c / BOHR_TO_ANGSTROM for row in positions for c in row]
        pos_arr = (ctypes.c_double * (3 * n))(*pos_bohr)
        num_arr = (ctypes.c_int * n)(*numbers)
        a_bohr = cell_ang / BOHR_TO_ANGSTROM
        cell_arr = (ctypes.c_double * 9)(
            a_bohr,
            0.0,
            0.0,
            0.0,
            a_bohr,
            0.0,
            0.0,
            0.0,
            a_bohr,
        )
        energy = ctypes.c_double(0.0)
        frc_arr = (ctypes.c_double * (3 * n))()
        vir_arr = (ctypes.c_double * 9)()
        rc = lib.cpmdc_session_calculate_au(
            handle,
            n,
            pos_arr,
            num_arr,
            cell_arr,
            ctypes.byref(energy),
            frc_arr,
            vir_arr,
        )
        assert rc == 0, lib.cpmdc_last_error().decode("utf-8", "replace")
        forces = np.asarray([frc_arr[i] for i in range(3 * n)]).reshape(n, 3)
        return float(energy.value), forces
    finally:
        lib.cpmdc_session_destroy(handle)


@pytest.mark.cpmd_backend(
    "opencpmd", reason="the reference well has no dispersion model"
)
def test_empirical_dft_d2_d3_d3bj_forces_stress_and_fd(cpmd_backend):
    assert cpmd_backend == "opencpmd"
    base = _eval_dimer(_dimer_params())
    d2_section = '( vdwParams = ( empiricalCorrection = true, grimme = "D2" ) )'
    d3_section = '( vdwParams = ( empiricalCorrection = true, grimme = "D3" ) )'
    d2 = _eval_dimer(_dimer_params(extra_section=d2_section))
    d3 = _eval_dimer(_dimer_params(extra_section=d3_section))
    d3bj_params = _dimer_params(
        extra_section='( vdwParams = ( empiricalCorrection = true, grimme = "D3BJ" ) )'
    )
    d3bj = _eval_dimer(d3bj_params)

    base_f = np.asarray(base.forces_h_bohr)
    base_s = np.asarray(base.stress_h_bohr3)
    for label, ev in (("D2", d2), ("D3", d3), ("D3BJ", d3bj)):
        assert ev.energy_h < base.energy_h - 4.0e-4, label
        df = np.asarray(ev.forces_h_bohr) - base_f
        # Molecule A sits at x = 2.4 A, molecule B at x = 5.4 A in an 8 A box:
        # dispersion pulls A along +x and B along -x.
        assert df[:3, 0].sum() > 1.0e-4, label
        assert df[3:, 0].sum() < -1.0e-4, label
        np.testing.assert_allclose(df.sum(axis=0), 0.0, atol=1.0e-8, err_msg=label)
        assert ev.stress_h_bohr3 is not None, label
        assert np.max(np.abs(np.asarray(ev.stress_h_bohr3) - base_s)) > 5.0e-7, label

    # D2, D3 (zero damping), and D3(BJ) are distinct parametrizations.
    assert abs(d2.energy_h - d3.energy_h) > 2.0e-5
    assert abs(d3.energy_h - d3bj.energy_h) > 2.0e-5
    assert abs(d2.energy_h - d3bj.energy_h) > 2.0e-5

    # Central finite-difference check on oxygen 0 x-force for D3 and D3(BJ).
    step_ang = 0.005
    step_bohr = step_ang / BOHR_TO_ANGSTROM
    pos_p = [list(r) for r in DIMER_POS]
    pos_m = [list(r) for r in DIMER_POS]
    pos_p[0][0] += step_ang
    pos_m[0][0] -= step_ang
    d3_params = _dimer_params(extra_section=d3_section)
    for label, params, ev in (("D3", d3_params, d3), ("D3BJ", d3bj_params, d3bj)):
        with Session(params) as session:
            e_p = session.energy_forces(pos_p, DIMER_NUMBERS).energy_h
            e_m = session.energy_forces(pos_m, DIMER_NUMBERS).energy_h
        fd_fx = -(e_p - e_m) / (2.0 * step_bohr)
        assert abs(ev.forces_h_bohr[0][0] - fd_fx) < 2.0e-4, label


@pytest.mark.cpmd_backend(
    "opencpmd", reason="the reference well has no dispersion model"
)
def test_potential_config_common_overlay_d3bj_matches_vdw_params(cpmd_backend):
    assert cpmd_backend == "opencpmd"
    d3bj_params = _dimer_params(
        extra_section='( vdwParams = ( empiricalCorrection = true, grimme = "D3BJ" ) )'
    )
    direct = _eval_dimer(d3bj_params)

    # Common-overlay lowering synthesizes &VDW from vanDerWaalsMethod and
    # defaults O/H pseudopotentials to O_MT_BLYP.psp and H_CVB_BLYP.psp.
    config_text = """(
      common = (
        xcFunctionals = ["BLYP"],
        planewaveCutoffEv = 340.14232807485,
        scfEnergyToleranceEv = 2.7211386245988e-6,
        scfMaxIterations = 400,
        vanDerWaalsMethod = "DFT-D3(BJ)"
      )
    )"""
    ov_e, ov_f = _eval_from_config_periodic(
        _encode("PotentialConfig", config_text), DIMER_POS, DIMER_NUMBERS, CELL_ANG
    )
    assert abs(ov_e - direct.energy_h) < 1.0e-5
    np.testing.assert_allclose(ov_f, np.asarray(direct.forces_h_bohr), atol=1.0e-4)


@pytest.mark.cpmd_backend(
    "opencpmd", reason="the reference well has no Wannier dispersion model"
)
def test_wannier_vdw_forces_warm_refresh_and_no_file_leaks(
    cpmd_backend, tmp_path, monkeypatch
):
    assert cpmd_backend == "opencpmd"
    monkeypatch.chdir(tmp_path)

    base_params = _dimer_params()
    base = _eval_dimer(base_params)

    wann_section = """( vdw = (
      subsections = [
        ( name = "WANNIER CORRECTION",
          directives = [
            ( keyword = "VERSION", args = ["2"] ),
            ( keyword = "FRAGMENT BOND", args = ["1.35"] )
          ] )
      ] ) )"""
    wann_params = _dimer_params(extra_section=wann_section)

    moved = [list(r) for r in DIMER_POS]
    for i in range(3, 6):
        moved[i][0] += 0.08

    with Session(wann_params) as session:
        first = session.energy_forces(DIMER_POS, DIMER_NUMBERS)
        warm = session.energy_forces(moved, DIMER_NUMBERS)

    assert first.energy_h < base.energy_h - 1.0e-4
    df = np.asarray(first.forces_h_bohr) - np.asarray(base.forces_h_bohr)
    assert df[:3, 0].sum() > 1.0e-5
    assert df[3:, 0].sum() < -1.0e-5

    # Force a cold teardown with H2, then evaluate moved geometry cold under
    # VDW WANNIER: warm-start Wannier refresh must match the cold result.
    with Session(_h2_isolated_params()) as session:
        session.energy_forces(H2_POS, H2_NUMBERS)
    cold_moved = _eval_dimer(wann_params, positions=moved)
    assert abs(warm.energy_h - cold_moved.energy_h) < 1.0e-5
    np.testing.assert_allclose(
        np.asarray(warm.forces_h_bohr),
        np.asarray(cold_moved.forces_h_bohr),
        atol=2.0e-4,
    )

    # embed_write_files = .FALSE. must keep host CWD free of Wannier files.
    leaked = sorted(p.name for p in tmp_path.iterdir())
    assert leaked == [], f"unexpected files written to host CWD: {leaked}"


@pytest.mark.cpmd_backend(
    "opencpmd", reason="the reference well has no DCACP or dispersion teardown state"
)
def test_dcacp_forces_and_teardown_invariance_with_response(cpmd_backend):
    assert cpmd_backend == "opencpmd"
    base_kb_params = _dimer_params(pseudopotentials=PP_WATER_KB)
    dcacp_params = _dimer_params(
        cpmd_extra="dcacp = true", pseudopotentials=PP_WATER_KB
    )

    base_before = _eval_dimer(base_kb_params)
    dcacp = _eval_dimer(dcacp_params)
    assert abs(dcacp.energy_h - base_before.energy_h) > 1.0e-4
    assert (
        np.max(
            np.abs(
                np.asarray(dcacp.forces_h_bohr) - np.asarray(base_before.forces_h_bohr)
            )
        )
        > 1.0e-4
    )

    # Teardown after DCACP must restore exact non-DCACP baseline.
    base_after = _eval_dimer(base_kb_params)
    assert abs(base_after.energy_h - base_before.energy_h) < 1.0e-6
    np.testing.assert_allclose(
        np.asarray(base_after.forces_h_bohr),
        np.asarray(base_before.forces_h_bohr),
        atol=1.0e-5,
    )

    # Teardown after DFT-D3 must clear tdftd3 so a subsequent non-vdW analytic
    # Hessian call is not falsely refused for "a dispersion correction".
    d3bj_section = '( vdwParams = ( empiricalCorrection = true, grimme = "D3BJ" ) )'
    _eval_dimer(_dimer_params(extra_section=d3bj_section))
    with Session(_h2_isolated_params()) as session:
        hess = np.asarray(session.hessian(H2_POS, H2_NUMBERS))
    assert hess.shape == (6, 6)
    assert np.all(np.isfinite(hess))
    np.testing.assert_allclose(hess, hess.T, atol=1.0e-6)


@pytest.mark.cpmd_backend(
    "opencpmd", reason="the reference well has no free-energy SCF or dispersion model"
)
def test_free_energy_functional_updrho_includes_d3bj_and_wannier_vdw(cpmd_backend):
    assert cpmd_backend == "opencpmd"
    base_gs = _eval_dimer(_dimer_params())
    base_fe = _eval_dimer(_dimer_params(cpmd_directives=FREE_ENERGY))
    assert abs(base_fe.energy_h - base_gs.energy_h) < 1.0e-4

    # Compare the dispersion delta (vdW minus base) on each path so the Alavi
    # Trotter force shift (Bogoliubov corrects energy, not Hellmann-Feynman
    # forces) does not mask the exact empirical D3(BJ) contribution in updrho.
    d3bj_section = '( vdwParams = ( empiricalCorrection = true, grimme = "D3BJ" ) )'
    d3_gs = _eval_dimer(_dimer_params(extra_section=d3bj_section))
    d3_fe = _eval_dimer(
        _dimer_params(cpmd_directives=FREE_ENERGY, extra_section=d3bj_section)
    )
    de_gs = d3_gs.energy_h - base_gs.energy_h
    de_fe = d3_fe.energy_h - base_fe.energy_h
    assert de_fe < -4.0e-4
    assert abs(de_fe - de_gs) < 1.0e-6
    df_gs = np.asarray(d3_gs.forces_h_bohr) - np.asarray(base_gs.forces_h_bohr)
    df_fe = np.asarray(d3_fe.forces_h_bohr) - np.asarray(base_fe.forces_h_bohr)
    np.testing.assert_allclose(df_fe, df_gs, atol=1.0e-5)

    # Under LANCZOS DIAGONALIZATION with uniformly occupied orbitals, updrho
    # runs vdw_wf after localize and must include vdW energy and momentum-
    # conserving attractive dispersion forces matching ground-state VDW WANNIER.
    wann_section = """( vdw = (
      subsections = [
        ( name = "WANNIER CORRECTION",
          directives = [
            ( keyword = "VERSION", args = ["2"] ),
            ( keyword = "FRAGMENT BOND", args = ["1.35"] )
          ] )
      ] ) )"""
    diag_lanczos = '( keyword = "LANCZOS DIAGONALIZATION" )'
    base_diag = _eval_dimer(_dimer_params(cpmd_directives=diag_lanczos))
    wann_diag = _eval_dimer(
        _dimer_params(cpmd_directives=diag_lanczos, extra_section=wann_section)
    )
    assert wann_diag.energy_h < base_diag.energy_h - 1.0e-4
    df_wann = np.asarray(wann_diag.forces_h_bohr) - np.asarray(base_diag.forces_h_bohr)
    assert df_wann[:3, 0].sum() > 1.0e-5
    assert df_wann[3:, 0].sum() < -1.0e-5
    np.testing.assert_allclose(df_wann.sum(axis=0), 0.0, atol=1.0e-6)

    # VDW WANNIER with FREE ENERGY FUNCTIONAL (empty/fractional orbitals) must
    # be refused before localize can mix occupied and empty states in c0.
    with pytest.raises(CPMDCError, match="VDW WANNIER"):
        _eval_dimer(
            _dimer_params(cpmd_directives=FREE_ENERGY, extra_section=wann_section)
        )
