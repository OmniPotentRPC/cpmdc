"""Unit tests for harmonic vibrational analysis and numerical Hessians."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest
from cpmdc import (
    BOHR_TO_ANGSTROM,
    CPMDCInvalidArgument,
    CPMDCUnsupportedResponse,
    Session,
)
from cpmdc.vibrations import (
    CM1_PER_HARTREE,
    VibrationalAnalysis,
    atomic_mass_amu,
    numeric_hessian,
    session_vibrational_analysis,
    vibrational_analysis,
)


def _spring_hessian_1d(k_h_bohr2: float) -> list[list[float]]:
    """Two-atom harmonic spring along z with stiffness k_h_bohr2."""
    hess = np.zeros((6, 6), dtype=np.float64)
    hess[2, 2] = k_h_bohr2
    hess[5, 5] = k_h_bohr2
    hess[2, 5] = -k_h_bohr2
    hess[5, 2] = -k_h_bohr2
    return hess.tolist()


def test_atomic_mass_amu_lookup_and_validation() -> None:
    assert abs(atomic_mass_amu(1) - 1.007975) < 1.0e-6
    assert abs(atomic_mass_amu(8) - 15.9994) < 1.0e-4
    assert abs(atomic_mass_amu(14) - 28.085) < 1.0e-3
    assert atomic_mass_amu(118) > 290.0
    assert atomic_mass_amu(8.0) == atomic_mass_amu(8)  # type: ignore[arg-type]

    with pytest.raises(TypeError):
        atomic_mass_amu(True)
    with pytest.raises(TypeError):
        atomic_mass_amu("O")  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        atomic_mass_amu(0)
    with pytest.raises(ValueError):
        atomic_mass_amu(119)
    with pytest.raises(ValueError):
        atomic_mass_amu(8.5)  # type: ignore[arg-type]


def test_diatomic_linear_eckart_projection_and_analytic_wavenumber() -> None:
    # Exact harmonic H2 spring along z: omega = sqrt(k / mu), mu = m_H / 2.
    k = 0.369
    positions = [[0.0, 0.0, 0.0], [0.0, 0.0, 0.74]]
    numbers = [1, 1]
    hess = _spring_hessian_1d(k)

    res = vibrational_analysis(hess, positions, numbers, projection="tr")
    assert isinstance(res, VibrationalAnalysis)
    assert res.projected_count == 5
    assert len(res.frequencies_cm1) == 1
    assert len(res.all_frequencies_cm1) == 6
    assert len(res.eigenvalues_h_bohr2_amu) == 1
    assert len(res.normal_modes) == 1
    assert res.imaginary_count == 0
    assert res.asymmetry_max_h_bohr2 == 0.0

    m_h = atomic_mass_amu(1)
    expected_eig = 2.0 * k / m_h
    assert math.isclose(res.eigenvalues_h_bohr2_amu[0], expected_eig, rel_tol=1.0e-12)

    # Verify wavenumber independently from CODATA 2018 SI constants.
    e_h = 4.3597447222071e-18
    a_0 = BOHR_TO_ANGSTROM * 1.0e-10
    m_u = 1.66053906660e-27
    c_cm = 2.99792458e10
    expected_cm1 = math.sqrt(expected_eig * e_h / (a_0 * a_0 * m_u)) / (
        2.0 * math.pi * c_cm
    )
    assert math.isclose(res.frequencies_cm1[0], expected_cm1, rel_tol=1.0e-12)
    assert math.isclose(
        res.zpe_h, 0.5 * expected_cm1 / CM1_PER_HARTREE, rel_tol=1.0e-12
    )

    # Mode displacement is pure antisymmetric stretch along z with unit norm.
    mode = np.asarray(res.normal_modes[0], dtype=np.float64)
    assert mode.shape == (2, 3)
    assert math.isclose(float(np.linalg.norm(mode)), 1.0, rel_tol=1.0e-12)
    assert abs(mode[0, 0]) < 1.0e-12
    assert abs(mode[0, 1]) < 1.0e-12
    assert math.isclose(abs(mode[0, 2]), 1.0 / math.sqrt(2.0), rel_tol=1.0e-12)
    assert math.isclose(mode[0, 2], -mode[1, 2], rel_tol=1.0e-12)


def test_linear_triatomic_projects_five_and_nonlinear_projects_six() -> None:
    co2 = [[0.0, 0.0, 0.0], [0.0, 0.0, 1.16], [0.0, 0.0, -1.16]]
    res_lin = vibrational_analysis(
        np.zeros((9, 9)).tolist(), co2, [6, 8, 8], projection="tr"
    )
    assert res_lin.projected_count == 5
    assert len(res_lin.frequencies_cm1) == 4

    h2o = [[0.0, 0.0, 0.1173], [0.0, 0.7572, -0.4692], [0.0, -0.7572, -0.4692]]
    res_nonlin = vibrational_analysis(
        np.zeros((9, 9)).tolist(), h2o, [8, 1, 1], projection="tr"
    )
    assert res_nonlin.projected_count == 6
    assert len(res_nonlin.frequencies_cm1) == 3

    res_periodic = vibrational_analysis(
        np.zeros((9, 9)).tolist(), h2o, [8, 1, 1], projection="t"
    )
    assert res_periodic.projected_count == 3
    assert len(res_periodic.frequencies_cm1) == 6

    res_none = vibrational_analysis(
        np.zeros((9, 9)).tolist(), h2o, [8, 1, 1], projection="none"
    )
    assert res_none.projected_count == 0
    assert len(res_none.frequencies_cm1) == 9

    # Single atom: all 3 degrees of freedom are translations.
    res_atom = vibrational_analysis(
        np.zeros((3, 3)).tolist(), [[0.0, 0.0, 0.0]], [1], projection="tr"
    )
    assert res_atom.projected_count == 3
    assert res_atom.frequencies_cm1 == ()
    assert res_atom.normal_modes == ()
    assert res_atom.zpe_h == 0.0


def test_isotope_mass_scaling_and_saddle_point_imaginary_mode() -> None:
    positions = [[0.0, 0.0, 0.0], [0.0, 0.0, 0.74]]
    k = 0.369
    h2 = vibrational_analysis(_spring_hessian_1d(k), positions, [1, 1])
    d2 = vibrational_analysis(
        _spring_hessian_1d(k),
        positions,
        [1, 1],
        masses_amu=[2.014101778, 2.014101778],
    )
    ratio = h2.frequencies_cm1[0] / d2.frequencies_cm1[0]
    expected_ratio = math.sqrt(2.014101778 / atomic_mass_amu(1))
    assert math.isclose(ratio, expected_ratio, rel_tol=1.0e-12)

    # First-order saddle point: negative spring constant -> 1 imaginary mode.
    saddle = vibrational_analysis(_spring_hessian_1d(-0.15), positions, [1, 1])
    assert saddle.projected_count == 5
    assert len(saddle.frequencies_cm1) == 1
    assert saddle.frequencies_cm1[0] < -1000.0
    assert saddle.imaginary_count == 1
    assert saddle.zpe_h == 0.0

    # High cutoff suppresses counting a gentle imaginary mode.
    saddle_cut = vibrational_analysis(
        _spring_hessian_1d(-0.15),
        positions,
        [1, 1],
        imaginary_cutoff_cm1=5000.0,
    )
    assert saddle_cut.imaginary_count == 0


def test_asymmetry_is_reported_and_symmetrized() -> None:
    positions = [[0.0, 0.0, 0.0], [0.0, 0.0, 0.74]]
    hess = _spring_hessian_1d(0.369)
    hess[2][5] += 0.002
    res = vibrational_analysis(hess, positions, [1, 1])
    assert math.isclose(res.asymmetry_max_h_bohr2, 0.002, rel_tol=1.0e-12)
    assert len(res.frequencies_cm1) == 1
    assert res.frequencies_cm1[0] > 0.0


def test_validation_errors(params: Path) -> None:
    h = np.zeros((3, 3)).tolist()
    with pytest.raises(TypeError):
        vibrational_analysis(h, [[0.0, 0.0, 0.0]], [1], projection=1)  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        vibrational_analysis(h, [[0.0, 0.0, 0.0]], [1], projection="xyz")
    with pytest.raises(ValueError):
        vibrational_analysis(h, [[0.0, 0.0, 0.0]], [1], imaginary_cutoff_cm1=-1.0)
    with pytest.raises(ValueError):
        vibrational_analysis([[0.0]], [[0.0, 0.0, 0.0]], [1])
    with pytest.raises(ValueError):
        vibrational_analysis(h, [[0.0, 0.0, 0.0]], [1], masses_amu=[0.0])
    with pytest.raises(ValueError):
        vibrational_analysis(h, [[0.0, 0.0, 0.0]], [1], masses_amu=[1.0, 1.0])
    with pytest.raises(TypeError):
        numeric_hessian("not-a-session", [[0.0, 0.0, 0.0]], [1])  # type: ignore[arg-type]
    with pytest.raises(TypeError):
        session_vibrational_analysis("not-a-session", [[0.0, 0.0, 0.0]], [1])  # type: ignore[arg-type]
    with Session(params) as session:
        with pytest.raises(ValueError):
            numeric_hessian(session, [[0.0, 0.0, 0.0]], [1], step_ang=0.0)
        with pytest.raises(ValueError):
            session_vibrational_analysis(
                session, [[0.0, 0.0, 0.0]], [1], method="bogus"
            )
        with pytest.raises(TypeError):
            session_vibrational_analysis(
                session,
                [[0.0, 0.0, 0.0]],
                [1],
                method=3,  # type: ignore[arg-type]
            )


@pytest.mark.cpmd_backend(
    "reference",
    reason=(
        "reference harmonic well has exact diagonal analytic Hessian matching "
        "finite differences"
    ),
)
def test_reference_analytic_vs_numeric_hessian_and_vibrations(
    params: Path,
    cpmd_backend: str,
) -> None:
    del cpmd_backend
    water = [
        [0.0, 0.0, 0.1173],
        [0.0, 0.7572, -0.4692],
        [0.0, -0.7572, -0.4692],
    ]
    numbers = [8, 1, 1]
    with Session(params) as session:
        h_analytic = np.asarray(session.hessian(water, numbers), dtype=np.float64)
        h_numeric = np.asarray(
            numeric_hessian(session, water, numbers, step_ang=0.005),
            dtype=np.float64,
        )
        assert h_analytic.shape == (9, 9)
        assert np.allclose(h_analytic, h_numeric, atol=1.0e-10, rtol=1.0e-10)

        vib_auto = session_vibrational_analysis(
            session, water, numbers, method="auto", projection="none"
        )
        vib_num = session_vibrational_analysis(
            session, water, numbers, method="numeric", projection="none"
        )
        assert vib_auto.projected_count == 0
        assert len(vib_auto.frequencies_cm1) == 9
        assert np.allclose(
            vib_auto.frequencies_cm1,
            vib_num.frequencies_cm1,
            atol=1.0e-8,
            rtol=1.0e-8,
        )
        assert vib_auto.zpe_h > 0.0


def test_session_vibrational_analysis_auto_fallback_only_on_unsupported() -> None:
    class _StubSession(Session):
        def __init__(self, exc: Exception) -> None:
            self._exc = exc
            self.calls = 0

        def hessian(self, positions, atomic_numbers, cell=None):  # type: ignore[override]
            raise self._exc

        def energy_forces(self, positions, atomic_numbers, cell=None):  # type: ignore[override]
            self.calls += 1
            # Simple harmonic spring along z: F_z(atom 0) = -k * (z0 - z1).
            k = 0.25
            z0 = positions[0][2] / BOHR_TO_ANGSTROM
            z1 = positions[1][2] / BOHR_TO_ANGSTROM
            dz = z0 - z1
            from cpmdc import Evaluation

            return Evaluation(
                energy_h=0.5 * k * dz * dz,
                forces_h_bohr=[[0.0, 0.0, -k * dz], [0.0, 0.0, k * dz]],
                stress_h_bohr3=None,
            )

    pos = [[0.0, 0.0, 0.0], [0.0, 0.0, 0.74]]
    stub = _StubSession(
        CPMDCUnsupportedResponse(
            "linear response is not implemented with empty orbitals"
        )
    )
    res = session_vibrational_analysis(stub, pos, [1, 1], method="auto")
    assert stub.calls == 12
    assert res.projected_count == 5
    assert len(res.frequencies_cm1) == 1
    assert res.frequencies_cm1[0] > 3000.0

    # Non-CPMDCUnsupportedResponse errors must NOT trigger fallback.
    bad = _StubSession(CPMDCInvalidArgument("bad geometry"))
    with pytest.raises(CPMDCInvalidArgument):
        session_vibrational_analysis(bad, pos, [1, 1], method="auto")
    assert bad.calls == 0

    # method="analytic" must NOT swallow CPMDCUnsupportedResponse.
    strict = _StubSession(
        CPMDCUnsupportedResponse(
            "linear response is not implemented with empty orbitals"
        )
    )
    with pytest.raises(CPMDCUnsupportedResponse):
        session_vibrational_analysis(strict, pos, [1, 1], method="analytic")
    assert strict.calls == 0
