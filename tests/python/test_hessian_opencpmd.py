"""Live OpenCPMD nuclear Hessian (DFPT) and harmonic vibrational frequencies.

Verifies the full nuclear Hessian property surface on a live OpenCPMD build:
1. Analytic DFPT ``Session.hessian()`` on H2 (BLYP, 30 Ry, isolated Hockney
   cell) matches symmetric central differences of ``Session.energy_forces()``,
   satisfies symmetry and the translational acoustic sum rule, and yields the
   harmonic H-H stretch wavenumber and zero-point energy.
2. ``session_vibrational_analysis(..., method="auto")`` falls back cleanly to
   ``numeric_hessian`` when OpenCPMD refuses DFPT with
   ``CPMDCUnsupportedResponse`` (here, ``FREE ENERGY FUNCTIONAL`` introduces
   unoccupied orbitals, which ``embed_response_refusal`` rejects).
"""

from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest
from cpmdc import CPMDCUnsupportedResponse, Session
from cpmdc.vibrations import (
    numeric_hessian,
    session_vibrational_analysis,
    vibrational_analysis,
)

ROOT = Path(__file__).resolve().parents[2]

# Near-equilibrium H2 in a 6 Angstrom isolated Hockney box, BLYP 30 Ry.
H2_POSITIONS = [[3.0, 3.0, 2.625], [3.0, 3.0, 3.375]]
H2_NUMBERS = [1, 1]

H2_DECK = """( functional = "BLYP", cutOffRy = 30.0, task = "gradient",
  multiplicity = 1,
  inputSections = [
    ( cpmd = ( optimizeWavefunction = true, convergenceOrbitals = 1.0e-7,
        maxIter = 400, directives = [ {directives} ] ) ),
    ( dft = ( functional = "BLYP" ) ),
    ( system = ( symmetry = 0, angstrom = true,
        cell = [6.0, 1.0, 1.0, 0.0, 0.0, 0.0],
        directives = [ ( keyword = "POISSON SOLVER HOCKNEY" ) ] ) ),
    ( atoms = ( pseudopotentials = [
        ( element = "H", path = "H_CVB_BLYP.psp", lmax = 0 )
      ] ) ) ] )"""

CENTER_OFF = '( keyword = "CENTER MOLECULE OFF" )'
FREE_ENERGY = (
    '( keyword = "FREE ENERGY FUNCTIONAL" ), '
    '( keyword = "TEMPERATURE ELECTRON", args = ["1000"] )'
)


def _encode_h2(*, free_energy: bool = False) -> bytes:
    capnp = shutil.which("capnp")
    if capnp is None:
        pytest.skip("put capnp on PATH to encode the deck")
    directives = f"{CENTER_OFF}, {FREE_ENERGY}" if free_energy else CENTER_OFF
    text = H2_DECK.format(directives=directives)
    return subprocess.run(
        [capnp, "encode", str(ROOT / "schema" / "Potentials.capnp"), "CPMDParams"],
        input=text.encode(),
        stdout=subprocess.PIPE,
        check=True,
    ).stdout


@pytest.mark.cpmd_backend(
    "opencpmd",
    reason="live DFPT nuclear Hessian requires linked OpenCPMD and pseudopotentials",
)
def test_opencpmd_h2_analytic_hessian_matches_numeric_and_frequencies(
    cpmd_backend: str,
) -> None:
    del cpmd_backend
    if not os.environ.get("CPMDC_PSEUDO_DIR"):
        pytest.skip("CPMDC_PSEUDO_DIR is not set")

    params = _encode_h2(free_energy=False)
    with Session(params) as session:
        h_analytic = np.asarray(
            session.hessian(H2_POSITIONS, H2_NUMBERS), dtype=np.float64
        )
        h_numeric = np.asarray(
            numeric_hessian(session, H2_POSITIONS, H2_NUMBERS, step_ang=0.005),
            dtype=np.float64,
        )

    assert h_analytic.shape == (6, 6)
    assert np.all(np.isfinite(h_analytic))
    # Analytic DFPT Hessian is symmetric and agrees with central-difference forces.
    assert float(np.max(np.abs(h_analytic - h_analytic.T))) < 1.0e-5
    # Translational acoustic sum rule: sum over atom rows vanishes per Cartesian axis.
    asr = h_analytic[:3, :] + h_analytic[3:, :]
    assert float(np.max(np.abs(asr))) < 1.0e-2
    # Analytic vs central-difference agreement on the strong H-H stretch component.
    assert np.allclose(h_analytic, h_numeric, atol=5.0e-3, rtol=2.0e-2)

    vib_an = vibrational_analysis(h_analytic.tolist(), H2_POSITIONS, H2_NUMBERS)
    vib_num = vibrational_analysis(h_numeric.tolist(), H2_POSITIONS, H2_NUMBERS)
    assert vib_an.projected_count == 5
    assert len(vib_an.frequencies_cm1) == 1
    assert vib_an.imaginary_count == 0
    # H2 BLYP stretch at 30 Ry lies cleanly in the physical 3500..4800 cm^-1 range.
    assert 3500.0 < vib_an.frequencies_cm1[0] < 4800.0
    assert abs(vib_an.frequencies_cm1[0] - vib_num.frequencies_cm1[0]) < 40.0
    assert vib_an.zpe_h > 0.007


@pytest.mark.cpmd_backend(
    "opencpmd",
    reason=(
        "live empty-orbital DFPT refusal and numeric fallback require linked OpenCPMD"
    ),
)
def test_opencpmd_free_energy_hessian_refuses_analytic_and_auto_falls_back(
    cpmd_backend: str,
) -> None:
    del cpmd_backend
    if not os.environ.get("CPMDC_PSEUDO_DIR"):
        pytest.skip("CPMDC_PSEUDO_DIR is not set")

    params = _encode_h2(free_energy=True)
    with Session(params) as session:
        with pytest.raises(
            CPMDCUnsupportedResponse,
            match="partly filled or empty orbitals",
        ):
            session.hessian(H2_POSITIONS, H2_NUMBERS)
        vib = session_vibrational_analysis(
            session, H2_POSITIONS, H2_NUMBERS, method="auto", step_ang=0.005
        )
    assert vib.projected_count == 5
    assert len(vib.frequencies_cm1) == 1
    assert 3500.0 < vib.frequencies_cm1[0] < 4800.0
    assert vib.zpe_h > 0.007
