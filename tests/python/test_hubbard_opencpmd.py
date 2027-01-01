"""DFT+U (Hubbard) energy and nuclear force checks on the live OpenCPMD path.

Covers closed-shell (DOMDR spin-index fix), open-shell LSD (OH and 3d FeO),
central finite-difference force consistency, structured dft.hubbardU vs raw
HUBBARD parity, species reordering, warm-start and teardown reset, OCCMAT
file-leak suppression, and clean error recovery on missing projector shells.
Skips cleanly on reference-well builds or when CPMDC_PSEUDO_DIR is unset.
"""

from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path

import pytest

from cpmdc import BOHR_TO_ANGSTROM, CPMDCError, CPMDCInvalidArgument, Session

ROOT = Path(__file__).resolve().parents[2]

H2O_POS = [
    [3.75, 3.75, 3.75],
    [4.52, 4.36, 3.78],
    [3.02, 4.32, 3.75],
]
H2O_Z = [8, 1, 1]

OH_POS = [
    [3.75, 3.75, 3.75],
    [4.72, 3.85, 3.75],
]
OH_Z = [8, 1]

FEO_POS = [
    [4.00, 4.00, 4.00],
    [5.65, 4.00, 4.00],
]
FEO_Z = [26, 8]


@pytest.fixture(autouse=True)
def _needs_opencpmd(opencpmd):
    if not opencpmd:
        pytest.skip("the reference well has no DFT+U projectors")
    if not os.environ.get("CPMDC_PSEUDO_DIR"):
        pytest.skip("CPMDC_PSEUDO_DIR is not set")


def _encode(text: str) -> bytes:
    capnp = shutil.which("capnp")
    if capnp is None:
        pytest.skip("put capnp on PATH to encode the Hubbard deck")
    return subprocess.run(
        [capnp, "encode", str(ROOT / "schema" / "Potentials.capnp"), "CPMDParams"],
        input=text.encode(),
        stdout=subprocess.PIPE,
        check=True,
    ).stdout


def _h2o_params(
    *,
    hubbard_u: list[tuple[str, int, float]] | None = None,
    raw_hubbard: list[str] | None = None,
    multiplicity: int = 1,
    lsd: bool = False,
    cutoff_ry: float = 50.0,
    conv: float = 1.0e-7,
) -> bytes:
    dft_parts = ['functional = "BLYP"', f"lsd = {str(lsd).lower()}"]
    if hubbard_u:
        entries = ", ".join(
            f'( element = "{elem}", l = {l_val}, u = {u_val} )'
            for elem, l_val, u_val in hubbard_u
        )
        dft_parts.append(f"hubbardU = [ {entries} ]")
    if raw_hubbard:
        args = ", ".join(f'"{line}"' for line in raw_hubbard)
        dft_parts.append(
            f'directives = [ ( keyword = "HUBBARD NUATM=1", args = [ {args} ] ) ]'
        )
    dft_body = ", ".join(dft_parts)
    text = f"""( functional = "BLYP", cutOffRy = {cutoff_ry}, charge = 0,
  multiplicity = {multiplicity}, task = "gradient",
  inputSections = [
    ( cpmd = ( optimizeWavefunction = true, convergenceOrbitals = {conv},
        maxSteps = 250,
        directives = [ ( keyword = "CENTER MOLECULE OFF", args = [] ) ] ) ),
    ( dft = ( {dft_body} ) ),
    ( system = ( symmetry = 0, angstrom = true,
        cell = [7.5, 1.0, 1.0, 0.0, 0.0, 0.0],
        directives = [ ( keyword = "POISSON SOLVER HOCKNEY", args = [] ) ] ) ),
    ( atoms = ( pseudopotentials = [
        ( element = "O", path = "O_MT_BLYP.psp", lmax = 1 ),
        ( element = "H", path = "H_CVB_BLYP.psp", lmax = 0 ) ] ) ) ] )"""
    return _encode(text)


def _find_fe_and_o_pbe_pps() -> tuple[str, str] | None:
    pseudo_dir = Path(os.environ["CPMDC_PSEUDO_DIR"])
    fe_rel = None
    for candidate in (
        "FE_MT_PBE_semic",
        "Fe_MT_revPBE_SEMI.psp",
        "pseudo/Fe_MT_revPBE_SEMI.psp",
    ):
        if (pseudo_dir / candidate).is_file():
            fe_rel = candidate
            break
    o_rel = None
    for candidate in ("O_MT_PBE.psp", "pseudo/O_MT_PBE.psp"):
        if (pseudo_dir / candidate).is_file():
            o_rel = candidate
            break
    if fe_rel is None or o_rel is None:
        return None
    return fe_rel, o_rel


def _feo_params(
    fe_rel: str,
    o_rel: str,
    *,
    hubbard_u: list[tuple[str, int, float]] | None = None,
    raw_hubbard: list[str] | None = None,
    cutoff_ry: float = 65.0,
    conv: float = 1.0e-7,
) -> bytes:
    dft_parts = ['functional = "PBE"', "lsd = true"]
    if hubbard_u:
        entries = ", ".join(
            f'( element = "{elem}", l = {l_val}, u = {u_val} )'
            for elem, l_val, u_val in hubbard_u
        )
        dft_parts.append(f"hubbardU = [ {entries} ]")
    if raw_hubbard:
        args = ", ".join(f'"{line}"' for line in raw_hubbard)
        dft_parts.append(
            f'directives = [ ( keyword = "HUBBARD NUATM=1", args = [ {args} ] ) ]'
        )
    dft_body = ", ".join(dft_parts)
    text = f"""( functional = "PBE", cutOffRy = {cutoff_ry}, charge = 0,
  multiplicity = 5, task = "gradient",
  inputSections = [
    ( cpmd = ( optimizeWavefunction = true, convergenceOrbitals = {conv},
        maxSteps = 400,
        directives = [
          ( keyword = "PCG MINIMIZE", args = [] ),
          ( keyword = "CENTER MOLECULE OFF", args = [] ) ] ) ),
    ( dft = ( {dft_body} ) ),
    ( system = ( symmetry = 0, angstrom = true,
        cell = [8.5, 1.0, 1.0, 0.0, 0.0, 0.0],
        directives = [ ( keyword = "POISSON SOLVER HOCKNEY", args = [] ) ] ) ),
    ( atoms = ( pseudopotentials = [
        ( element = "Fe", path = "{fe_rel}", lmax = 2, loc = 0 ),
        ( element = "O", path = "{o_rel}", lmax = 1 ) ] ) ) ] )"""
    return _encode(text)


def _max_force_diff(a: list[list[float]], b: list[list[float]]) -> float:
    return max(
        abs(a[i][k] - b[i][k])
        for i in range(len(a))
        for k in range(3)
    )


def _central_fd_force(
    session: Session,
    positions: list[list[float]],
    numbers: list[int],
    atom_idx: int,
    axis: int,
    dx_ang: float = 1.0e-3,
) -> float:
    pos_p = [list(row) for row in positions]
    pos_m = [list(row) for row in positions]
    pos_p[atom_idx][axis] += dx_ang
    pos_m[atom_idx][axis] -= dx_ang
    ep = session.energy_forces(pos_p, numbers).energy_h
    em = session.energy_forces(pos_m, numbers).energy_h
    dx_bohr = dx_ang / BOHR_TO_ANGSTROM
    return -(ep - em) / (2.0 * dx_bohr)


def test_closed_shell_h2o_hubbard_forces_match_fd():
    with Session(_h2o_params()) as s0:
        r0 = s0.energy_forces(H2O_POS, H2O_Z)
    with Session(_h2o_params(hubbard_u=[("O", 1, 4.0)])) as su:
        ru = su.energy_forces(H2O_POS, H2O_Z)
        fd_ox = _central_fd_force(su, H2O_POS, H2O_Z, 0, 0)
        fd_oy = _central_fd_force(su, H2O_POS, H2O_Z, 0, 1)

    assert abs(ru.energy_h - r0.energy_h) > 1.0e-3
    assert _max_force_diff(ru.forces_h_bohr, r0.forces_h_bohr) > 1.0e-3
    assert abs(ru.forces_h_bohr[0][0] - fd_ox) < 5.0e-4
    assert abs(ru.forces_h_bohr[0][1] - fd_oy) < 5.0e-4


def test_structured_matches_raw_hubbard_and_reordering():
    with Session(_h2o_params(hubbard_u=[("O", 1, 4.0)])) as s_struct:
        r_struct = s_struct.energy_forces(H2O_POS, H2O_Z)
    with Session(_h2o_params(raw_hubbard=["1 4.000000 0.0 1", "2 1"])) as s_raw:
        r_raw = s_raw.energy_forces(H2O_POS, H2O_Z)

    assert abs(r_struct.energy_h - r_raw.energy_h) < 1.0e-7
    assert _max_force_diff(r_struct.forces_h_bohr, r_raw.forces_h_bohr) < 1.0e-6

    reordered_pos = [H2O_POS[1], H2O_POS[0], H2O_POS[2]]
    reordered_z = [1, 8, 1]
    with Session(_h2o_params(hubbard_u=[("O", 1, 4.0)])) as s_reord:
        r_reord = s_reord.energy_forces(reordered_pos, reordered_z)

    assert abs(r_reord.energy_h - r_struct.energy_h) < 1.0e-7
    mapped_forces = [
        r_reord.forces_h_bohr[1],
        r_reord.forces_h_bohr[0],
        r_reord.forces_h_bohr[2],
    ]
    assert _max_force_diff(mapped_forces, r_struct.forces_h_bohr) < 1.0e-6


def test_lsd_oh_hubbard_forces_match_fd():
    with Session(_h2o_params(multiplicity=2, lsd=True)) as s0:
        r0 = s0.energy_forces(OH_POS, OH_Z)
    with Session(_h2o_params(hubbard_u=[("O", 1, 4.0)], multiplicity=2, lsd=True)) as su:
        ru = su.energy_forces(OH_POS, OH_Z)
        fd_ox = _central_fd_force(su, OH_POS, OH_Z, 0, 0)

    assert abs(ru.energy_h - r0.energy_h) > 1.0e-3
    assert _max_force_diff(ru.forces_h_bohr, r0.forces_h_bohr) > 1.0e-3
    assert abs(ru.forces_h_bohr[0][0] - fd_ox) < 5.0e-4


def test_lsd_feo_3d_hubbard_forces_match_fd_and_reordering():
    pps = _find_fe_and_o_pbe_pps()
    if pps is None:
        pytest.skip("Fe_MT_revPBE_SEMI.psp or O_MT_PBE.psp not in CPMDC_PSEUDO_DIR")
    fe_rel, o_rel = pps

    with Session(_feo_params(fe_rel, o_rel)) as s0:
        r0 = s0.energy_forces(FEO_POS, FEO_Z)
    with Session(_feo_params(fe_rel, o_rel, hubbard_u=[("Fe", 2, 4.0)])) as su:
        ru = su.energy_forces(FEO_POS, FEO_Z)
        fd_fex = _central_fd_force(su, FEO_POS, FEO_Z, 0, 0)

    assert abs(ru.energy_h - r0.energy_h) > 1.0e-3
    assert _max_force_diff(ru.forces_h_bohr, r0.forces_h_bohr) > 1.0e-3
    assert abs(ru.forces_h_bohr[0][0] - fd_fex) < 5.0e-4

    with Session(
        _feo_params(fe_rel, o_rel, raw_hubbard=["1 4.000000 0.0 1", "3 2"])
    ) as s_raw:
        r_raw = s_raw.energy_forces(FEO_POS, FEO_Z)
    assert abs(ru.energy_h - r_raw.energy_h) < 1.0e-7
    assert _max_force_diff(ru.forces_h_bohr, r_raw.forces_h_bohr) < 1.0e-6

    reordered_pos = [FEO_POS[1], FEO_POS[0]]
    reordered_z = [8, 26]
    with Session(_feo_params(fe_rel, o_rel, hubbard_u=[("Fe", 2, 4.0)])) as s_reord:
        r_reord = s_reord.energy_forces(reordered_pos, reordered_z)
    assert abs(r_reord.energy_h - ru.energy_h) < 1.0e-7
    mapped = [r_reord.forces_h_bohr[1], r_reord.forces_h_bohr[0]]
    assert _max_force_diff(mapped, ru.forces_h_bohr) < 1.0e-6


def test_warm_start_teardown_reset_and_no_occmat_leak(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    displaced = [list(row) for row in H2O_POS]
    displaced[1][0] += 0.03

    with Session(_h2o_params()) as s0_ref:
        r0_ref = s0_ref.energy_forces(H2O_POS, H2O_Z)

    with Session(_h2o_params(hubbard_u=[("O", 1, 4.0)])) as s_warm:
        _ = s_warm.energy_forces(H2O_POS, H2O_Z)
        r_warm = s_warm.energy_forces(displaced, H2O_Z)

    # Force teardown by running U=0, then run a fresh cold U=4.0 at displaced.
    with Session(_h2o_params()) as s0_after:
        r0_after = s0_after.energy_forces(H2O_POS, H2O_Z)
    with Session(_h2o_params(hubbard_u=[("O", 1, 4.0)])) as s_cold:
        r_cold = s_cold.energy_forces(displaced, H2O_Z)

    assert abs(r0_after.energy_h - r0_ref.energy_h) < 1.0e-7
    assert _max_force_diff(r0_after.forces_h_bohr, r0_ref.forces_h_bohr) < 1.0e-6
    assert abs(r_warm.energy_h - r_cold.energy_h) < 1.0e-6
    assert _max_force_diff(r_warm.forces_h_bohr, r_cold.forces_h_bohr) < 1.0e-5
    assert not (tmp_path / "OCCMAT").exists()


def test_impossible_l_channel_fails_cleanly_and_recovers():
    with Session(_h2o_params()) as s_ref:
        ref_e = s_ref.energy_forces(H2O_POS, H2O_Z).energy_h

    # O_MT_BLYP.psp has only s and p shells; requesting l=2 triggers STOPGM.
    with Session(_h2o_params(hubbard_u=[("O", 2, 4.0)])) as s_bad:
        with pytest.raises(CPMDCError):
            s_bad.energy_forces(H2O_POS, H2O_Z)

    # Process state must recover cleanly for subsequent calls.
    with Session(_h2o_params()) as s_ok:
        recovered_e = s_ok.energy_forces(H2O_POS, H2O_Z).energy_h
    assert abs(recovered_e - ref_e) < 1.0e-6

    # Invalid l outside 0..3 is refused when constructing the session.
    with pytest.raises(CPMDCInvalidArgument):
        Session(_h2o_params(hubbard_u=[("O", 4, 4.0)]))
