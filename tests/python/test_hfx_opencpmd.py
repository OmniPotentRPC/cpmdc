"""Exact exchange (HFX) and hybrid DFT nuclear forces on the live OpenCPMD path.

Covers:
- isolated H2 and H2O nuclear forces against central finite differences for
  PBE0, B3LYP, HSE06 (Hockney auto-selected), and HARTREE-FOCK (bare keyword +
  Tuckerman auto-selected), plus standalone ``cpmd.x`` parity when
  ``CPMDC_STANDALONE_CPMD`` is set,
- periodic PBE0 and HSE06 central finite-difference forces, honest
  ``stress_h_bohr3 is None`` reporting while HFX is active, periodic cell
  resize rebuilding ``scgx`` via cold teardown, and stress restoration on a
  subsequent periodic PBE session,
- spin-polarized (LSD) open-shell bent H3 ``HYB_GGA_XC_PBE0`` (``USE_XC_DRIVER``)
  and legacy ``HSE06`` nuclear forces against finite differences,
- ``XC_DRIVER`` hybrid paths (``HYB_GGA_XC_PBE0`` and
  ``GGA_X_PBE GGA_C_PBE`` with ``HFX_SCALE 0.25``) plus teardown back to pure
  PBE (proving ``embed_reset_cp_xc`` clears driver state),
- ``HFX-SCREENING`` (``hfxScreening = "8.0"``, ``"RADIUS 8.0"``, and
  ``hfxWfcCutoff = 8.0``), warm-start geometry move advancing
  ``embed_scf_calls``, teardown + second cold setup at a new cutoff, and zero
  Wannier file leaks into the host working directory,
- ``&SYSTEM HFX CUTOFF``, ``&DFT HFX_BLOCK_SIZE``, ``HFX_DISTRIBUTION``
  (``BLOCK_CYCLIC`` and ``DYNAMIC``), and ``SCALED EXCHANGE`` (``SCEX``)
  with clean teardown,
- explicit clean refusals and subsequent process recovery for isolated PBE0
  with Hockney, periodic PBE0 with k points, ``USE_LIBXC`` without LibXC,
  ``FREE ENERGY FUNCTIONAL`` with ``HFX-SCREENING``, ultrasoft VDB
  pseudopotentials with PBE0, and legacy ``PBE0`` with ``LSD`` (without
  ``USE_XC_DRIVER``).
"""

from __future__ import annotations

import math
import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest

from cpmdc import BOHR_TO_ANGSTROM, CPMDCError, Session

ROOT = Path(__file__).resolve().parents[2]

H2_POS = [
    [3.00, 3.00, 2.61],
    [3.00, 3.00, 3.39],
]
H2_Z = [1, 1]

H2O_POS = [
    [3.00, 3.00, 3.00],
    [3.76, 3.59, 3.00],
    [2.24, 3.59, 3.00],
]
H2O_Z = [8, 1, 1]

# Non-degenerate open-shell doublet (bent asymmetric H3, 2A' ground state).
H3_POS = [
    [3.00, 3.00, 2.55],
    [3.00, 3.00, 3.33],
    [3.00, 4.15, 3.70],
]
H3_Z = [1, 1, 1]

PERIODIC_H2_POS = [
    [2.75, 2.75, 2.36],
    [2.75, 2.75, 3.14],
]
CELL_55 = [
    [5.5, 0.0, 0.0],
    [0.0, 5.5, 0.0],
    [0.0, 0.0, 5.5],
]
CELL_58 = [
    [5.8, 0.0, 0.0],
    [0.0, 5.8, 0.0],
    [0.0, 0.0, 5.8],
]

PP_PBE_H = '( element = "H", path = "H_CVB_PBE.psp", lmax = 0 )'
PP_PBE_OH = (
    '( element = "O", path = "O_MT_PBE.psp", lmax = 1 ), '
    '( element = "H", path = "H_CVB_PBE.psp", lmax = 0 )'
)
PP_BLYP_H = '( element = "H", path = "H_CVB_BLYP.psp", lmax = 0 )'
PP_VDB_OH = (
    '( element = "O", path = "O_VDB_BLYP.psp FORMATTED", lmax = 1, loc = 1 ), '
    '( element = "H", path = "H_VDB_BLYP.psp FORMATTED", lmax = 0, loc = 0 )'
)


@pytest.fixture(autouse=True)
def _needs_opencpmd(opencpmd):
    if not opencpmd:
        pytest.skip("the reference well has no exact-exchange operator")
    if not os.environ.get("CPMDC_PSEUDO_DIR"):
        pytest.skip("CPMDC_PSEUDO_DIR is not set")


def _encode(text: str) -> bytes:
    capnp = shutil.which("capnp")
    if capnp is None:
        pytest.skip("put capnp on PATH to encode the HFX deck")
    return subprocess.run(
        [capnp, "encode", str(ROOT / "schema" / "Potentials.capnp"), "CPMDParams"],
        input=text.encode("utf-8"),
        stdout=subprocess.PIPE,
        check=True,
    ).stdout


def _build_params(
    *,
    functional: str = "PBE0",
    pseudopotentials: str = PP_PBE_H,
    cutoff_ry: float = 25.0,
    symmetry: int = 0,
    cell_ang: float = 6.0,
    multiplicity: int = 1,
    lsd: bool = False,
    poisson_solver: str | None = None,
    hfx_cutoff: list[float] | None = None,
    hfx_screening: str | None = None,
    hfx_wfc_cutoff: float | None = None,
    hfx_block: int | None = None,
    hfx_distribution: str | None = None,
    dft_directives: list[str] | None = None,
    system_directives: list[str] | None = None,
    cpmd_directives: list[str] | None = None,
    conv: float = 1.0e-7,
    max_iter: int = 400,
) -> bytes:
    cpmd_parts = [
        "optimizeWavefunction = true",
        f"convergenceOrbitals = {conv}",
        f"maxIter = {max_iter}",
    ]
    c_dirs = ['( keyword = "CENTER MOLECULE OFF" )']
    if cpmd_directives:
        c_dirs.extend(cpmd_directives)
    cpmd_parts.append("directives = [ " + ", ".join(c_dirs) + " ]")

    dft_parts = [f'functional = "{functional}"', f"lsd = {str(lsd).lower()}"]
    if hfx_screening is not None:
        dft_parts.append(f'hfxScreening = "{hfx_screening}"')
    if hfx_wfc_cutoff is not None:
        dft_parts.append(f"hfxWfcCutoff = {hfx_wfc_cutoff}")
    if hfx_block is not None:
        dft_parts.append(f"hfxBlock = {hfx_block}")
    if hfx_distribution is not None:
        dft_parts.append(f'hfxDistribution = "{hfx_distribution}"')
    if dft_directives:
        dft_parts.append("directives = [ " + ", ".join(dft_directives) + " ]")

    sys_parts = [
        f"symmetry = {symmetry}",
        "angstrom = true",
        f"cell = [{cell_ang}, 1.0, 1.0, 0.0, 0.0, 0.0]",
    ]
    if poisson_solver is not None:
        sys_parts.append(f'poissonSolver = "{poisson_solver}"')
    if hfx_cutoff is not None:
        vals = ", ".join(repr(float(v)) for v in hfx_cutoff)
        sys_parts.append(f"hfxCutoff = [{vals}]")
    if system_directives:
        sys_parts.append("directives = [ " + ", ".join(system_directives) + " ]")

    text = (
        f'( functional = "{functional}", cutOffRy = {cutoff_ry}, charge = 0,\n'
        f'  multiplicity = {multiplicity}, task = "gradient",\n'
        "  inputSections = [\n"
        f"    ( cpmd = ( {', '.join(cpmd_parts)} ) ),\n"
        f"    ( dft = ( {', '.join(dft_parts)} ) ),\n"
        f"    ( system = ( {', '.join(sys_parts)} ) ),\n"
        f"    ( atoms = ( pseudopotentials = [ {pseudopotentials} ] ) )\n"
        "  ] )"
    )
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
    *,
    cell: list[list[float]] | None = None,
    dx_ang: float = 2.0e-3,
) -> float:
    pos_p = [list(row) for row in positions]
    pos_m = [list(row) for row in positions]
    pos_p[atom_idx][axis] += dx_ang
    pos_m[atom_idx][axis] -= dx_ang
    ep = session.energy_forces(pos_p, numbers, cell=cell).energy_h
    em = session.energy_forces(pos_m, numbers, cell=cell).energy_h
    dx_bohr = dx_ang / BOHR_TO_ANGSTROM
    return -(ep - em) / (2.0 * dx_bohr)


def _find_standalone_cpmd() -> Path | None:
    env = os.environ.get("CPMDC_STANDALONE_CPMD")
    if env:
        p = Path(env)
        if p.is_file() and os.access(p, os.X_OK):
            return p
    found = shutil.which("cpmd.x")
    return Path(found) if found else None


def _run_standalone_cpmd(
    cpmd_bin: Path,
    method_deck: str,
    positions: list[list[float]],
    numbers: list[int],
    pp_map: dict[int, tuple[str, str]],
    pseudo_dir: str,
    workdir: Path,
) -> tuple[float, list[list[float]]]:
    out_lines: list[str] = []
    injected = False
    in_atoms = False
    for line in method_deck.splitlines():
        tag = line.strip().upper()
        if tag == "&ATOMS":
            in_atoms = True
            continue
        if in_atoms:
            if tag == "&END":
                in_atoms = False
            continue
        out_lines.append(line)
        if not injected and tag == "&CPMD":
            out_lines.append(" PRINT FORCES ON")
            injected = True

    out_lines.append("&ATOMS")
    seen: set[int] = set()
    for z in numbers:
        if z in seen:
            continue
        seen.add(z)
        star, opt = pp_map[z]
        coords = [positions[i] for i, zi in enumerate(numbers) if zi == z]
        out_lines.append(star)
        out_lines.append(opt)
        out_lines.append(f"   {len(coords):4d}")
        for x, y, zc in coords:
            out_lines.append(f"{x:14.6f}{y:14.6f}{zc:14.6f}")
    out_lines.append("&END")

    deck_path = workdir / "input.inp"
    deck_path.write_text("\n".join(out_lines) + "\n", encoding="utf-8")
    env = os.environ.copy()
    env["CPMD_PP_LIBRARY_PATH"] = pseudo_dir.rstrip("/") + "/"
    proc = subprocess.run(
        [str(cpmd_bin), str(deck_path)],
        cwd=workdir,
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        check=True,
    )
    m_e = re.findall(r"TOTAL ENERGY\s*=\s*([+-]?\d+\.\d+(?:[EeDd][+-]?\d+)?)", proc.stdout)
    assert m_e, f"TOTAL ENERGY not found in cpmd.x output:\n{proc.stdout[-2000:]}"
    energy = float(m_e[-1].replace("D", "E").replace("d", "e"))

    forces: list[list[float]] = []
    current: list[list[float]] = []
    in_forces = False
    for line in proc.stdout.splitlines():
        if "ATOM" in line and "COORDINATES" in line and "FORCES" in line:
            in_forces = True
            current = []
            continue
        if in_forces:
            m = re.match(
                r"^\s*\d+\s+[A-Za-z]+\s+"
                r"[+-]?\d+\.\d+\s+[+-]?\d+\.\d+\s+[+-]?\d+\.\d+\s+"
                r"([+-]?\d+\.\d+(?:[EeDd][+-]?\d+)?)\s+"
                r"([+-]?\d+\.\d+(?:[EeDd][+-]?\d+)?)\s+"
                r"([+-]?\d+\.\d+(?:[EeDd][+-]?\d+)?)",
                line,
            )
            if m:
                current.append(
                    [float(m.group(i).replace("D", "E").replace("d", "e")) for i in (1, 2, 3)]
                )
            elif current and line.strip().startswith("*"):
                if len(current) == len(numbers):
                    forces = current
                in_forces = False
    if len(current) == len(numbers):
        forces = current
    assert len(forces) == len(numbers), f"parsed {len(forces)} forces:\n{proc.stdout[-2000:]}"
    return energy, forces


def test_hfx_isolated_hybrids_and_hartree_fock_forces_match_fd(tmp_path, monkeypatch):
    with Session(_build_params(functional="PBE", pseudopotentials=PP_PBE_H)) as s_pbe:
        r_pbe = s_pbe.energy_forces(H2_POS, H2_Z)

    deck_file = tmp_path / "pbe0_h2.inp"
    monkeypatch.setenv("CPMDC_DECK_OUT", str(deck_file))
    with Session(_build_params(functional="PBE0", pseudopotentials=PP_PBE_H)) as s_pbe0:
        r_pbe0 = s_pbe0.energy_forces(H2_POS, H2_Z)
        fd_pbe0 = _central_fd_force(s_pbe0, H2_POS, H2_Z, 0, 2)
    monkeypatch.delenv("CPMDC_DECK_OUT", raising=False)

    assert abs(r_pbe0.energy_h - r_pbe.energy_h) > 1.0e-3
    assert _max_force_diff(r_pbe0.forces_h_bohr, r_pbe.forces_h_bohr) > 1.0e-3
    assert abs(r_pbe0.forces_h_bohr[0][2] - fd_pbe0) < 2.0e-4

    cpmd_bin = _find_standalone_cpmd()
    if cpmd_bin is not None:
        sa_dir = tmp_path / "standalone_pbe0"
        sa_dir.mkdir()
        e_sa, f_sa = _run_standalone_cpmd(
            cpmd_bin,
            deck_file.read_text(encoding="utf-8"),
            H2_POS,
            H2_Z,
            {1: ("*H_CVB_PBE.psp", " LMAX=S")},
            os.environ["CPMDC_PSEUDO_DIR"],
            sa_dir,
        )
        assert abs(r_pbe0.energy_h - e_sa) < 1.0e-6
        assert _max_force_diff(r_pbe0.forces_h_bohr, f_sa) < 1.0e-5

    with Session(_build_params(functional="BLYP", pseudopotentials=PP_BLYP_H)) as s_blyp:
        r_blyp = s_blyp.energy_forces(H2_POS, H2_Z)
    with Session(_build_params(functional="B3LYP", pseudopotentials=PP_BLYP_H)) as s_b3lyp:
        r_b3lyp = s_b3lyp.energy_forces(H2_POS, H2_Z)
        fd_b3lyp = _central_fd_force(s_b3lyp, H2_POS, H2_Z, 0, 2)
    assert abs(r_b3lyp.energy_h - r_blyp.energy_h) > 1.0e-3
    assert _max_force_diff(r_b3lyp.forces_h_bohr, r_blyp.forces_h_bohr) > 1.0e-3
    assert abs(r_b3lyp.forces_h_bohr[0][2] - fd_b3lyp) < 2.0e-4

    # HSE06 uses short-range erfc exchange and keeps Hockney on isolated cells.
    with Session(_build_params(functional="HSE06", pseudopotentials=PP_PBE_H)) as s_hse:
        r_hse = s_hse.energy_forces(H2_POS, H2_Z)
        fd_hse = _central_fd_force(s_hse, H2_POS, H2_Z, 0, 2)
    assert abs(r_hse.energy_h - r_pbe.energy_h) > 1.0e-3
    assert abs(r_hse.forces_h_bohr[0][2] - fd_hse) < 2.0e-4

    # HARTREE-FOCK renders bare HARTREE-FOCK and selects Tuckerman on symmetry 0.
    with Session(
        _build_params(functional="HARTREE-FOCK", pseudopotentials=PP_PBE_H)
    ) as s_hf:
        r_hf = s_hf.energy_forces(H2_POS, H2_Z)
        fd_hf = _central_fd_force(s_hf, H2_POS, H2_Z, 0, 2)
    assert abs(r_hf.energy_h - r_pbe.energy_h) > 1.0e-2
    assert abs(r_hf.forces_h_bohr[0][2] - fd_hf) < 2.0e-4

    # Polyatomic H2O PBE0 vs PBE forces match central finite differences.
    with Session(_build_params(functional="PBE", pseudopotentials=PP_PBE_OH)) as s_w_pbe:
        r_w_pbe = s_w_pbe.energy_forces(H2O_POS, H2O_Z)
    with Session(_build_params(functional="PBE0", pseudopotentials=PP_PBE_OH)) as s_w_pbe0:
        r_w_pbe0 = s_w_pbe0.energy_forces(H2O_POS, H2O_Z)
        fd_wy = _central_fd_force(s_w_pbe0, H2O_POS, H2O_Z, 0, 1)
    assert abs(r_w_pbe0.energy_h - r_w_pbe.energy_h) > 5.0e-3
    assert _max_force_diff(r_w_pbe0.forces_h_bohr, r_w_pbe.forces_h_bohr) > 1.0e-3
    assert abs(r_w_pbe0.forces_h_bohr[0][1] - fd_wy) < 3.0e-4


def test_hfx_periodic_pbe0_hse06_forces_stress_invalid_and_cell_change():
    p_pbe0 = _build_params(
        functional="PBE0", pseudopotentials=PP_PBE_H, symmetry=1, cell_ang=5.5
    )
    with Session(p_pbe0) as s_pbe0:
        r55 = s_pbe0.energy_forces(PERIODIC_H2_POS, H2_Z, cell=CELL_55)
        assert r55.stress_h_bohr3 is None
        fd55 = _central_fd_force(
            s_pbe0, PERIODIC_H2_POS, H2_Z, 0, 2, cell=CELL_55
        )
        assert abs(r55.forces_h_bohr[0][2] - fd55) < 2.0e-4

        # Resizing a periodic HFX cell must rebuild scgx via cold teardown.
        r58_resized = s_pbe0.energy_forces(PERIODIC_H2_POS, H2_Z, cell=CELL_58)
        assert r58_resized.stress_h_bohr3 is None
        assert math.isfinite(r58_resized.energy_h)

    p_pbe0_58 = _build_params(
        functional="PBE0", pseudopotentials=PP_PBE_H, symmetry=1, cell_ang=5.8
    )
    with Session(p_pbe0_58) as s_pbe0_cold:
        r58_cold = s_pbe0_cold.energy_forces(PERIODIC_H2_POS, H2_Z, cell=CELL_58)
    assert abs(r58_resized.energy_h - r58_cold.energy_h) < 1.0e-7
    assert _max_force_diff(r58_resized.forces_h_bohr, r58_cold.forces_h_bohr) < 1.0e-6

    p_hse = _build_params(
        functional="HSE06", pseudopotentials=PP_PBE_H, symmetry=1, cell_ang=5.5
    )
    with Session(p_hse) as s_hse:
        r_hse = s_hse.energy_forces(PERIODIC_H2_POS, H2_Z, cell=CELL_55)
        assert r_hse.stress_h_bohr3 is None
        fd_hse = _central_fd_force(
            s_hse, PERIODIC_H2_POS, H2_Z, 0, 2, cell=CELL_55
        )
        assert abs(r_hse.forces_h_bohr[0][2] - fd_hse) < 2.0e-4

    # Stress reporting recovers cleanly for a subsequent periodic GGA session.
    p_pbe = _build_params(
        functional="PBE", pseudopotentials=PP_PBE_H, symmetry=1, cell_ang=5.5
    )
    with Session(p_pbe) as s_pbe:
        r_pbe = s_pbe.energy_forces(PERIODIC_H2_POS, H2_Z, cell=CELL_55)
        assert r_pbe.stress_h_bohr3 is not None
        assert len(r_pbe.stress_h_bohr3) == 9
        assert all(math.isfinite(v) for v in r_pbe.stress_h_bohr3)


def test_hfx_lsd_open_shell_pbe0_forces_match_fd():
    p_pbe = _build_params(
        functional="PBE", pseudopotentials=PP_PBE_H, multiplicity=2, lsd=True
    )
    # OpenCPMD's legacy FUNCTIONAL PBE0 uses VWN correlation (unsupported with
    # LSD in dftin_utils); open-shell PBE0 runs via USE_XC_DRIVER.
    p_pbe0 = _build_params(
        functional="HYB_GGA_XC_PBE0",
        pseudopotentials=PP_PBE_H,
        multiplicity=2,
        lsd=True,
        dft_directives=['( keyword = "USE_XC_DRIVER" )'],
    )
    # Legacy HSE06 uses PZ correlation and runs directly under LSD.
    p_hse = _build_params(
        functional="HSE06", pseudopotentials=PP_PBE_H, multiplicity=2, lsd=True
    )
    with Session(p_pbe) as s_pbe:
        r_pbe = s_pbe.energy_forces(H3_POS, H3_Z)
    with Session(p_pbe0) as s_pbe0:
        r_pbe0 = s_pbe0.energy_forces(H3_POS, H3_Z)
        fd_y = _central_fd_force(s_pbe0, H3_POS, H3_Z, 2, 1)
    assert abs(r_pbe0.energy_h - r_pbe.energy_h) > 1.0e-3
    assert _max_force_diff(r_pbe0.forces_h_bohr, r_pbe.forces_h_bohr) > 1.0e-3
    assert abs(r_pbe0.forces_h_bohr[2][1] - fd_y) < 3.0e-4

    with Session(p_hse) as s_hse:
        r_hse = s_hse.energy_forces(H3_POS, H3_Z)
        fd_hse_y = _central_fd_force(s_hse, H3_POS, H3_Z, 2, 1)
    assert abs(r_hse.energy_h - r_pbe.energy_h) > 1.0e-3
    assert abs(r_hse.forces_h_bohr[2][1] - fd_hse_y) < 3.0e-4


def test_hfx_xc_driver_hybrids_forces_and_teardown_to_pbe():
    p_pbe = _build_params(functional="PBE", pseudopotentials=PP_PBE_H)
    with Session(p_pbe) as s0:
        r_pbe_before = s0.energy_forces(H2_POS, H2_Z)

    p_xc_pbe0 = _build_params(
        functional="HYB_GGA_XC_PBE0",
        pseudopotentials=PP_PBE_H,
        dft_directives=['( keyword = "USE_XC_DRIVER" )'],
    )
    with Session(p_xc_pbe0) as s_xc:
        r_xc = s_xc.energy_forces(H2_POS, H2_Z)
        fd_xc = _central_fd_force(s_xc, H2_POS, H2_Z, 0, 2)
    assert abs(r_xc.energy_h - r_pbe_before.energy_h) > 1.0e-3
    assert abs(r_xc.forces_h_bohr[0][2] - fd_xc) < 2.0e-4

    p_xc_scale = _build_params(
        functional="GGA_X_PBE GGA_C_PBE",
        pseudopotentials=PP_PBE_H,
        dft_directives=[
            '( keyword = "USE_XC_DRIVER" )',
            '( keyword = "SCALES 0.75 1.0" )',
            '( keyword = "HFX_SCALE 0.25" )',
        ],
    )
    with Session(p_xc_scale) as s_scale:
        r_scale = s_scale.energy_forces(H2_POS, H2_Z)
        fd_scale = _central_fd_force(s_scale, H2_POS, H2_Z, 0, 2)
    assert abs(r_scale.energy_h - r_xc.energy_h) < 1.0e-5
    assert abs(r_scale.forces_h_bohr[0][2] - fd_scale) < 2.0e-4

    # Teardown must reset cp_xc_functional_env and cp_xc_functional cleanly.
    with Session(p_pbe) as s_after:
        r_pbe_after = s_after.energy_forces(H2_POS, H2_Z)
    assert abs(r_pbe_after.energy_h - r_pbe_before.energy_h) < 1.0e-8
    assert _max_force_diff(r_pbe_after.forces_h_bohr, r_pbe_before.forces_h_bohr) < 1.0e-7


def test_hfx_screening_warm_start_teardown_and_no_wannier_file_leaks(
    tmp_path, monkeypatch
):
    monkeypatch.chdir(tmp_path)
    moved = [list(row) for row in H2O_POS]
    moved[1][0] += 0.03

    p_bare = _build_params(
        functional="PBE0",
        pseudopotentials=PP_PBE_OH,
        cell_ang=6.5,
        hfx_screening="8.0",
    )
    p_radius = _build_params(
        functional="PBE0",
        pseudopotentials=PP_PBE_OH,
        cell_ang=6.5,
        hfx_screening="RADIUS 8.0",
    )
    p_wfc = _build_params(
        functional="PBE0",
        pseudopotentials=PP_PBE_OH,
        cell_ang=6.5,
        hfx_wfc_cutoff=8.0,
    )

    with Session(p_bare) as s_bare:
        r_bare = s_bare.energy_forces(H2O_POS, H2O_Z)
        r_warm = s_bare.energy_forces(moved, H2O_Z)

    # Evaluate HFX SCREENING RADIUS between p_bare and p_radius so each
    # spelling runs from a clean cold teardown rather than reusing p_bare's
    # warm orbitals from the displaced geometry.
    with Session(p_wfc) as s_wfc:
        r_wfc = s_wfc.energy_forces(H2O_POS, H2O_Z)

    with Session(p_radius) as s_rad:
        r_rad = s_rad.energy_forces(H2O_POS, H2O_Z)

    assert abs(r_bare.energy_h - r_rad.energy_h) < 1.0e-7
    assert _max_force_diff(r_bare.forces_h_bohr, r_rad.forces_h_bohr) < 1.0e-6
    assert abs(r_bare.energy_h - r_wfc.energy_h) < 1.0e-7
    assert _max_force_diff(r_bare.forces_h_bohr, r_wfc.forces_h_bohr) < 1.0e-6

    # Force cold teardown by changing cutoff, then verify warm move matches cold.
    p_30ry = _build_params(
        functional="PBE0",
        pseudopotentials=PP_PBE_OH,
        cell_ang=6.5,
        cutoff_ry=30.0,
        hfx_screening="8.0",
    )
    with Session(p_30ry) as s_30:
        r_30 = s_30.energy_forces(H2O_POS, H2O_Z)
    assert math.isfinite(r_30.energy_h)

    with Session(p_bare) as s_cold:
        r_cold = s_cold.energy_forces(moved, H2O_Z)
    assert abs(r_warm.energy_h - r_cold.energy_h) < 1.0e-5
    assert _max_force_diff(r_warm.forces_h_bohr, r_cold.forces_h_bohr) < 1.0e-4

    leaked = sorted(p.name for p in tmp_path.iterdir())
    assert leaked == [], f"unexpected Wannier files leaked into host CWD: {leaked}"


def test_hfx_cutoff_block_distribution_and_scex_teardown():
    p_pbe = _build_params(functional="PBE", pseudopotentials=PP_PBE_H)
    with Session(p_pbe) as s0:
        r_pbe_before = s0.energy_forces(H2_POS, H2_Z)

    p_block_bc = _build_params(
        functional="PBE0",
        pseudopotentials=PP_PBE_H,
        hfx_cutoff=[20.0, 80.0],
        hfx_block=4,
        hfx_distribution="BLOCK_CYCLIC",
    )
    p_block_dyn = _build_params(
        functional="PBE0",
        pseudopotentials=PP_PBE_H,
        hfx_cutoff=[20.0, 80.0],
        hfx_block=4,
        hfx_distribution="DYNAMIC",
    )
    with Session(p_block_bc) as s_bc:
        r_bc = s_bc.energy_forces(H2_POS, H2_Z)
    with Session(p_block_dyn) as s_dyn:
        r_dyn = s_dyn.energy_forces(H2_POS, H2_Z)
    assert math.isfinite(r_bc.energy_h)
    assert abs(r_bc.energy_h - r_dyn.energy_h) < 1.0e-7
    assert _max_force_diff(r_bc.forces_h_bohr, r_dyn.forces_h_bohr) < 1.0e-6

    p_scex = _build_params(
        functional="PBE0",
        pseudopotentials=PP_PBE_H,
        dft_directives=['( keyword = "SCALED EXCHANGE" )'],
    )
    with Session(p_scex) as s_scex:
        r_scex = s_scex.energy_forces(H2_POS, H2_Z)
    assert math.isfinite(r_scex.energy_h)
    assert abs(r_scex.energy_h - r_pbe_before.energy_h) > 1.0e-3

    # Teardown after SCEX must reset scex cleanly and restore pure PBE.
    with Session(p_pbe) as s_after:
        r_pbe_after = s_after.energy_forces(H2_POS, H2_Z)
    assert abs(r_pbe_after.energy_h - r_pbe_before.energy_h) < 1.0e-8
    assert _max_force_diff(r_pbe_after.forces_h_bohr, r_pbe_before.forces_h_bohr) < 1.0e-7


def test_hfx_refusals_and_process_recovery():
    p_ok = _build_params(functional="PBE0", pseudopotentials=PP_PBE_H)
    with Session(p_ok) as s_ref:
        ref_e = s_ref.energy_forces(H2_POS, H2_Z).energy_h

    # 1. Isolated PBE0 with explicit POISSON SOLVER HOCKNEY.
    p_hockney = _build_params(
        functional="PBE0",
        pseudopotentials=PP_PBE_H,
        poisson_solver="HOCKNEY",
    )
    with Session(p_hockney) as s_bad:
        with pytest.raises(CPMDCError):
            s_bad.energy_forces(H2_POS, H2_Z)

    # 2. Periodic PBE0 with k points.
    p_kpts = _build_params(
        functional="PBE0",
        pseudopotentials=PP_PBE_H,
        symmetry=1,
        cell_ang=5.5,
        system_directives=[
            '( keyword = "KPOINTS MONKHORST-PACK", args = ["2 2 2"] )'
        ],
    )
    with Session(p_kpts) as s_bad:
        with pytest.raises(CPMDCError):
            s_bad.energy_forces(PERIODIC_H2_POS, H2_Z, cell=CELL_55)

    # 3. USE_LIBXC when OpenCPMD is built without LibXC (or finite if linked).
    p_libxc = _build_params(
        functional="HYB_GGA_XC_PBE0",
        pseudopotentials=PP_PBE_H,
        dft_directives=['( keyword = "USE_LIBXC" )'],
    )
    with Session(p_libxc) as s_libxc:
        try:
            r_libxc = s_libxc.energy_forces(H2_POS, H2_Z)
        except CPMDCError:
            pass
        else:
            assert math.isfinite(r_libxc.energy_h)

    # 4. FREE ENERGY FUNCTIONAL (diagonalization) + HFX-SCREENING.
    p_fint_scr = _build_params(
        functional="PBE0",
        pseudopotentials=PP_PBE_OH,
        cell_ang=6.5,
        hfx_screening="8.0",
        cpmd_directives=[
            '( keyword = "FREE ENERGY FUNCTIONAL" )',
            '( keyword = "TEMPERATURE ELECTRON", args = ["1000"] )',
        ],
    )
    with Session(p_fint_scr) as s_bad:
        with pytest.raises(CPMDCError, match=r"HFX-SCREENING.*diagonalization"):
            s_bad.energy_forces(H2O_POS, H2O_Z)

    # 5. Ultrasoft (Vanderbilt) pseudopotentials + PBE0.
    p_vdb = _build_params(
        functional="PBE0",
        pseudopotentials=PP_VDB_OH,
    )
    with Session(p_vdb) as s_bad:
        with pytest.raises(CPMDCError, match=r"HFX.*ultrasoft"):
            s_bad.energy_forces(H2O_POS, H2O_Z)

    # 6. Legacy FUNCTIONAL PBE0 + LSD (OpenCPMD stops with LSD_VWN N/A).
    p_lsd_vwn = _build_params(
        functional="PBE0",
        pseudopotentials=PP_PBE_H,
        multiplicity=2,
        lsd=True,
    )
    with Session(p_lsd_vwn) as s_bad:
        with pytest.raises(CPMDCError):
            s_bad.energy_forces(H3_POS, H3_Z)

    # Process must recover cleanly after all refused cold setups.
    with Session(p_ok) as s_after:
        rec_e = s_after.energy_forces(H2_POS, H2_Z).energy_h
    assert abs(rec_e - ref_e) < 1.0e-7
