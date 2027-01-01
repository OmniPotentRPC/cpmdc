"""External homogeneous electric field forces on the PEF path.

OpenCPMD applies a static homogeneous electric field via the Berry-phase
electric enthalpy (``&SYSTEM EXTERNAL FIELD``) inside the orthogonal
Gamma-point forces driver. Static magnetic fields are not implemented on
OpenCPMD's ground-state SCF nuclear-force path.

These tests verify:
- parity against standalone ``cpmd.x`` (when available) on the identical deck,
- analytic nuclear forces against central finite differences for periodic
  cubic, tilted ``CELL VECTORS``, isolated Hockney, and spin-polarized LSD
  systems,
- field-off export invariance before and after finite-field sessions (proving
  teardown resets ``efield_utils`` SAVE work arrays, ``ddip``, and ``eefield``),
- warm-start continuation and cold ``PCG MINIMIZE`` convergence under a field,
- explicit refusal of unsupported ``KPOINTS`` and diagonalization combinations.
"""

from __future__ import annotations

import ctypes
import math
import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest

from cpmdc import CPMDCError, Session

ROOT = Path(__file__).resolve().parents[2]
BOHR_PER_ANGSTROM = 1.0 / 0.529177210903

WATER_POS = [
    [2.50, 2.50, 2.50],
    [3.26, 3.09, 2.50],
    [1.74, 3.09, 2.50],
]
WATER_Z = [8, 1, 1]

# Neutral bent hydroperoxyl radical (2A'', 13 valence electrons: 7 alpha, 6 beta),
# avoiding the cylindrical pi-orbital HOMO-LUMO degeneracy of linear OH (2Pi).
HO2_POS = [
    [2.50, 2.50, 2.50],
    [3.83, 2.50, 2.50],
    [4.07, 3.44, 2.50],
]
HO2_Z = [8, 8, 1]

PSEUDOS_OH = (
    '( element = "O", path = "O_MT_BLYP.psp", lmax = 1 ), '
    '( element = "H", path = "H_CVB_BLYP.psp", lmax = 0 )'
)

PERIODIC_CELL = [
    [6.0, 0.0, 0.0],
    [0.0, 6.0, 0.0],
    [0.0, 0.0, 6.0],
]
TILTED_CELL = [
    [6.0, 0.4, 0.0],
    [0.2, 5.8, 0.3],
    [0.0, 0.2, 6.2],
]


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


def _build_params(
    *,
    field: list[float] | None = None,
    cutoff_ry: float = 25.0,
    multiplicity: int = 1,
    symmetry: int | None = 1,
    cell_line: str = "cell = [6.0, 1.0, 1.0, 0.0, 0.0, 0.0]",
    system_directives: list[str] | None = None,
    cpmd_directives: list[str] | None = None,
    target: float = 1.0e-7,
    max_iter: int = 400,
) -> bytes:
    sys_parts = ["angstrom = true", cell_line]
    if symmetry is not None:
        sys_parts.insert(0, f"symmetry = {symmetry}")
    if field is not None:
        vals = ", ".join(repr(float(v)) for v in field)
        sys_parts.append(f"externalField = [{vals}]")
    if system_directives:
        sys_parts.append("directives = [ " + ", ".join(system_directives) + " ]")
    cpmd_parts = [
        "optimizeWavefunction = true",
        f"convergenceOrbitals = {target}",
        f"maxIter = {max_iter}",
    ]
    if cpmd_directives:
        cpmd_parts.append("directives = [ " + ", ".join(cpmd_directives) + " ]")
    text = (
        f'( functional = "BLYP", cutOffRy = {cutoff_ry}, task = "gradient",\n'
        f"  multiplicity = {multiplicity},\n"
        "  inputSections = [\n"
        f"    ( cpmd = ( {', '.join(cpmd_parts)} ) ),\n"
        '    ( dft = ( functional = "BLYP" ) ),\n'
        f"    ( system = ( {', '.join(sys_parts)} ) ),\n"
        f"    ( atoms = ( pseudopotentials = [ {PSEUDOS_OH} ] ) )\n"
        "  ] )"
    )
    return _encode(text)


def _energy_components(session: Session) -> _EnergyComponents:
    fn = session._lib.cpmdc_session_last_energy_components
    fn.argtypes = [ctypes.c_void_p, ctypes.POINTER(_EnergyComponents)]
    fn.restype = ctypes.c_int
    out = _EnergyComponents()
    rc = fn(session._handle, ctypes.byref(out))
    assert rc == 0
    assert out.valid != 0
    return out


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
    pseudo_dir: str,
    workdir: Path,
) -> tuple[float, list[list[float]]]:
    # Compose the exact standalone deck from the rendered method deck + step geometry.
    lines = method_deck.splitlines()
    out_lines: list[str] = []
    injected = False
    in_atoms = False
    for line in lines:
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

    pp_map = {
        8: ("*O_MT_BLYP.psp", " LMAX=P"),
        1: ("*H_CVB_BLYP.psp", " LMAX=S"),
    }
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
        stderr=subprocess.PIPE,
        text=True,
        check=True,
    )
    # Take the final TOTAL ENERGY (FINAL RESULTS); earlier matches are the pre-SCF guess.
    energy_matches = re.findall(
        r"TOTAL ENERGY\s*=\s*([+-]?\d+\.\d+(?:[EeDd][+-]?\d+)?)", proc.stdout
    )
    assert energy_matches, f"TOTAL ENERGY not found in cpmd.x output:\n{proc.stdout[-2000:]}"
    energy = float(energy_matches[-1].replace("D", "E").replace("d", "e"))

    forces: list[list[float]] = []
    geom_path = workdir / "GEOMETRY"
    if geom_path.is_file():
        for raw in geom_path.read_text(encoding="utf-8").splitlines():
            parts = raw.split()
            if len(parts) >= 6:
                forces.append(
                    [float(parts[j].replace("D", "E").replace("d", "e")) for j in (3, 4, 5)]
                )
    if len(forces) != len(numbers):
        # Fall back to the last printed nuclear-force block (FINAL RESULTS).
        blocks: list[list[list[float]]] = []
        current: list[list[float]] = []
        in_forces = False
        for line in proc.stdout.splitlines():
            if "ATOM" in line and "COORDINATES" in line and "FORCES" in line:
                if current:
                    blocks.append(current)
                current = []
                in_forces = True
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
                        [
                            float(m.group(i).replace("D", "E").replace("d", "e"))
                            for i in (1, 2, 3)
                        ]
                    )
                elif current and line.strip().startswith("*"):
                    blocks.append(current)
                    current = []
                    in_forces = False
        if current:
            blocks.append(current)
        forces = blocks[-1] if blocks else []
    assert len(forces) == len(numbers), f"parsed {len(forces)} forces:\n{proc.stdout[-2000:]}"
    return energy, forces


def _central_fd_force(
    session: Session,
    positions: list[list[float]],
    numbers: list[int],
    cell: list[list[float]] | None,
    atom_index: int,
    axis: int,
    delta_ang: float = 0.002,
) -> float:
    plus = [row[:] for row in positions]
    minus = [row[:] for row in positions]
    plus[atom_index][axis] += delta_ang
    minus[atom_index][axis] -= delta_ang
    e_plus = session.energy_forces(plus, numbers, cell=cell).energy_h
    e_minus = session.energy_forces(minus, numbers, cell=cell).energy_h
    return -(e_plus - e_minus) / (2.0 * delta_ang * BOHR_PER_ANGSTROM)


def test_extfield_rejects_wrong_length_params():
    bad = _encode(
        '( functional = "BLYP", cutOffRy = 25.0, task = "gradient",\n'
        "  inputSections = [\n"
        "    ( system = ( symmetry = 1, angstrom = true,\n"
        "        cell = [6.0, 1.0, 1.0, 0.0, 0.0, 0.0],\n"
        "        externalField = [0.005, 0.003] ) ),\n"
        f"    ( atoms = ( pseudopotentials = [ {PSEUDOS_OH} ] ) ) ] )"
    )
    with pytest.raises(CPMDCError):
        Session(bad)


@pytest.fixture
def _needs_live_opencpmd(opencpmd):
    if not opencpmd:
        pytest.skip("the reference well has no electrons")
    if not os.environ.get("CPMDC_PSEUDO_DIR"):
        pytest.skip("CPMDC_PSEUDO_DIR is not set")


def test_extfield_matches_standalone_cpmd_energy_and_forces(
    _needs_live_opencpmd, tmp_path, monkeypatch
):
    field = [0.005, -0.003, 0.004]
    p_zero = _build_params(
        field=None, cpmd_directives=['( keyword = "CENTER MOLECULE OFF" )']
    )
    p_field = _build_params(
        field=field, cpmd_directives=['( keyword = "CENTER MOLECULE OFF" )']
    )

    with Session(p_zero) as s_zero:
        r_zero = s_zero.energy_forces(WATER_POS, WATER_Z, cell=PERIODIC_CELL)
        c_zero = _energy_components(s_zero)

    deck_file = tmp_path / "embed.inp"
    monkeypatch.setenv("CPMDC_DECK_OUT", str(deck_file))
    with Session(p_field) as s_field:
        r_field = s_field.energy_forces(WATER_POS, WATER_Z, cell=PERIODIC_CELL)
        c_field = _energy_components(s_field)

    assert c_zero.eefield == 0.0
    assert math.isfinite(c_field.eefield)
    assert abs(c_field.eefield) > 1.0e-5
    assert abs(r_field.energy_h - r_zero.energy_h) > 1.0e-5
    max_df = max(
        abs(r_field.forces_h_bohr[i][k] - r_zero.forces_h_bohr[i][k])
        for i in range(len(WATER_Z))
        for k in range(3)
    )
    assert max_df > 1.0e-3

    cpmd_bin = _find_standalone_cpmd()
    if cpmd_bin is not None:
        standalone_dir = tmp_path / "standalone"
        standalone_dir.mkdir()
        e_sa, f_sa = _run_standalone_cpmd(
            cpmd_bin,
            deck_file.read_text(encoding="utf-8"),
            WATER_POS,
            WATER_Z,
            os.environ["CPMDC_PSEUDO_DIR"],
            standalone_dir,
        )
        assert abs(r_field.energy_h - e_sa) < 1.0e-6
        for i in range(len(WATER_Z)):
            for k in range(3):
                assert abs(r_field.forces_h_bohr[i][k] - f_sa[i][k]) < 1.0e-5


def test_extfield_nuclear_forces_match_finite_difference_periodic(_needs_live_opencpmd):
    params = _build_params(field=[0.008, -0.004, 0.006], target=1.0e-7)
    with Session(params) as session:
        res = session.energy_forces(WATER_POS, WATER_Z, cell=PERIODIC_CELL)
        for atom_idx, axis in ((0, 0), (0, 2), (1, 1), (2, 0)):
            fd = _central_fd_force(
                session, WATER_POS, WATER_Z, PERIODIC_CELL, atom_idx, axis
            )
            assert abs(res.forces_h_bohr[atom_idx][axis] - fd) < 2.0e-4


def test_extfield_tilted_cell_vectors_forces_match_finite_difference(_needs_live_opencpmd):
    # Exercises setdip with CELL VECTORS (lcell%tcellrefvec) while cpmdc sets cntl%tpres.
    cell_vec_line = (
        "cell = [6.0, 0.4, 0.0, 0.2, 5.8, 0.3, 0.0, 0.2, 6.2], cellVectors = true"
    )
    params = _build_params(
        field=[0.006, 0.004, -0.005],
        symmetry=None,
        cell_line=cell_vec_line,
        target=1.0e-7,
    )
    with Session(params) as session:
        res = session.energy_forces(WATER_POS, WATER_Z, cell=TILTED_CELL)
        comps = _energy_components(session)
        assert abs(comps.eefield) > 1.0e-5
        for atom_idx, axis in ((0, 0), (1, 2)):
            fd = _central_fd_force(
                session, WATER_POS, WATER_Z, TILTED_CELL, atom_idx, axis
            )
            assert abs(res.forces_h_bohr[atom_idx][axis] - fd) < 3.0e-4


def test_extfield_isolated_hockney_and_lsd_forces_match_finite_difference(
    _needs_live_opencpmd,
):
    iso_params = _build_params(
        field=[0.006, 0.0, 0.004],
        symmetry=0,
        cell_line="cell = [6.0, 1.0, 1.0, 0.0, 0.0, 0.0]",
        system_directives=['( keyword = "POISSON SOLVER HOCKNEY" )'],
        cpmd_directives=['( keyword = "CENTER MOLECULE OFF" )'],
        target=1.0e-7,
    )
    with Session(iso_params) as session:
        res = session.energy_forces(WATER_POS, WATER_Z)
        comps = _energy_components(session)
        assert abs(comps.eefield) > 1.0e-5
        fd_x = _central_fd_force(session, WATER_POS, WATER_Z, None, 0, 0)
        fd_z = _central_fd_force(session, WATER_POS, WATER_Z, None, 1, 2)
        assert abs(res.forces_h_bohr[0][0] - fd_x) < 2.0e-4
        assert abs(res.forces_h_bohr[1][2] - fd_z) < 2.0e-4

    lsd_params = _build_params(
        field=[0.005, 0.0, 0.003],
        multiplicity=2,
        symmetry=1,
        cell_line="cell = [6.0, 1.0, 1.0, 0.0, 0.0, 0.0]",
        target=1.0e-7,
    )
    with Session(lsd_params) as session:
        res = session.energy_forces(HO2_POS, HO2_Z, cell=PERIODIC_CELL)
        comps = _energy_components(session)
        assert abs(comps.eefield) > 1.0e-6
        fd_x = _central_fd_force(session, HO2_POS, HO2_Z, PERIODIC_CELL, 2, 0)
        assert abs(res.forces_h_bohr[2][0] - fd_x) < 2.0e-4


def test_extfield_off_export_path_unchanged_before_and_after_field_session(
    _needs_live_opencpmd,
):
    p_zero = _build_params(field=None, cutoff_ry=25.0)
    p_field_a = _build_params(field=[0.005, 0.0, 0.0], cutoff_ry=25.0)
    p_field_b = _build_params(field=[0.0, 0.007, -0.003], cutoff_ry=30.0)

    with Session(p_zero) as s0:
        r0 = s0.energy_forces(WATER_POS, WATER_Z, cell=PERIODIC_CELL)
        c0 = _energy_components(s0)
        assert c0.eefield == 0.0

    with Session(p_field_a) as sa:
        ra = sa.energy_forces(WATER_POS, WATER_Z, cell=PERIODIC_CELL)
        ca = _energy_components(sa)
        assert abs(ca.eefield) > 1.0e-5

    # Different cutoff and field vector after teardown rebuilds efield_utils SAVE maps.
    with Session(p_field_b) as sb:
        rb = sb.energy_forces(WATER_POS, WATER_Z, cell=PERIODIC_CELL)
        cb = _energy_components(sb)
        assert abs(cb.eefield) > 1.0e-5
        assert abs(rb.energy_h - ra.energy_h) > 1.0e-5

    with Session(p_zero) as s0_after:
        r0_after = s0_after.energy_forces(WATER_POS, WATER_Z, cell=PERIODIC_CELL)
        c0_after = _energy_components(s0_after)
        assert c0_after.eefield == 0.0
        assert abs(r0_after.energy_h - r0.energy_h) < 1.0e-9
        for i in range(len(WATER_Z)):
            for k in range(3):
                assert abs(r0_after.forces_h_bohr[i][k] - r0.forces_h_bohr[i][k]) < 1.0e-8


def test_extfield_warm_start_and_pcg_minimize_converge(_needs_live_opencpmd):
    field = [0.006, -0.002, 0.005]
    moved = [row[:] for row in WATER_POS]
    moved[1][0] += 0.03
    moved[2][2] -= 0.02

    p_odiis = _build_params(field=field, target=1.0e-7)
    p_pcg = _build_params(
        field=field,
        cpmd_directives=['( keyword = "PCG MINIMIZE" )'],
        target=1.0e-7,
    )

    with Session(p_odiis) as s_warm:
        s_warm.energy_forces(WATER_POS, WATER_Z, cell=PERIODIC_CELL)
        r_warm = s_warm.energy_forces(moved, WATER_Z, cell=PERIODIC_CELL)
        c_warm = _energy_components(s_warm)

    # Cold PCG MINIMIZE exercises the force-based line search and eback restore.
    with Session(p_pcg) as s_pcg:
        r_pcg = s_pcg.energy_forces(moved, WATER_Z, cell=PERIODIC_CELL)
        c_pcg = _energy_components(s_pcg)

    assert abs(r_warm.energy_h - r_pcg.energy_h) < 1.0e-6
    assert abs(c_warm.eefield - c_pcg.eefield) < 1.0e-6
    for i in range(len(WATER_Z)):
        for k in range(3):
            assert abs(r_warm.forces_h_bohr[i][k] - r_pcg.forces_h_bohr[i][k]) < 2.0e-5


def test_extfield_refuses_unsupported_kpoints_and_diagonalization(_needs_live_opencpmd):
    p_kpts = _build_params(
        field=[0.005, 0.0, 0.0],
        system_directives=[
            '( keyword = "KPOINTS MONKHORST-PACK", args = ["2 2 2"] )'
        ],
    )
    with Session(p_kpts) as s_kpts:
        with pytest.raises(CPMDCError, match=r"EXTERNAL FIELD.*k points"):
            s_kpts.energy_forces(WATER_POS, WATER_Z, cell=PERIODIC_CELL)

    p_fint = _build_params(
        field=[0.005, 0.0, 0.0],
        cpmd_directives=[
            '( keyword = "FREE ENERGY FUNCTIONAL" )',
            '( keyword = "TEMPERATURE ELECTRON", args = ["1000"] )',
        ],
    )
    with Session(p_fint) as s_fint:
        with pytest.raises(CPMDCError, match=r"EXTERNAL FIELD.*diagonalization"):
            s_fint.energy_forces(WATER_POS, WATER_Z, cell=PERIODIC_CELL)

    # Process recovers cleanly for a supported evaluation after refused cold setups.
    p_ok = _build_params(field=[0.005, 0.0, 0.0])
    with Session(p_ok) as s_ok:
        res = s_ok.energy_forces(WATER_POS, WATER_Z, cell=PERIODIC_CELL)
        assert math.isfinite(res.energy_h)
