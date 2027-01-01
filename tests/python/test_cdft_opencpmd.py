"""Constrained DFT (CDFT) nuclear forces on the PEF OpenCPMD embed path.

Covers Hirshfeld charge CDFT, Gaussian-weight WGAUSS CDFT, spin CDFT
(``CDFT SPIN``), dual charge+spin CDFT (``CDFT ALL``), diagonalization SCF
(``FREE ENERGY FUNCTIONAL`` / ``updrho``), interleaved species remapping,
warm geometry moves and cold teardown back to unconstrained SCF, periodic
CDFT with ``stress is None``, zero scratch file leaks under ``WOUT``,
pre-SCF refusals, linear-response refusals, and standalone ``cpmd.x`` parity.
These tests require a library linked to OpenCPMD and ``CPMDC_PSEUDO_DIR``;
they skip otherwise.
"""

from __future__ import annotations

import math
import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest

import cpmdc
from cpmdc import CPMDCError, CPMDCUnsupportedResponse, Session

ROOT = Path(__file__).resolve().parents[2]

H2O_O_FIRST = (
    [[3.0, 3.0, 3.0], [3.76, 3.59, 3.0], [2.24, 3.59, 3.0]],
    [8, 1, 1],
)
H2O_INTERLEAVED = (
    [[3.76, 3.59, 3.0], [3.0, 3.0, 3.0], [2.24, 3.59, 3.0]],
    [1, 8, 1],
)
H2_STRETCHED = (
    [[3.0, 3.0, 2.25], [3.0, 3.0, 3.75]],
    [1, 1],
)
PERIODIC_CELL = [
    [6.0, 0.0, 0.0],
    [0.0, 6.0, 0.0],
    [0.0, 0.0, 6.0],
]

PSEUDOPOTENTIALS = {
    "H2O": '( element = "O", path = "O_MT_BLYP.psp", lmax = 1 ), '
    '( element = "H", path = "H_CVB_BLYP.psp", lmax = 0 )',
    "H2": '( element = "H", path = "H_CVB_BLYP.psp", lmax = 0 )',
}

DECK_TEMPLATE = """( functional = "BLYP", cutOffRy = {cutoff}, task = "gradient",
  multiplicity = {multiplicity},
  inputSections = [
    ( cpmd = ( optimizeWavefunction = true, convergenceOrbitals = {tolog},
        maxIter = 400, directives = [ {cpmd_directives} ] ) ),
    ( dft = ( functional = "BLYP", lsd = {lsd} ) ),
    ( system = ( symmetry = {symmetry}, angstrom = true,
        cell = [6.0, 1.0, 1.0, 0.0, 0.0, 0.0],
        directives = [ {system_directives} ] ) ),
    ( atoms = ( pseudopotentials = [ {pseudopotentials} ] ) ) ] )"""

CENTER_OFF = '( keyword = "CENTER MOLECULE OFF" )'
HOCKNEY = '( keyword = "POISSON SOLVER HOCKNEY" )'


@pytest.fixture(autouse=True)
def _needs_opencpmd(opencpmd):
    if not opencpmd:
        pytest.skip("the reference well has no electrons")
    if not os.environ.get("CPMDC_PSEUDO_DIR"):
        pytest.skip("CPMDC_PSEUDO_DIR is not set")


def _encode(
    system: str,
    *,
    cpmd_directives: tuple[str, ...] = (),
    system_directives: tuple[str, ...] = (),
    periodic: bool = False,
    lsd: bool = False,
    multiplicity: int = 1,
    cutoff: float = 30.0,
    tolog: float = 1.0e-7,
) -> bytes:
    capnp = shutil.which("capnp")
    if capnp is None:
        pytest.skip("put capnp on PATH to encode the deck")
    cpmd_all = (CENTER_OFF, *cpmd_directives)
    sys_all = system_directives if periodic else (HOCKNEY, *system_directives)
    text = DECK_TEMPLATE.format(
        cutoff=cutoff,
        multiplicity=multiplicity,
        tolog=tolog,
        cpmd_directives=", ".join(cpmd_all),
        lsd=str(lsd).lower(),
        symmetry=1 if periodic else 0,
        system_directives=", ".join(sys_all),
        pseudopotentials=PSEUDOPOTENTIALS[system],
    )
    return subprocess.run(
        [capnp, "encode", str(ROOT / "schema" / "Potentials.capnp"), "CPMDParams"],
        input=text.encode("utf-8"),
        stdout=subprocess.PIPE,
        check=True,
    ).stdout


def _fd_force_component(
    session: Session,
    positions: list[list[float]],
    numbers: list[int],
    atom: int,
    axis: int,
    *,
    step_ang: float = 5.0e-4,
    cell: list[list[float]] | None = None,
) -> float:
    moved = [list(row) for row in positions]
    moved[atom][axis] += step_ang
    e_plus = session.energy_forces(moved, numbers, cell=cell).energy_h
    moved[atom][axis] -= 2.0 * step_ang
    e_minus = session.energy_forces(moved, numbers, cell=cell).energy_h
    return -(e_plus - e_minus) / (2.0 * step_ang) * cpmdc.BOHR_TO_ANGSTROM


def _cdft_charge_h2o_params(
    *,
    acceptor: int = 2,
    donor: int = 3,
    nc: float = 0.35,
    wgauss: str | None = None,
    periodic: bool = False,
    extra_cpmd: tuple[str, ...] = (),
    cutoff: float = 35.0,
) -> bytes:
    cpmd = (
        f'( keyword = "CDFT NEWTON", args = ["{nc} 0.0 60"] )',
        '( keyword = "CONVERGENCE CONSTRAINT", args = ["1.0e-6"] )',
        *extra_cpmd,
    )
    sys_dirs = [
        f'( keyword = "ACCEPTOR 1", args = ["{acceptor}"] )',
        f'( keyword = "DONOR 1", args = ["{donor}"] )',
    ]
    if wgauss is not None:
        sys_dirs.append(wgauss)
    return _encode(
        "H2O",
        cpmd_directives=cpmd,
        system_directives=tuple(sys_dirs),
        periodic=periodic,
        cutoff=cutoff,
    )


def test_cdft_hirshfeld_charge_forces_match_finite_difference():
    pos, z = H2O_O_FIRST
    bare_params = _encode("H2O", cutoff=35.0)
    with Session(bare_params) as bare_session:
        bare = bare_session.energy_forces(pos, z)

    cdft_params = _cdft_charge_h2o_params(cutoff=35.0)
    with Session(cdft_params) as session:
        res = session.energy_forces(pos, z)
        # Charge constraint between H1 and H2 must break symmetry and shift forces.
        assert res.energy_h > bare.energy_h + 1.0e-4
        delta_fx = abs(res.forces_h_bohr[1][0] - bare.forces_h_bohr[1][0])
        assert delta_fx > 5.0e-4
        for atom in (0, 1, 2):
            for axis in (0, 1):
                fd = _fd_force_component(session, pos, z, atom, axis)
                assert res.forces_h_bohr[atom][axis] == pytest.approx(
                    fd, rel=2.0e-2, abs=1.5e-3
                )
        # Analytic CDFT force must track the constrained FD far closer than the bare force.
        fd_h1_x = _fd_force_component(session, pos, z, 1, 0)
        assert abs(res.forces_h_bohr[1][0] - fd_h1_x) < 0.25 * abs(
            bare.forces_h_bohr[1][0] - fd_h1_x
        )


def test_cdft_wgauss_forces_match_finite_difference():
    pos, z = H2O_O_FIRST
    params = _cdft_charge_h2o_params(
        wgauss='( keyword = "WGAUSS 1", args = ["1.2"] )',
        cutoff=35.0,
    )
    with Session(params) as session:
        res = session.energy_forces(pos, z)
        for atom in (0, 1, 2):
            fd = _fd_force_component(session, pos, z, atom, 0)
            assert res.forces_h_bohr[atom][0] == pytest.approx(
                fd, rel=2.0e-2, abs=1.5e-3
            )


def test_cdft_spin_forces_match_finite_difference():
    pos, z = H2_STRETCHED
    bare_params = _encode("H2", lsd=True, multiplicity=1, cutoff=35.0)
    with Session(bare_params) as bare_session:
        bare = bare_session.energy_forces(pos, z)

    params = _encode(
        "H2",
        cpmd_directives=(
            '( keyword = "CDFT SPIN NEWTON", args = ["0.40 0.05 60"] )',
            '( keyword = "CONVERGENCE CONSTRAINT", args = ["1.0e-6"] )',
        ),
        system_directives=(
            '( keyword = "ACCEPTOR 1", args = ["1"] )',
            '( keyword = "DONOR 1", args = ["2"] )',
        ),
        lsd=True,
        multiplicity=1,
        cutoff=35.0,
    )
    with Session(params) as session:
        res = session.energy_forces(pos, z)
        fd_0_z = _fd_force_component(session, pos, z, 0, 2)
        fd_1_z = _fd_force_component(session, pos, z, 1, 2)
        assert abs(res.forces_h_bohr[0][2] - bare.forces_h_bohr[0][2]) > 5.0e-4
        assert res.forces_h_bohr[0][2] == pytest.approx(fd_0_z, rel=2.0e-2, abs=1.5e-3)
        assert res.forces_h_bohr[1][2] == pytest.approx(fd_1_z, rel=2.0e-2, abs=1.5e-3)


def test_cdft_dual_all_forces_match_finite_difference():
    pos, z = H2_STRETCHED
    params = _encode(
        "H2",
        cpmd_directives=(
            '( keyword = "CDFT ALL NEWTON", args = ["0.15 0.30 0.05 0.05 80"] )',
            '( keyword = "CONVERGENCE CONSTRAINT", args = ["1.0e-6"] )',
            '( keyword = "VGFACTOR", args = ["1.0 0.2"] )',
        ),
        system_directives=(
            '( keyword = "ACCEPTOR 1", args = ["1"] )',
            '( keyword = "DONOR 1", args = ["2"] )',
        ),
        lsd=True,
        multiplicity=1,
        cutoff=35.0,
    )
    with Session(params) as session:
        res = session.energy_forces(pos, z)
        fd_0_z = _fd_force_component(session, pos, z, 0, 2)
        fd_1_z = _fd_force_component(session, pos, z, 1, 2)
        assert res.forces_h_bohr[0][2] == pytest.approx(fd_0_z, rel=2.0e-2, abs=1.5e-3)
        assert res.forces_h_bohr[1][2] == pytest.approx(fd_1_z, rel=2.0e-2, abs=1.5e-3)


def test_cdft_diagonalization_updrho_forces_match_finite_difference():
    pos, z = H2O_O_FIRST
    params = _cdft_charge_h2o_params(
        extra_cpmd=(
            '( keyword = "FREE ENERGY FUNCTIONAL" )',
            '( keyword = "BOGOLIUBOV CORRECTION OFF" )',
            '( keyword = "TEMPERATURE ELECTRON", args = ["1000"] )',
        ),
        cutoff=30.0,
    )
    with Session(params) as session:
        res = session.energy_forces(pos, z)
        fd_h1_x = _fd_force_component(session, pos, z, 1, 0)
        assert res.forces_h_bohr[1][0] == pytest.approx(fd_h1_x, rel=2.0e-2, abs=1.5e-3)


def test_cdft_interleaved_species_remapping_matches_canonical_order():
    pos_o, z_o = H2O_O_FIRST
    pos_i, z_i = H2O_INTERLEAVED
    # In H2O_O_FIRST: O=1, H1=2, H2=3 -> ACCEPTOR=2 (H1), DONOR=3 (H2).
    params_o = _cdft_charge_h2o_params(acceptor=2, donor=3, cutoff=30.0)
    # In H2O_INTERLEAVED: H1=1, O=2, H2=3 -> ACCEPTOR=1 (H1), DONOR=3 (H2).
    params_i = _cdft_charge_h2o_params(acceptor=1, donor=3, cutoff=30.0)
    with Session(params_o) as s_o:
        res_o = s_o.energy_forces(pos_o, z_o)
    with Session(params_i) as s_i:
        res_i = s_i.energy_forces(pos_i, z_i)
    assert res_i.energy_h == pytest.approx(res_o.energy_h, abs=1.0e-7)
    # Map interleaved indices [H1, O, H2] -> canonical [O, H1, H2]: [1, 0, 2].
    for idx_i, idx_o in ((0, 1), (1, 0), (2, 2)):
        for axis in range(3):
            assert res_i.forces_h_bohr[idx_i][axis] == pytest.approx(
                res_o.forces_h_bohr[idx_o][axis], abs=1.0e-5
            )


def test_cdft_warm_move_and_cold_teardown_to_unconstrained():
    pos, z = H2O_O_FIRST
    moved = [list(row) for row in pos]
    moved[1][0] += 0.03

    bare_params = _encode("H2O", cutoff=30.0)
    with Session(bare_params) as s_bare:
        bare_ref = s_bare.energy_forces(pos, z)

    cdft_params = _cdft_charge_h2o_params(cutoff=30.0)
    with Session(cdft_params) as s_cdft:
        first = s_cdft.energy_forces(pos, z)
        second = s_cdft.energy_forces(moved, z)
        assert math.isfinite(first.energy_h)
        assert math.isfinite(second.energy_h)
        assert abs(second.energy_h - first.energy_h) > 1.0e-5

    # Teardown back to an unconstrained deck must reproduce the bare reference.
    with Session(bare_params) as s_after:
        after = s_after.energy_forces(pos, z)
    assert after.energy_h == pytest.approx(bare_ref.energy_h, abs=1.0e-8)
    for atom in range(3):
        for axis in range(3):
            assert after.forces_h_bohr[atom][axis] == pytest.approx(
                bare_ref.forces_h_bohr[atom][axis], abs=1.0e-6
            )


def test_cdft_periodic_forces_match_fd_and_omit_stress():
    pos, z = H2O_O_FIRST
    params = _cdft_charge_h2o_params(periodic=True, cutoff=35.0)
    with Session(params) as session:
        res = session.energy_forces(pos, z, cell=PERIODIC_CELL)
        assert res.stress_h_bohr3 is None
        fd_h1_x = _fd_force_component(session, pos, z, 1, 0, cell=PERIODIC_CELL)
        assert res.forces_h_bohr[1][0] == pytest.approx(fd_h1_x, rel=2.0e-2, abs=1.5e-3)


def test_cdft_wout_writes_no_restart_or_weight_files(tmp_path, monkeypatch):
    pos, z = H2O_O_FIRST
    params = _cdft_charge_h2o_params(
        extra_cpmd=('( keyword = "WOUT", args = ["0.5 1"] )',),
        cutoff=25.0,
    )
    monkeypatch.chdir(tmp_path)
    with Session(params) as session:
        res = session.energy_forces(pos, z)
        assert math.isfinite(res.energy_h)
    leaked = sorted(p.name for p in tmp_path.iterdir())
    assert leaked == [], f"unexpected files written during CDFT eval: {leaked}"


@pytest.mark.parametrize(
    (
        "system",
        "positions",
        "numbers",
        "cpmd_dirs",
        "sys_dirs",
        "lsd",
        "mult",
        "pattern",
    ),
    [
        (
            "H2O",
            H2O_O_FIRST[0],
            H2O_O_FIRST[1],
            ('( keyword = "CDFT HDA NEWTON", args = ["0.2 0.0 20", "0.2"] )',),
            (
                '( keyword = "ACCEPTOR 1", args = ["2"] )',
                '( keyword = "DONOR 1", args = ["3"] )',
            ),
            False,
            1,
            "HDA",
        ),
        (
            "H2",
            H2_STRETCHED[0],
            H2_STRETCHED[1],
            ('( keyword = "CDFT SPIN NEWTON", args = ["0.2 0.05 20"] )',),
            (
                '( keyword = "ACCEPTOR 1", args = ["1"] )',
                '( keyword = "DONOR 1", args = ["2"] )',
            ),
            False,
            1,
            "LSD",
        ),
        (
            "H2",
            H2_STRETCHED[0],
            H2_STRETCHED[1],
            ('( keyword = "CDFT ALL DEKKER", args = ["0.1 0.1 0.0 0.0 20"] )',),
            (
                '( keyword = "ACCEPTOR 1", args = ["1"] )',
                '( keyword = "DONOR 1", args = ["2"] )',
            ),
            True,
            1,
            "Dekker",
        ),
        (
            "H2O",
            H2O_O_FIRST[0],
            H2O_O_FIRST[1],
            ('( keyword = "CDFT NEWTON", args = ["0.2 0.0 20"] )',),
            ('( keyword = "DONOR 1", args = ["3"] )',),
            False,
            1,
            "ACCEPTOR",
        ),
        (
            "H2O",
            H2O_O_FIRST[0],
            H2O_O_FIRST[1],
            ('( keyword = "CDFT NEWTON", args = ["0.2 0.0 20"] )',),
            (
                '( keyword = "ACCEPTOR 1", args = ["9"] )',
                '( keyword = "DONOR 1", args = ["3"] )',
            ),
            False,
            1,
            "outside 1\\.\\.n_atoms|outside 1\\.\\.nat",
        ),
        (
            "H2O",
            H2O_O_FIRST[0],
            H2O_O_FIRST[1],
            ('( keyword = "CDFT NEWTON", args = ["0.2 0.0 20"] )',),
            (
                '( keyword = "ACCEPTOR 1", args = ["2"] )',
                '( keyword = "DONOR 1", args = ["3"] )',
                '( keyword = "WGAUSS 1", args = ["-1.0"] )',
            ),
            False,
            1,
            "WGAUSS",
        ),
        (
            "H2O",
            H2O_O_FIRST[0],
            H2O_O_FIRST[1],
            ('( keyword = "CDFT NEWTON", args = ["0.2 0.0 20"] )',),
            (
                '( keyword = "ACCEPTOR 1", args = ["2"] )',
                '( keyword = "DONOR 1", args = ["3"] )',
                '( keyword = "WGAUSS 3", args = ["1.0", "1.0", "1.0"] )',
            ),
            False,
            1,
            "WGAUSS",
        ),
        (
            "H2O",
            H2O_O_FIRST[0],
            H2O_O_FIRST[1],
            ('( keyword = "CDFT NEWTON", args = ["0.2 0.0 20"] )',),
            (
                '( keyword = "ACCEPTOR 1", args = ["2"] )',
                '( keyword = "DONOR 1", args = ["3"] )',
                '( keyword = "KPOINTS MONKHORST-PACK", args = ["2 2 2"] )',
            ),
            False,
            1,
            "k points",
        ),
    ],
)
def test_cdft_unsupported_configurations_refused_before_scf(
    system, positions, numbers, cpmd_dirs, sys_dirs, lsd, mult, pattern
):
    params = _encode(
        system,
        cpmd_directives=cpmd_dirs,
        system_directives=sys_dirs,
        periodic="KPOINTS" in " ".join(sys_dirs),
        lsd=lsd,
        multiplicity=mult,
        cutoff=25.0,
    )
    cell = PERIODIC_CELL if "KPOINTS" in " ".join(sys_dirs) else None
    with Session(params) as session, pytest.raises(CPMDCError, match=pattern):
        session.energy_forces(positions, numbers, cell=cell)


@pytest.mark.parametrize("call", ["polarizability", "hessian"])
def test_cdft_refuses_linear_response(call):
    pos, z = H2O_O_FIRST
    params = _cdft_charge_h2o_params(cutoff=25.0)
    with (
        Session(params) as session,
        pytest.raises(CPMDCUnsupportedResponse, match="constrained DFT"),
    ):
        getattr(session, call)(pos, z)


def test_cdft_matches_standalone_cpmd_binary(tmp_path, monkeypatch):
    cpmd_bin = os.environ.get("CPMDC_STANDALONE_CPMD")
    if not cpmd_bin or not Path(cpmd_bin).is_file():
        pytest.skip("CPMDC_STANDALONE_CPMD is not set")
    pp_dir = os.environ["CPMDC_PSEUDO_DIR"]
    monkeypatch.setenv("CPMDC_RECENTER", "off")
    pos, z = H2O_O_FIRST
    params = _cdft_charge_h2o_params(cutoff=30.0)
    with Session(params) as session:
        embed = session.energy_forces(pos, z)

    deck = f"""&CPMD
 OPTIMIZE WAVEFUNCTION
 PRINT FORCES ON
 CENTER MOLECULE OFF
 CONVERGENCE ORBITALS
  1.0e-7
 MAXITER
  400
 CDFT NEWTON
  0.35 0.0 60
 CONVERGENCE CONSTRAINT
  1.0e-6
&END
&DFT
 FUNCTIONAL BLYP
&END
&SYSTEM
 SYMMETRY
  0
 POISSON SOLVER HOCKNEY
 ANGSTROM
 CELL
  6.0 1.0 1.0 0.0 0.0 0.0
 CUTOFF
  30.0
 ACCEPTOR 1
  2
 DONOR 1
  3
&END
&ATOMS
*O_MT_BLYP.psp
 LMAX=P
  1
  {pos[0][0]:.8f} {pos[0][1]:.8f} {pos[0][2]:.8f}
*H_CVB_BLYP.psp
 LMAX=S
  2
  {pos[1][0]:.8f} {pos[1][1]:.8f} {pos[1][2]:.8f}
  {pos[2][0]:.8f} {pos[2][1]:.8f} {pos[2][2]:.8f}
&END
"""
    inp = tmp_path / "cdft.in"
    inp.write_text(deck, encoding="utf-8")
    env = os.environ.copy()
    env["CPMD_PP_LIBRARY_PATH"] = pp_dir.rstrip("/") + "/"
    proc = subprocess.run(
        [cpmd_bin, str(inp), pp_dir.rstrip("/") + "/"],
        cwd=tmp_path,
        env=env,
        capture_output=True,
        text=True,
        check=True,
    )
    out = proc.stdout
    e_matches = re.findall(r"TOTAL ENERGY\s*=\s*([-+0-9.EeDd]+)", out)
    assert e_matches, "standalone cpmd.x did not report TOTAL ENERGY"
    standalone_e = float(e_matches[-1].replace("D", "E"))
    assert embed.energy_h == pytest.approx(standalone_e, abs=1.0e-6)

    # Parse nuclear forces from the last ATOM COORDINATES GRADIENTS (-FORCES) block.
    # wrgeof prints coordinates and fion with format (1X,I3,1X,A2,3(F8.4),1X,3(1PE11.3)).
    matches = list(
        re.finditer(r"ATOM\s+COORDINATES\s+GRADIENTS\s+\(-FORCES\)\s*\n", out)
    )
    assert matches, "standalone cpmd.x did not print forces"
    tail = out[matches[-1].end() :]
    standalone_f: list[list[float]] = []
    for line in tail.splitlines():
        parts = line.split()
        if len(parts) >= 8 and parts[0].isdigit():
            standalone_f.append([float(parts[5]), float(parts[6]), float(parts[7])])
            if len(standalone_f) == 3:
                break
        elif standalone_f:
            break
    assert len(standalone_f) == 3
    for atom in range(3):
        for axis in range(3):
            assert embed.forces_h_bohr[atom][axis] == pytest.approx(
                standalone_f[atom][axis], rel=2.0e-3, abs=2.0e-5
            )
