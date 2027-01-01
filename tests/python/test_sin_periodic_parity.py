"""Periodic orthorhombic Si3N4 bar-cell parity against standalone OpenCPMD.

Massobrio/Martin AEMD thermal conductivity runs evaluate periodic bar cells
(SYMMETRY 8, L_z > L_x = L_y) with the Strasbourg BLYP 70 Ry pseudopotential
deck (Si_MT_BLYP.psp KLEINMAN-BYLANDER LMAX=D LOC=D; N_MT_BLYP.psp
KLEINMAN-BYLANDER LMAX=P LOC=P). These tests check:

- the typed Cap'n Proto params render that exact periodic orthorhombic deck
  with no isolated-cluster / Hockney directives;
- on a live OpenCPMD build, the embed energy matches standalone ``cpmd.x``
  within 1e-6 Hartree (the water parity tolerance), every one of the 21 force
  components matches within 1e-5 Hartree/Bohr, and the forces are explicitly
  non-zero.
"""

from __future__ import annotations

import math
import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest
from conftest import ROOT
from cpmdc import Session

PARAMS_TXT = ROOT / "tests" / "sin_periodic_blyp_params.capnp.txt"
GOLDEN_TXT = ROOT / "tests" / "golden" / "sin_periodic_blyp.txt"

SIN_POS = [
    [0.450000, 0.550000, 0.650000],
    [2.650000, 2.800000, 2.950000],
    [0.600000, 2.650000, 5.150000],
    [1.750000, 1.550000, 1.500000],
    [3.900000, 3.850000, 1.950000],
    [1.650000, 3.800000, 4.100000],
    [4.050000, 1.450000, 5.750000],
]
SIN_Z = [14, 14, 14, 7, 7, 7, 7]
SIN_CELL = [
    [4.6, 0.0, 0.0],
    [0.0, 4.6, 0.0],
    [0.0, 0.0, 6.9],
]

ENERGY_TOL_HA = 1.0e-6
FORCE_TOL_HA_BOHR = 1.0e-5
MIN_MAX_FORCE_HA_BOHR = 1.0e-3


def _encode_sin_params() -> bytes:
    capnp = shutil.which("capnp")
    if capnp is None:
        pytest.skip(
            "put capnp on PATH to encode tests/sin_periodic_blyp_params.capnp.txt"
        )
    return subprocess.run(
        [capnp, "encode", str(ROOT / "schema" / "Potentials.capnp"), "CPMDParams"],
        input=PARAMS_TXT.read_bytes(),
        stdout=subprocess.PIPE,
        check=True,
    ).stdout


def _read_golden() -> tuple[float, list[list[float]]]:
    energy: float | None = None
    forces: dict[int, list[float]] = {}
    for raw in GOLDEN_TXT.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        if parts[0] == "energy" and len(parts) == 2:
            energy = float(parts[1])
        elif parts[0] == "force" and len(parts) == 5:
            forces[int(parts[1])] = [float(parts[2]), float(parts[3]), float(parts[4])]
    assert energy is not None and math.isfinite(energy)
    assert len(forces) == len(SIN_Z)
    ordered = [forces[i] for i in range(len(SIN_Z))]
    return energy, ordered


def _find_standalone_cpmd() -> Path | None:
    env = os.environ.get("CPMDC_STANDALONE_CPMD")
    if env:
        candidate = Path(env)
        if candidate.is_file() and os.access(candidate, os.X_OK):
            return candidate
    found = shutil.which("cpmd.x")
    return Path(found) if found else None


def _run_standalone_on_method_deck(
    cpmd_bin: Path, method_deck: str, pseudo_dir: str, workdir: Path
) -> tuple[float, list[list[float]]]:
    """Run standalone cpmd.x on the exact rendered method deck + SIN_POS."""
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
    assert injected, f"&CPMD block not found in method deck:\n{method_deck}"

    pp_map = {
        14: ("*Si_MT_BLYP.psp KLEINMAN-BYLANDER", " LMAX=D LOC=D"),
        7: ("*N_MT_BLYP.psp KLEINMAN-BYLANDER", " LMAX=P LOC=P"),
    }
    out_lines.append("&ATOMS")
    seen: set[int] = set()
    for z in SIN_Z:
        if z in seen:
            continue
        seen.add(z)
        star, opt = pp_map[z]
        coords = [SIN_POS[i] for i, zi in enumerate(SIN_Z) if zi == z]
        out_lines.append(star)
        out_lines.append(opt)
        out_lines.append(f"   {len(coords):4d}")
        for x, y, zc in coords:
            out_lines.append(f"{x:14.6f}{y:14.6f}{zc:14.6f}")
    out_lines.append("&END")

    deck_path = workdir / "sin_periodic.inp"
    deck_path.write_text("\n".join(out_lines) + "\n", encoding="utf-8")
    env = os.environ.copy()
    env["CPMD_PP_LIBRARY_PATH"] = pseudo_dir.rstrip("/") + "/"
    proc = subprocess.run(
        [str(cpmd_bin), str(deck_path)],
        cwd=workdir,
        env=env,
        capture_output=True,
        text=True,
        check=True,
    )
    energy_matches = re.findall(
        r"TOTAL ENERGY\s*=\s*([+-]?\d+\.\d+(?:[EeDd][+-]?\d+)?)", proc.stdout
    )
    assert energy_matches, (
        f"TOTAL ENERGY missing in cpmd.x output:\n{proc.stdout[-2000:]}"
    )
    energy = float(energy_matches[-1].replace("D", "E").replace("d", "e"))

    forces: list[list[float]] = []
    geom_path = workdir / "GEOMETRY"
    if geom_path.is_file():
        for raw in geom_path.read_text(encoding="utf-8").splitlines():
            parts = raw.split()
            if len(parts) >= 6:
                forces.append(
                    [
                        float(parts[j].replace("D", "E").replace("d", "e"))
                        for j in (3, 4, 5)
                    ]
                )
    if len(forces) != len(SIN_Z):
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
    assert len(forces) == len(SIN_Z), (
        f"parsed {len(forces)} forces:\n{proc.stdout[-2000:]}"
    )
    return energy, forces


def _assert_periodic_sin_deck(deck: str) -> None:
    upper = deck.upper()
    assert re.search(r"SYMMETRY\s+8\b", upper), f"expected SYMMETRY 8:\n{deck}"
    assert "HOCKNEY" not in upper
    assert "ISOLATED" not in upper
    assert "*SI_MT_BLYP.PSP KLEINMAN-BYLANDER" in upper
    assert "LMAX=D LOC=D" in upper
    assert "*N_MT_BLYP.PSP KLEINMAN-BYLANDER" in upper
    assert "LMAX=P LOC=P" in upper
    assert "GC-CUTOFF" in upper
    assert re.search(r"(?m)^\s*TESR\s*\n\s*1\b", upper), f"expected TESR 1:\n{deck}"


def test_sin_periodic_deck_renders_orthorhombic_strasbourg_pp(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    params_bytes = _encode_sin_params()
    deck_file = tmp_path / "sin_method.inp"
    monkeypatch.setenv("CPMDC_DECK_OUT", str(deck_file))
    with Session(params_bytes):
        pass
    deck = deck_file.read_text(encoding="utf-8")
    _assert_periodic_sin_deck(deck)
    m = re.search(r"(?m)^\s*CELL\s*\n\s*([^\n]+)", deck.upper())
    assert m is not None, f"CELL directive missing:\n{deck}"
    cell_vals = [float(tok) for tok in m.group(1).split()]
    assert cell_vals == pytest.approx([4.6, 1.0, 1.5, 0.0, 0.0, 0.0], abs=1.0e-12)


@pytest.mark.cpmd_backend(
    "opencpmd",
    reason=(
        "periodic SiN energy and force parity against standalone cpmd.x "
        "requires OpenCPMD"
    ),
)
def test_sin_periodic_embed_matches_golden_and_standalone_cpmd(
    cpmd_backend: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    assert cpmd_backend == "opencpmd"
    pseudo_dir = os.environ.get("CPMDC_PSEUDO_DIR")
    if not pseudo_dir:
        pytest.skip("CPMDC_PSEUDO_DIR is not set")
    pp = Path(pseudo_dir)
    if not (pp / "Si_MT_BLYP.psp").is_file() or not (pp / "N_MT_BLYP.psp").is_file():
        pytest.skip("Si_MT_BLYP.psp and N_MT_BLYP.psp are required in CPMDC_PSEUDO_DIR")

    params_bytes = _encode_sin_params()
    ref_energy, ref_forces = _read_golden()

    deck_file = tmp_path / "sin_embed.inp"
    monkeypatch.setenv("CPMDC_DECK_OUT", str(deck_file))
    with Session(params_bytes) as session:
        res = session.energy_forces(SIN_POS, SIN_Z, cell=SIN_CELL)

    method_deck = deck_file.read_text(encoding="utf-8")
    _assert_periodic_sin_deck(method_deck)

    assert math.isfinite(res.energy_h)
    assert abs(res.energy_h - ref_energy) < ENERGY_TOL_HA

    max_force = max(
        abs(res.forces_h_bohr[i][k]) for i in range(len(SIN_Z)) for k in range(3)
    )
    assert max_force > MIN_MAX_FORCE_HA_BOHR

    for i in range(len(SIN_Z)):
        for k in range(3):
            assert math.isfinite(res.forces_h_bohr[i][k])
            assert abs(res.forces_h_bohr[i][k] - ref_forces[i][k]) < FORCE_TOL_HA_BOHR

    cpmd_bin = _find_standalone_cpmd()
    if cpmd_bin is not None:
        sa_dir = tmp_path / "standalone"
        sa_dir.mkdir()
        e_sa, f_sa = _run_standalone_on_method_deck(
            cpmd_bin, method_deck, pseudo_dir, sa_dir
        )
        assert abs(res.energy_h - e_sa) < ENERGY_TOL_HA
        for i in range(len(SIN_Z)):
            for k in range(3):
                assert abs(res.forces_h_bohr[i][k] - f_sa[i][k]) < FORCE_TOL_HA_BOHR
