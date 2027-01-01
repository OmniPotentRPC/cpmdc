"""Survive missing, empty, and corrupt RESTART files under stopgm return.

Stock OpenCPMD assumes ``stopgm`` ends the process. With ``cpmd_stopgm_hook``
armed, ``zhrwf``, ``rv30``, and ``rdkpoints`` previously fell through after
``stopgm`` returned to an unguarded ``READ(nr)`` on unopened unit 1, creating
``fort.1`` and terminating the host with a Fortran runtime EOF error.
"""

from __future__ import annotations

import math
import os
import shutil
import struct
import subprocess
from pathlib import Path

import pytest

from cpmdc import CPMDCError, Session

ROOT = Path(__file__).resolve().parents[2]
H2_POS = [[2.5, 2.5, 2.1], [2.5, 2.5, 2.9]]
H2_Z = [1, 1]

DECK = """(
  functional = "BLYP",
  cutOffRy = 25.0,
  charge = 0,
  multiplicity = 1,
  task = "gradient",
  scratchDir = "{scratch_dir}",
  inputSections = [
    ( cpmd = ( optimizeWavefunction = true, convergenceOrbitals = 1.0e-5,
        maxIter = 80, directives = [ {cpmd_directives} ] ) ),
    ( dft = ( functional = "BLYP", lsd = false ) ),
    ( system = ( symmetry = 0, angstrom = true,
        cell = [5.0, 1.0, 1.0, 0.0, 0.0, 0.0],
        directives = [ ( keyword = "POISSON SOLVER HOCKNEY" ) ] ) ),
    ( atoms = ( pseudopotentials = [
        ( element = "H", path = "H_CVB_BLYP.psp", lmax = 0 )
      ] ) )
  ]
)"""


@pytest.fixture(autouse=True)
def _needs_opencpmd(opencpmd):
    if not opencpmd:
        pytest.skip("the reference well does not read RESTART files")
    if not os.environ.get("CPMDC_PSEUDO_DIR"):
        pytest.skip("CPMDC_PSEUDO_DIR is not set")


def _encode_deck(scratch_dir: Path, *directives: str) -> bytes:
    capnp = shutil.which("capnp")
    if capnp is None:
        pytest.skip("put capnp on PATH to encode the deck")
    cpmd_directives = ", ".join(
        ('( keyword = "CENTER MOLECULE OFF" )', *directives)
    )
    text = DECK.format(
        scratch_dir=str(scratch_dir).replace("\\", "\\\\").replace('"', '\\"'),
        cpmd_directives=cpmd_directives,
    )
    return subprocess.run(
        [capnp, "encode", str(ROOT / "schema" / "Potentials.capnp"), "CPMDParams"],
        input=text.encode("utf-8"),
        stdout=subprocess.PIPE,
        check=True,
    ).stdout


def _assert_no_fort1(*dirs: Path) -> None:
    for directory in dirs:
        assert not (directory / "fort.1").exists(), (
            f"unexpected fort.1 created in {directory}"
        )


def _assert_valid_h2_recovery(scratch_dir: Path) -> None:
    params = _encode_deck(scratch_dir)
    with Session(params) as session:
        result = session.energy_forces(H2_POS, H2_Z)
    assert math.isfinite(result.energy_h)
    assert result.energy_h < 0.0
    assert all(
        math.isfinite(comp) for row in result.forces_h_bohr for comp in row
    )


def _fortran_record(payload: bytes) -> bytes:
    marker = struct.pack("=i", len(payload))
    return marker + payload + marker


@pytest.mark.parametrize(
    ("restart_directive", "extra_directive"),
    [
        ('( keyword = "RESTART WAVEFUNCTION" )', ""),
        (
            '( keyword = "RESTART WAVEFUNCTION" )',
            '( keyword = "ODIIS", args = ["5"] )',
        ),
        ('( keyword = "RESTART KPOINTS" )', ""),
    ],
)
@pytest.mark.parametrize(
    "fixture_kind", ["missing", "empty", "corrupt", "bad_header"]
)
def test_restart_stopgm_survives_and_recovers(
    tmp_path: Path,
    restart_directive: str,
    extra_directive: str,
    fixture_kind: str,
) -> None:
    pseudo_dir = Path(os.environ["CPMDC_PSEUDO_DIR"])
    cwd = Path.cwd()
    restart_file = tmp_path / "RESTART"
    if fixture_kind == "empty":
        restart_file.write_bytes(b"")
    elif fixture_kind == "corrupt":
        restart_file.write_bytes(b"not a stuttgart version 3.0 restart file\n")
    elif fixture_kind == "bad_header":
        restart_file.write_bytes(_fortran_record(b"WRONG HEADER".ljust(80)))

    directives = [restart_directive]
    if extra_directive:
        directives.append(extra_directive)
    params = _encode_deck(tmp_path, *directives)
    with Session(params) as session:
        with pytest.raises(CPMDCError, match=r"^CPMD stopgm during embed SCF$"):
            session.energy_forces(H2_POS, H2_Z)

    _assert_no_fort1(tmp_path, cwd, pseudo_dir)
    _assert_valid_h2_recovery(tmp_path)


def test_restart_kpoints_truncated_after_v3_header_survives(
    tmp_path: Path,
) -> None:
    pseudo_dir = Path(os.environ["CPMDC_PSEUDO_DIR"])
    cwd = Path.cwd()
    (tmp_path / "RESTART").write_bytes(
        _fortran_record(b"STUTTGART VERSION 3.0".ljust(80))
    )

    params = _encode_deck(tmp_path, '( keyword = "RESTART KPOINTS" )')
    with Session(params) as session:
        with pytest.raises(CPMDCError, match=r"^CPMD stopgm during embed SCF$"):
            session.energy_forces(H2_POS, H2_Z)

    _assert_no_fort1(tmp_path, cwd, pseudo_dir)
    _assert_valid_h2_recovery(tmp_path)


def test_restart_latest_empty_survives_and_recovers(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    pseudo_dir = Path(os.environ["CPMDC_PSEUDO_DIR"])
    monkeypatch.chdir(tmp_path)
    (tmp_path / "LATEST").write_text("", encoding="utf-8")

    params = _encode_deck(
        tmp_path, '( keyword = "RESTART WAVEFUNCTION LATEST" )'
    )
    with Session(params) as session:
        with pytest.raises(CPMDCError, match=r"^CPMD stopgm during embed SCF$"):
            session.energy_forces(H2_POS, H2_Z)

    _assert_no_fort1(tmp_path, pseudo_dir)
    _assert_valid_h2_recovery(tmp_path)
