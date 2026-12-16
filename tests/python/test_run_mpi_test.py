"""Shared-memory defaults for the Meson MPI launcher."""

from __future__ import annotations

import importlib.util
import subprocess
from pathlib import Path

_PATH = Path(__file__).resolve().parents[1] / "run_mpi_test.py"
_SPEC = importlib.util.spec_from_file_location("run_mpi_test", _PATH)
assert _SPEC is not None and _SPEC.loader is not None
run_mpi_test = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(run_mpi_test)

# Meson injects this string on every test, including a build with no sanitizer.
MESON_ASAN = "halt_on_error=1:abort_on_error=1:print_summary=1"


def _pairs(flags: list[str]) -> list[tuple[str, str]]:
    return list(zip(flags, flags[1:]))


def _clear(monkeypatch) -> None:
    for name in ("OMPI_MCA_pml", "OMPI_MCA_btl", "OMPI_MCA_osc", "ASAN_OPTIONS"):
        monkeypatch.delenv(name, raising=False)


def test_launch_env_defaults_to_shared_memory(monkeypatch):
    """MPI ranks use ob1 over vader unless the caller set each variable."""
    _clear(monkeypatch)
    env = run_mpi_test.launch_env()
    assert env["OMPI_MCA_pml"] == "ob1"
    assert env["OMPI_MCA_btl"] == "self,vader"
    assert env["OMPI_MCA_memory"] == "^patcher"
    assert "OMPI_MCA_osc" not in env
    flags = run_mpi_test.mca_flags(env, asan=False)
    assert ("pml", "ob1") in _pairs(flags)
    assert ("btl", "self,vader") in _pairs(flags)
    assert ("osc", "^ucx") not in _pairs(flags)

    monkeypatch.setenv("OMPI_MCA_pml", "ucx")
    monkeypatch.setenv("OMPI_MCA_btl", "tcp,self")
    env = run_mpi_test.launch_env()
    assert env["OMPI_MCA_pml"] == "ucx"
    assert env["OMPI_MCA_btl"] == "tcp,self"
    flags = run_mpi_test.mca_flags(env, asan=False)
    assert ("pml", "ucx") in _pairs(flags)
    assert ("btl", "tcp,self") in _pairs(flags)

    monkeypatch.delenv("OMPI_MCA_btl", raising=False)
    env = run_mpi_test.launch_env()
    assert env["OMPI_MCA_pml"] == "ucx"
    assert env["OMPI_MCA_btl"] == "self,vader"


def test_meson_asan_options_keep_shared_memory(monkeypatch):
    """With Meson's ASAN_OPTIONS, the PML and BTL stay ob1 and self,vader."""
    _clear(monkeypatch)
    monkeypatch.setenv("ASAN_OPTIONS", MESON_ASAN)
    env = run_mpi_test.launch_env()
    assert env["OMPI_MCA_pml"] == "ob1"
    assert env["OMPI_MCA_btl"] == "self,vader"
    assert env["OMPI_MCA_osc"] == "^ucx"
    assert "detect_leaks=0" in env["ASAN_OPTIONS"]
    flags = run_mpi_test.mca_flags(env, asan=True)
    pairs = _pairs(flags)
    assert ("pml", "ob1") in pairs
    assert ("btl", "self,vader") in pairs
    assert ("osc", "^ucx") in pairs
    assert ("memory", "^patcher") in pairs
    assert ("pml", "^ucx") not in pairs
    assert ("btl", "^uct,openib") not in pairs
    assert ("btl", "^openib") not in pairs

    monkeypatch.setenv("OMPI_MCA_pml", "ucx")
    env = run_mpi_test.launch_env()
    flags = run_mpi_test.mca_flags(env, asan=True)
    pairs = _pairs(flags)
    assert ("pml", "ucx") in pairs
    assert ("btl", "self,vader") in pairs
    assert ("pml", "^ucx") not in pairs
    assert ("osc", "^ucx") in pairs


def test_main_passes_resolved_mca(monkeypatch, tmp_path):
    """The mpirun command line carries the resolved PML and BTL."""
    calls: list[tuple[list[str], dict[str, str] | None]] = []
    program = str(tmp_path / "rankprog")

    def fake_which(name: str) -> str | None:
        return "/usr/bin/mpirun" if name == "mpirun" else None

    def fake_run(command, **kwargs):
        calls.append((list(command), kwargs.get("env")))
        text = "--oversubscribe\n" if "--help" in command else ""
        return subprocess.CompletedProcess(command, 0, text, "")

    monkeypatch.setattr(run_mpi_test.shutil, "which", fake_which)
    monkeypatch.setattr(run_mpi_test.subprocess, "run", fake_run)

    def launch() -> tuple[list[str], dict[str, str] | None]:
        calls.clear()
        assert run_mpi_test.main(["run_mpi_test.py", "4", program]) == 0
        launched = [item for item in calls if program in item[0]]
        assert len(launched) == 1
        return launched[0]

    _clear(monkeypatch)
    command, env = launch()
    assert command[:1] == ["/usr/bin/mpirun"]
    pairs = _pairs(command)
    assert ("pml", "ob1") in pairs
    assert ("btl", "self,vader") in pairs
    assert ("memory", "^patcher") in pairs
    assert ("osc", "^ucx") not in pairs
    assert command[command.index("-n") + 1] == "4"
    assert "--oversubscribe" in command
    assert env is not None
    assert env["OMPI_MCA_pml"] == "ob1"
    assert env["OMPI_MCA_btl"] == "self,vader"

    monkeypatch.setenv("ASAN_OPTIONS", MESON_ASAN)
    monkeypatch.setenv("OMPI_MCA_pml", "ucx")
    command, env = launch()
    pairs = _pairs(command)
    assert ("pml", "ucx") in pairs
    assert ("btl", "self,vader") in pairs
    assert ("osc", "^ucx") in pairs
    assert ("pml", "ob1") not in pairs
    assert ("pml", "^ucx") not in pairs
    assert env is not None
    assert env["OMPI_MCA_pml"] == "ucx"
    assert env["OMPI_MCA_btl"] == "self,vader"
    assert env["OMPI_MCA_osc"] == "^ucx"
