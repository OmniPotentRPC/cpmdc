#!/usr/bin/env python3
"""Run a program under an MPI launcher.

Exit 77, Meson's skip code, when no mpirun or mpiexec is on PATH.
Open MPI needs --oversubscribe before it will place more ranks than
the host has cores. Launchers whose help text lacks that flag are
started without it.
Ranks on one host use the ob1 PML and the self,vader BTLs unless the
caller set ``OMPI_MCA_pml`` or ``OMPI_MCA_btl``.
"""

from __future__ import annotations

import os
import shutil
import signal
import subprocess
import sys


def supports_oversubscribe(launcher: str) -> bool:
    """Open MPI 5's ``mpirun --help`` does not list options.

    A one-rank probe is enough: the flag is accepted, or the launcher
    rejects it. ``--help`` text is checked first for launchers that
    print the option and refuse an unknown probe.
    """
    try:
        listed = subprocess.run(
            [launcher, "--help"],
            check=False,
            capture_output=True,
            text=True,
            timeout=30,
        )
    except (OSError, subprocess.TimeoutExpired):
        listed = None
    if listed is not None:
        blob = (listed.stdout or "") + (listed.stderr or "")
        if "--oversubscribe" in blob:
            return True
    try:
        probed = subprocess.run(
            [launcher, "--oversubscribe", "-n", "1", "true"],
            check=False,
            capture_output=True,
            text=True,
            timeout=30,
        )
    except (OSError, subprocess.TimeoutExpired):
        return False
    return probed.returncode == 0


def launch_env() -> dict[str, str]:
    """Environment for the launcher and its ranks.

    A traced CI failure reached libfabric's memhooks code while it was
    replacing AddressSanitizer's mprotect interceptor during MPI_Init.
    A separate Open MPI 5 reproduction still failed with that monitor off
    and passed with Open MPI's memory patcher off. The sanitize job and this
    launcher disable both observed patching paths. LeakSanitizer also counts
    allocations that belong to Open MPI, so leak detection is disabled for
    this process only.

    Meson MPI tests run on one host. ``OMPI_MCA_pml`` defaults to ``ob1``
    and ``OMPI_MCA_btl`` to ``self,vader`` when the caller has not set that
    variable. Excluding only ``pml ucx`` and ``btl uct,openib`` is not
    enough: Open MPI still opens its ``ofi`` and ``tcp`` BTLs, which probe
    network devices, and on a GitHub runner with the Azure MANA NIC the
    ranks abort in ``MPI_Allreduce``. ``ob1`` over shared memory opens no
    network device. The shared-memory BTL is ``vader`` in Open MPI 4 and
    ``sm`` in Open MPI 5, which still accepts ``vader`` as an alias. Open
    MPI 4 aborts when ``sm`` is named. MPICH ignores the variables.

    Meson sets ``ASAN_OPTIONS`` on every test, including a build that is
    not sanitized. The one-sided component is then ``^ucx``. The PML and
    BTL stay on the shared-memory defaults unless the caller set them.
    """
    env = os.environ.copy()
    asan = bool(env.get("ASAN_OPTIONS"))
    env["OMPI_MCA_memory"] = "^patcher"
    env.setdefault("OMPI_MCA_pml", "ob1")
    env.setdefault("OMPI_MCA_btl", "self,vader")
    if asan:
        env["OMPI_MCA_osc"] = "^ucx"
    parts = [
        part
        for part in env.get("ASAN_OPTIONS", "").split(":")
        if part and not part.startswith("detect_leaks=")
    ]
    parts.append("detect_leaks=0")
    env["ASAN_OPTIONS"] = ":".join(parts)
    return env


def mca_flags(env: dict[str, str], *, asan: bool) -> list[str]:
    """Open MPI ``--mca`` arguments for ``env``.

    ``pml`` and ``btl`` are the values ``launch_env`` resolved, so a value
    the caller already set is the one on the command line. ``mpirun --mca``
    carries those values to the ranks on runners that ignore ``OMPI_MCA_*``
    in the environment. Under ``ASAN_OPTIONS`` the one-sided component is
    ``^ucx``.
    """
    flags = [
        "--mca",
        "memory",
        "^patcher",
        "--mca",
        "pml",
        env["OMPI_MCA_pml"],
        "--mca",
        "btl",
        env["OMPI_MCA_btl"],
    ]
    if asan:
        flags.extend(["--mca", "osc", "^ucx"])
    return flags


def openmpi_mca_args(launcher: str, env: dict[str, str]) -> list[str]:
    """Command-line MCA flags, or an empty list when the launcher rejects them.

    ``OMPI_MCA_*`` in the environment is not enough on every runner.
    ``mpirun --mca`` reaches the ranks directly. MPICH has no ``--mca``.

    ``launch_env`` always writes ``detect_leaks=0`` into its copy of
    ``ASAN_OPTIONS``. The caller's original ``ASAN_OPTIONS`` is what selects
    the one-sided exclusion.
    """
    flags = mca_flags(env, asan=bool(os.environ.get("ASAN_OPTIONS")))
    try:
        probed = subprocess.run(
            [launcher, *flags, "-n", "1", "true"],
            check=False,
            capture_output=True,
            text=True,
            timeout=30,
        )
    except (OSError, subprocess.TimeoutExpired):
        return []
    if probed.returncode != 0:
        return []
    return flags


def run_with_optional_timeout(
    command: list[str], env: dict[str, str], timeout_s: float | None
) -> int:
    if timeout_s is None:
        completed = subprocess.run(command, check=False, env=env)
        return completed.returncode
    proc = subprocess.Popen(command, env=env, start_new_session=True)
    try:
        return proc.wait(timeout=timeout_s)
    except subprocess.TimeoutExpired:
        try:
            os.killpg(proc.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
        proc.wait()
        print(
            f"FAIL: timed out after {timeout_s:g}s: {' '.join(command)}",
            file=sys.stderr,
            flush=True,
        )
        return 124


def main(argv: list[str]) -> int:
    args = argv[1:]
    timeout_s: float | None = None
    if len(args) >= 2 and args[0] == "--timeout":
        try:
            timeout_s = float(args[1])
        except ValueError:
            print("invalid --timeout value", file=sys.stderr)
            return 2
        if timeout_s <= 0:
            print("--timeout must be positive", file=sys.stderr)
            return 2
        args = args[2:]
    if len(args) < 2:
        print(
            "usage: run_mpi_test.py [--timeout SECONDS] N|--direct executable [args...]",
            file=sys.stderr,
        )
        return 2
    nprocs = args[0]
    executable = args[1]
    rest = args[2:]
    env = launch_env()
    if nprocs == "--direct":
        return run_with_optional_timeout([executable, *rest], env, timeout_s)
    launcher = shutil.which("mpirun") or shutil.which("mpiexec")
    if not launcher:
        print("skipped: no MPI launcher (mpirun or mpiexec) on PATH")
        return 77
    command = [launcher]
    command.extend(openmpi_mca_args(launcher, env))
    command.extend(["-n", nprocs])
    if supports_oversubscribe(launcher):
        command.append("--oversubscribe")
    command.append(executable)
    command.extend(rest)
    print("running:", " ".join(command), flush=True)
    return run_with_optional_timeout(command, env, timeout_s)


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
