#!/usr/bin/env python3
"""Run capnpc-fortran for Potentials.capnp and the common.capnp it imports.

The plugin writes potentials_capnp.f90 and common_capnp.f90 in the work
directory. This copies them onto the two output paths the build declared.
"""
from __future__ import annotations

import shutil
import subprocess
import sys
from pathlib import Path


def main() -> int:
    if len(sys.argv) < 8:
        print(
            "usage: capnpc_fortran_compile.py CAPNP CAPNPC_FORTRAN SRC_PREFIX "
            "WORK_DIR INPUT... POTENTIALS_F90 COMMON_F90",
            file=sys.stderr,
        )
        return 2
    capnp, plugin, src_prefix, work_dir = sys.argv[1:5]
    output_common = Path(sys.argv[-1])
    output_pot = Path(sys.argv[-2])
    inputs = sys.argv[5:-2]
    if not inputs:
        print("capnpc_fortran_compile.py: no schema inputs", file=sys.stderr)
        return 2
    work = Path(work_dir)
    work.mkdir(parents=True, exist_ok=True)
    subprocess.run(
        [
            capnp,
            "compile",
            "--src-prefix=" + src_prefix,
            "-I" + src_prefix,
            "-o" + plugin,
            *inputs,
        ],
        check=True,
        cwd=str(work),
    )
    produced = {
        "potentials_capnp.f90": output_pot,
        "common_capnp.f90": output_common,
    }
    for name, dest in produced.items():
        generated = work / name
        if not generated.is_file():
            print("capnpc-fortran produced no", name, "in", work, file=sys.stderr)
            return 1
        dest.parent.mkdir(parents=True, exist_ok=True)
        if generated.resolve() != dest.resolve():
            shutil.copy2(generated, dest)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
