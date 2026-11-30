#!/usr/bin/env python3
"""Install cpmdc into a prefix, then compile and run consumers against it.

Checks the installed prefix in place and after moving it to a relocated
directory, under plain `pkg-config` and `pkg-config --define-prefix`.
After the move, an installed shared library, plugin, or executable fails
the run when its `RUNPATH` or `RPATH` points at the build tree or the
original prefix. `cpmdc-ipi-c` runs with the toolchain library path only,
not the prefix on `LD_LIBRARY_PATH`.

Legs:
- pkg-config: cc + `pkg-config --cflags --libs cpmdc`, `cpmdc-restart`,
  `cpmdc-fire`, `cpmdc-lbfgs`, `cpmdc-bfgs`, `cpmdc-cg`, `cpmdc-steep`,
  `cpmdc-baoab`, `cpmdc-rdf`, and `cpmdc-neb`. The fire, lbfgs, bfgs, cg,
  steep, baoab, rdf, and neb lines are the whole compile and link line. Each
  names libm when the compiler is not MSVC.
- libcp2k: cc + `pkg-config --cflags --libs libcp2k` from
  LIBDIR/cpmdc/gromacs/pkgconfig, the file GROMACS -DGMX_CP2K=ON reads, run
  without the prefix on LD_LIBRARY_PATH
- CMake: `find_package(cpmdc CONFIG REQUIRED)` when cmake is available.
  One consumer links `cpmdc::cpmdc`. Another links the static fire archive
  through `cpmdc::fire` and runs. A third links the static L-BFGS archive
  through `cpmdc::lbfgs` and runs. A fourth links the static BFGS archive
  through `cpmdc::bfgs` and runs. A fifth links the static conjugate
  gradient archive through `cpmdc::cg` and runs. A sixth links the static
  steepest-descent archive through `cpmdc::steep` and runs. A seventh links
  the static BAOAB archive through `cpmdc::baoab` and runs. An eighth links
  the static radial distribution archive through `cpmdc::rdf` and runs. A
  ninth links the static band-force archive through `cpmdc::neb` and runs.

The nested `meson setup` runs with CC and FC set to the compilers the outer
build was configured with (`--cc`, `--fc`), so a compiler launcher in the
host environment does not reach it.
"""
import argparse
import os
import shlex
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

CONSUMER_C = r"""
#include "cpmdc.h"

#include <stdio.h>
#include <string.h>

int main(void) {
  const char *version = cpmdc_version();
  if (version == NULL || strstr(version, "cpmdc") == NULL) {
    fprintf(stderr, "unexpected version string\n");
    return 1;
  }
  if (cpmdc_abi_version() != CPMDC_ABI_VERSION) {
    fprintf(stderr, "ABI version mismatch\n");
    return 1;
  }
  if (cpmdc_session_create(NULL, 0) != NULL) {
    fprintf(stderr, "NULL params must not create a session\n");
    return 1;
  }
  printf("installed-consumer ok: %s abi=%d\n", version, cpmdc_abi_version());
  return 0;
}
"""

CONSUMER_RESTART_C = r"""
#include "cpmdc_restart.h"

#include <stdio.h>

int main(void) {
  if (cpmdc_restart_read_path(NULL, NULL, 0) != NULL) {
    fprintf(stderr, "NULL path must not read a restart image\n");
    return 1;
  }
  printf("installed-restart-consumer ok\n");
  return 0;
}
"""

CONSUMER_FIRE_C = r"""
#include <cpmdc_fire.h>

#include <stdio.h>

static int near(double got, double want) {
  double err = got - want;
  if (err < 0.0) {
    err = -err;
  }
  return err <= 1e-12;
}

int main(void) {
  const double mass = 2.0;
  double force[3] = {-1.0, 0.0, 0.0};
  double x[3] = {1.0, 2.0, 3.0};
  double v[3] = {-0.2, 0.3, 0.0};
  if (cpmdc_fire_integrate(1, &mass, force, x, v, 0.1, 0.25, 0.2) != 0) {
    fprintf(stderr, "fire integrate failed\n");
    return 1;
  }
  if (!near(v[0], -0.28512812094883316) || !near(v[1], 0.22499999999999998) ||
      !near(v[2], 0.0) || !near(x[0], 0.97148718790511668) ||
      !near(x[1], 2.0225) || !near(x[2], 3.0)) {
    fprintf(stderr, "unexpected fire step\n");
    return 1;
  }
  printf("installed-fire-consumer ok\n");
  return 0;
}
"""

CONSUMER_LBFGS_C = r"""
#include <cpmdc_lbfgs.h>

#include <stdio.h>

int main(void) {
  double force[3] = {-1.0, 0.0, 0.0};
  double x[3] = {1.0, 0.0, 0.0};
  double s[3] = {0.0, 0.0, 0.0};
  double y[3] = {0.0, 0.0, 0.0};
  double rho[1] = {0.0};
  double x_prev[3] = {0.0, 0.0, 0.0};
  double g_prev[3] = {0.0, 0.0, 0.0};
  int stored = 0;
  int have_prev = 0;
  if (cpmdc_lbfgs_step(1, 1, force, x, s, y, rho, &stored, x_prev, g_prev,
                       &have_prev, 10.0, 1.0) != 0) {
    fprintf(stderr, "lbfgs step failed\n");
    return 1;
  }
  if (x[0] != 0.0 || x[1] != 0.0 || x[2] != 0.0 || have_prev != 1 ||
      stored != 0) {
    fprintf(stderr, "unexpected lbfgs step\n");
    return 1;
  }
  printf("installed-lbfgs-consumer ok\n");
  return 0;
}
"""

CONSUMER_BFGS_C = r"""
#include <cpmdc_bfgs.h>

#include <stdio.h>

int main(void) {
  double x[3] = {1.0, 2.0, 3.0};
  double force[3] = {4.0, -2.0, 6.0};
  double hessian[9];
  double x_prev[3];
  double force_prev[3];
  int ready = 0;
  if (cpmdc_bfgs_step(1, x, force, hessian, x_prev, force_prev, &ready, 2.0,
                      100.0) != 0) {
    fprintf(stderr, "bfgs step failed\n");
    return 1;
  }
  if (x[0] != 3.0 || x[1] != 1.0 || x[2] != 6.0 || ready != 1) {
    fprintf(stderr, "unexpected bfgs step\n");
    return 1;
  }
  printf("installed-bfgs-consumer ok\n");
  return 0;
}
"""

CONSUMER_STEEP_C = r"""
#include <cpmdc_steep.h>

#include <stdio.h>

int main(void) {
  double x[3] = {1.0, 0.0, 0.0};
  double force[3] = {-1.0, 0.0, 0.0};
  double trial[3] = {0.0, 0.0, 0.0};
  double max_step = 0.25;
  int accepted = -1;
  if (cpmdc_steep_displace(1, x, force, max_step, trial) != 0) {
    fprintf(stderr, "steep displace failed\n");
    return 1;
  }
  if (trial[0] != 0.75 || trial[1] != 0.0 || trial[2] != 0.0 || x[0] != 1.0) {
    fprintf(stderr, "unexpected steep trial\n");
    return 1;
  }
  if (cpmdc_steep_resize(&max_step, 1.0, 0.5, 2.0, 0.5, &accepted) != 0) {
    fprintf(stderr, "steep resize failed\n");
    return 1;
  }
  if (accepted != 1 || max_step != 0.5) {
    fprintf(stderr, "unexpected steep resize\n");
    return 1;
  }
  printf("installed-steep-consumer ok\n");
  return 0;
}
"""

CONSUMER_BAOAB_C = r"""
#include <cpmdc_baoab.h>

#include <stdio.h>

int main(void) {
  const double mass = 2.0;
  double force[3] = {4.0, 0.0, 0.0};
  double x[3] = {0.0, 0.0, 0.0};
  double v[3] = {1.0, 0.0, 0.0};
  if (cpmdc_baoab_advance(1, 0.5, 0.0, 0.0, &mass, force, x, v, NULL) != 0) {
    fprintf(stderr, "baoab advance failed\n");
    return 1;
  }
  force[0] = -2.0;
  if (cpmdc_baoab_complete(1, 0.5, &mass, force, v) != 0) {
    fprintf(stderr, "baoab complete failed\n");
    return 1;
  }
  if (x[0] != 0.75 || v[0] != 1.25) {
    fprintf(stderr, "unexpected baoab step\n");
    return 1;
  }
  printf("installed-baoab-consumer ok\n");
  return 0;
}
"""

CONSUMER_NEB_C = r"""
#include <cpmdc_neb.h>

#include <stdio.h>

int main(void) {
  double r_prev[3] = {0.0, 0.0, 0.0};
  double r[3] = {1.0, 0.0, 0.0};
  double r_next[3] = {3.0, 0.0, 0.0};
  double force[3] = {-4.0, 0.0, 0.0};
  double neb_force[3];
  if (cpmdc_neb_force(3, r_prev, r, r_next, 0.0, 1.0, 2.0, force, 2.0, 2.0, 0,
                      neb_force, NULL) != 0) {
    fprintf(stderr, "neb force failed\n");
    return 1;
  }
  if (neb_force[0] != 2.0 || neb_force[1] != 0.0 || neb_force[2] != 0.0) {
    fprintf(stderr, "unexpected neb force\n");
    return 1;
  }
  printf("installed-neb-consumer ok\n");
  return 0;
}
"""

CONSUMER_CP2K_C = r"""
#include "libcp2k.h"

#include <stdio.h>
#include <string.h>

int main(void) {
  char version[256] = {0};
  cp2k_get_version(version, (int)sizeof(version));
  if (strstr(version, "cpmdc") == NULL) {
    fprintf(stderr, "unexpected cp2k_get_version: %s\n", version);
    return 1;
  }
  cp2k_init();
  cp2k_finalize();
  printf("installed libcp2k consumer ok: %s\n", version);
  return 0;
}
"""

CONSUMER_CMAKE = """
cmake_minimum_required(VERSION 3.24)
project(consumer C)
find_package(cpmdc CONFIG REQUIRED)
add_executable(consumer main.c)
target_link_libraries(consumer PRIVATE cpmdc::cpmdc)
"""

CONSUMER_CMAKE_FIRE = """
cmake_minimum_required(VERSION 3.24)
project(fire_consumer C)
find_package(cpmdc CONFIG REQUIRED)
add_executable(consumer main.c)
target_link_libraries(consumer PRIVATE cpmdc::fire)
"""

CONSUMER_CMAKE_LBFGS = """
cmake_minimum_required(VERSION 3.24)
project(lbfgs_consumer C)
find_package(cpmdc CONFIG REQUIRED)
add_executable(consumer main.c)
target_link_libraries(consumer PRIVATE cpmdc::lbfgs)
"""

CONSUMER_CMAKE_BFGS = """
cmake_minimum_required(VERSION 3.24)
project(bfgs_consumer C)
find_package(cpmdc CONFIG REQUIRED)
add_executable(consumer main.c)
target_link_libraries(consumer PRIVATE cpmdc::bfgs)
"""

CONSUMER_CG_C = r"""
#include <cpmdc_cg.h>

#include <stdio.h>

int main(void) {
  double x[3] = {1.0, 2.0, 3.0};
  double force[3] = {4.0, -2.0, 6.0};
  double direction[3];
  double force_prev[3];
  int ready = 0;
  if (cpmdc_cg_step(1, x, force, direction, force_prev, &ready, 2.0,
                    100.0) != 0) {
    fprintf(stderr, "cg step failed\n");
    return 1;
  }
  if (x[0] != 3.0 || x[1] != 1.0 || x[2] != 6.0 || ready != 1) {
    fprintf(stderr, "unexpected cg step\n");
    return 1;
  }
  printf("installed-cg-consumer ok\n");
  return 0;
}
"""

CONSUMER_CMAKE_CG = """
cmake_minimum_required(VERSION 3.24)
project(cg_consumer C)
find_package(cpmdc CONFIG REQUIRED)
add_executable(consumer main.c)
target_link_libraries(consumer PRIVATE cpmdc::cg)
"""

CONSUMER_CMAKE_STEEP = """
cmake_minimum_required(VERSION 3.24)
project(steep_consumer C)
find_package(cpmdc CONFIG REQUIRED)
add_executable(consumer main.c)
target_link_libraries(consumer PRIVATE cpmdc::steep)
"""

CONSUMER_CMAKE_BAOAB = """
cmake_minimum_required(VERSION 3.24)
project(baoab_consumer C)
find_package(cpmdc CONFIG REQUIRED)
add_executable(consumer main.c)
target_link_libraries(consumer PRIVATE cpmdc::baoab)
"""

CONSUMER_RDF_C = r"""
#include <cpmdc_rdf.h>

#include <stdio.h>

int main(void) {
  const double positions[6] = {0.0, 0.0, 0.0, 1.0, 0.0, 0.0};
  const int center[2] = {0, 1};
  double radius[4];
  double gr[4];
  double coordination[4];
  double counts[4];
  if (cpmdc_rdf(2, positions, 2, center, 0, NULL, NULL, 10.0, 2.0, 4, radius, gr,
                coordination, counts) != 0) {
    fprintf(stderr, "rdf failed\n");
    return 1;
  }
  if (counts[2] != 2.0 || coordination[2] != 1.0 || radius[2] != 1.25) {
    fprintf(stderr, "unexpected rdf histogram\n");
    return 1;
  }
  printf("installed-rdf-consumer ok\n");
  return 0;
}
"""

CONSUMER_CMAKE_RDF = """
cmake_minimum_required(VERSION 3.24)
project(rdf_consumer C)
find_package(cpmdc CONFIG REQUIRED)
add_executable(consumer main.c)
target_link_libraries(consumer PRIVATE cpmdc::rdf)
"""

CONSUMER_CMAKE_NEB = """
cmake_minimum_required(VERSION 3.24)
project(neb_consumer C)
find_package(cpmdc CONFIG REQUIRED)
add_executable(consumer main.c)
target_link_libraries(consumer PRIVATE cpmdc::neb)
"""


def run(cmd, **kw):
    print("+", shlex.join(str(c) for c in cmd), flush=True)
    subprocess.run([str(c) for c in cmd], check=True, **kw)


def installed_shared_objects(prefix: Path):
    """Real installed shared libraries and plugins, not symlinks."""
    found = []
    for path in prefix.rglob("*"):
        if not path.is_file() or path.is_symlink():
            continue
        name = path.name
        if ".so" in name or ".dylib" in name:
            found.append(path)
    return found


def installed_executables(prefix: Path):
    """Installed ELF or Mach-O executables, not libraries or scripts."""
    found = []
    for path in prefix.rglob("*"):
        if not path.is_file() or path.is_symlink():
            continue
        name = path.name
        if ".so" in name or ".dylib" in name or name.endswith(".a"):
            continue
        if not os.access(path, os.X_OK):
            continue
        if _macho_or_elf(path):
            found.append(path)
    return found


def _macho_or_elf(path: Path) -> bool:
    magic = path.read_bytes()[:4]
    return magic == b"\x7fELF" or magic in (
        b"\xfe\xed\xfa\xce",
        b"\xfe\xed\xfa\xcf",
        b"\xce\xfa\xed\xfe",
        b"\xcf\xfa\xed\xfe",
    )


def runtime_path_entries(path: Path) -> list[str]:
    """`DT_RPATH` and `DT_RUNPATH`, or Mach-O `LC_RPATH` entries."""
    if sys.platform == "darwin":
        argv = ["otool", "-l", str(path)]
    else:
        argv = ["readelf", "-d", str(path)]
    try:
        out = subprocess.run(argv, capture_output=True, text=True)
    except FileNotFoundError as exc:
        raise SystemExit(f"cannot read run paths, {exc.filename} is missing") from exc
    if out.returncode != 0:
        if _macho_or_elf(path):
            raise SystemExit(
                f"{argv[0]} failed on {path}: {out.stderr.strip() or out.stdout.strip()}"
            )
        return []
    entries: list[str] = []
    if sys.platform == "darwin":
        current = ""
        for line in out.stdout.splitlines():
            stripped = line.strip()
            if stripped.startswith("cmd "):
                current = stripped.split(None, 1)[1]
                continue
            if current == "LC_RPATH" and stripped.startswith("path "):
                value = stripped.split(None, 1)[1]
                entries.append(value.split(" (", 1)[0].strip())
        return entries
    for line in out.stdout.splitlines():
        if "(RPATH)" not in line and "(RUNPATH)" not in line:
            continue
        if "[" not in line or "]" not in line:
            continue
        payload = line.split("[", 1)[1].rsplit("]", 1)[0]
        entries.extend(part for part in payload.split(":") if part)
    return entries


def _origin_relative(entry: str, library: Path) -> Path | None:
    """Resolve `$ORIGIN` and `@loader_path` against `library`'s directory.

    `@executable_path` is the main executable, which this check does not
    know, so it is left unresolved.
    """
    origin = library.parent
    for token in ("$ORIGIN", "${ORIGIN}", "@loader_path"):
        if entry == token:
            return origin.resolve()
        for sep in ("/", "\\"):
            prefix = token + sep
            if entry.startswith(prefix):
                return (origin / entry[len(prefix) :]).resolve()
    return None


def entry_hits_root(entry: str, root: Path, library: Path) -> bool:
    root_resolved = root.resolve()
    expanded = _origin_relative(entry, library)
    if expanded is not None:
        return expanded == root_resolved or root_resolved in expanded.parents
    root_s = str(root)
    if root_s and root_s in entry:
        return True
    candidate = Path(entry)
    if not candidate.is_absolute():
        return False
    resolved = candidate.resolve()
    return resolved == root_resolved or root_resolved in resolved.parents


def _assert_origin_resolution() -> None:
    """`$ORIGIN` and `@loader_path` are judged from the library directory."""
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp).resolve()
        libdir = root / "reloc" / "lib"
        libdir.mkdir(parents=True)
        library = libdir / "libcpmdc.so"
        library.write_bytes(b"")
        build = root / "build"
        build.mkdir()
        if entry_hits_root("$ORIGIN", build, library):
            raise SystemExit("library $ORIGIN was treated as the build tree")
        if entry_hits_root("@loader_path", build, library):
            raise SystemExit("library @loader_path was treated as the build tree")
        if not entry_hits_root("$ORIGIN/../../build", build, library):
            raise SystemExit("$ORIGIN into the build tree was ignored")
        if not entry_hits_root("@loader_path/../../build", build, library):
            raise SystemExit("@loader_path into the build tree was ignored")
        if not entry_hits_root(str(build / "lib"), build, library):
            raise SystemExit("absolute build tree entry was ignored")
        if entry_hits_root("@executable_path/../../build", build, library):
            raise SystemExit("@executable_path was resolved against the library")


def reject_fixed_runpaths(tree: Path, forbidden: list[Path]) -> None:
    installed = installed_shared_objects(tree) + installed_executables(tree)
    if not installed:
        raise SystemExit(f"no installed shared libraries under {tree}")
    for library in installed:
        for entry in runtime_path_entries(library):
            for root in forbidden:
                if entry_hits_root(entry, root, library):
                    raise SystemExit(
                        f"{library}: run path {entry!r} points into {root} "
                        "(build tree or original prefix)"
                    )


def libcp2k_loader_flags() -> list[str]:
    """Make libcp2k resolve `libcpmdc` through the library, not the executable.

    `--as-needed` drops the unused direct `-lcpmdc`. `--enable-new-dtags`
    stores a `RUNPATH`, which the loader does not apply to dependencies of
    `libcpmdc_gromacs`.
    """
    if sys.platform.startswith("linux"):
        return ["-Wl,--as-needed", "-Wl,--enable-new-dtags"]
    return []


def lib_dirs(prefix: Path):
    """Directories that may hold the installed library and its pkg-config file.

    Debian multiarch uses lib/x86_64-linux-gnu and lib/aarch64-linux-gnu.
    A plain prefix uses lib or lib64.
    """
    found = [d for d in (prefix / "lib", prefix / "lib64") if d.is_dir()]
    lib = prefix / "lib"
    if lib.is_dir():
        found.extend(
            path
            for path in lib.iterdir()
            if path.is_dir()
            and (path.name.startswith("x86_64") or path.name.startswith("aarch64"))
        )
    return found


def compiler_links_libm(cc: str) -> bool:
    """Return whether this driver's link line names libm.

    Meson omits ``-lm`` when the argument syntax is ``msvc``, and the
    CMake package skips ``m`` when ``MSVC`` is set. ``cl`` and
    ``clang-cl`` are those drivers.
    """
    name = Path(cc).name.lower()
    if name.endswith(".exe"):
        name = name[:-4]
    return name not in {"cl", "clang-cl"}


def check_prefix(
    prefix: Path,
    work_dir: Path,
    pkg_config: str,
    cc: str,
    extra_link: list[str],
    extra_run_dirs: list[str],
    extra_pc_args: list[str],
) -> None:
    pc_dirs = [d / "pkgconfig" for d in lib_dirs(prefix) if (d / "pkgconfig").is_dir()]
    if not pc_dirs:
        raise SystemExit(f"no pkgconfig dir under {prefix}")
    env = dict(os.environ)
    env["PKG_CONFIG_PATH"] = os.pathsep.join(str(d) for d in pc_dirs)

    consumer_dir = work_dir / "consumer"
    consumer_dir.mkdir(parents=True)
    (consumer_dir / "main.c").write_text(CONSUMER_C, encoding="utf-8")

    cflags = subprocess.run(
        [pkg_config, *extra_pc_args, "--cflags", "cpmdc"],
        check=True,
        capture_output=True,
        text=True,
        env=env,
    ).stdout.split()
    libs = subprocess.run(
        [pkg_config, *extra_pc_args, "--libs", "cpmdc"],
        check=True,
        capture_output=True,
        text=True,
        env=env,
    ).stdout.split()

    consumer_bin = consumer_dir / "consumer"
    run(
        [cc, consumer_dir / "main.c", "-o", consumer_bin]
        + cflags
        + libs
        + extra_link
    )

    run_env = dict(os.environ)
    run_env["LD_LIBRARY_PATH"] = os.pathsep.join(
        [str(d) for d in lib_dirs(prefix)]
        + extra_run_dirs
        + [run_env.get("LD_LIBRARY_PATH", "")]
    )
    run([consumer_bin], env=run_env)

    restart_dir = work_dir / "restart-consumer"
    restart_dir.mkdir()
    (restart_dir / "main.c").write_text(CONSUMER_RESTART_C, encoding="utf-8")
    restart_flags = subprocess.run(
        [pkg_config, *extra_pc_args, "--cflags", "--libs", "cpmdc-restart"],
        check=True,
        capture_output=True,
        text=True,
        env=env,
    ).stdout.split()
    restart_bin = restart_dir / "consumer"
    run([cc, restart_dir / "main.c", "-o", restart_bin] + restart_flags)
    run([restart_bin])

    fire_dir = work_dir / "fire-consumer"
    fire_dir.mkdir()
    (fire_dir / "main.c").write_text(CONSUMER_FIRE_C, encoding="utf-8")
    fire_flags = subprocess.run(
        [pkg_config, *extra_pc_args, "--cflags", "--libs", "cpmdc-fire"],
        check=True,
        capture_output=True,
        text=True,
        env=env,
    ).stdout.split()
    if compiler_links_libm(cc) and "-lm" not in fire_flags:
        raise SystemExit(f"cpmdc-fire pkg-config line has no -lm: {fire_flags}")
    fire_bin = fire_dir / "consumer"
    run([cc, fire_dir / "main.c", "-o", fire_bin] + fire_flags)
    run([fire_bin])

    lbfgs_dir = work_dir / "lbfgs-consumer"
    lbfgs_dir.mkdir()
    (lbfgs_dir / "main.c").write_text(CONSUMER_LBFGS_C, encoding="utf-8")
    lbfgs_flags = subprocess.run(
        [pkg_config, *extra_pc_args, "--cflags", "--libs", "cpmdc-lbfgs"],
        check=True,
        capture_output=True,
        text=True,
        env=env,
    ).stdout.split()
    if compiler_links_libm(cc) and "-lm" not in lbfgs_flags:
        raise SystemExit(f"cpmdc-lbfgs pkg-config line has no -lm: {lbfgs_flags}")
    lbfgs_bin = lbfgs_dir / "consumer"
    run([cc, lbfgs_dir / "main.c", "-o", lbfgs_bin] + lbfgs_flags)
    run([lbfgs_bin])

    bfgs_dir = work_dir / "bfgs-consumer"
    bfgs_dir.mkdir()
    (bfgs_dir / "main.c").write_text(CONSUMER_BFGS_C, encoding="utf-8")
    bfgs_flags = subprocess.run(
        [pkg_config, *extra_pc_args, "--cflags", "--libs", "cpmdc-bfgs"],
        check=True,
        capture_output=True,
        text=True,
        env=env,
    ).stdout.split()
    if compiler_links_libm(cc) and "-lm" not in bfgs_flags:
        raise SystemExit(f"cpmdc-bfgs pkg-config line has no -lm: {bfgs_flags}")
    bfgs_bin = bfgs_dir / "consumer"
    run([cc, bfgs_dir / "main.c", "-o", bfgs_bin] + bfgs_flags)
    run([bfgs_bin])

    cg_dir = work_dir / "cg-consumer"
    cg_dir.mkdir()
    (cg_dir / "main.c").write_text(CONSUMER_CG_C, encoding="utf-8")
    cg_flags = subprocess.run(
        [pkg_config, *extra_pc_args, "--cflags", "--libs", "cpmdc-cg"],
        check=True,
        capture_output=True,
        text=True,
        env=env,
    ).stdout.split()
    if compiler_links_libm(cc) and "-lm" not in cg_flags:
        raise SystemExit(f"cpmdc-cg pkg-config line has no -lm: {cg_flags}")
    cg_bin = cg_dir / "consumer"
    run([cc, cg_dir / "main.c", "-o", cg_bin] + cg_flags)
    run([cg_bin])

    steep_dir = work_dir / "steep-consumer"
    steep_dir.mkdir()
    (steep_dir / "main.c").write_text(CONSUMER_STEEP_C, encoding="utf-8")
    steep_flags = subprocess.run(
        [pkg_config, *extra_pc_args, "--cflags", "--libs", "cpmdc-steep"],
        check=True,
        capture_output=True,
        text=True,
        env=env,
    ).stdout.split()
    if compiler_links_libm(cc) and "-lm" not in steep_flags:
        raise SystemExit(f"cpmdc-steep pkg-config line has no -lm: {steep_flags}")
    steep_bin = steep_dir / "consumer"
    run([cc, steep_dir / "main.c", "-o", steep_bin] + steep_flags)
    run([steep_bin])

    baoab_dir = work_dir / "baoab-consumer"
    baoab_dir.mkdir()
    (baoab_dir / "main.c").write_text(CONSUMER_BAOAB_C, encoding="utf-8")
    baoab_flags = subprocess.run(
        [pkg_config, *extra_pc_args, "--cflags", "--libs", "cpmdc-baoab"],
        check=True,
        capture_output=True,
        text=True,
        env=env,
    ).stdout.split()
    if compiler_links_libm(cc) and "-lm" not in baoab_flags:
        raise SystemExit(f"cpmdc-baoab pkg-config line has no -lm: {baoab_flags}")
    baoab_bin = baoab_dir / "consumer"
    run([cc, baoab_dir / "main.c", "-o", baoab_bin] + baoab_flags)
    run([baoab_bin])

    rdf_dir = work_dir / "rdf-consumer"
    rdf_dir.mkdir()
    (rdf_dir / "main.c").write_text(CONSUMER_RDF_C, encoding="utf-8")
    rdf_flags = subprocess.run(
        [pkg_config, *extra_pc_args, "--cflags", "--libs", "cpmdc-rdf"],
        check=True,
        capture_output=True,
        text=True,
        env=env,
    ).stdout.split()
    if compiler_links_libm(cc) and "-lm" not in rdf_flags:
        raise SystemExit(f"cpmdc-rdf pkg-config line has no -lm: {rdf_flags}")
    rdf_bin = rdf_dir / "consumer"
    run([cc, rdf_dir / "main.c", "-o", rdf_bin] + rdf_flags)
    run([rdf_bin])

    neb_dir = work_dir / "neb-consumer"
    neb_dir.mkdir()
    (neb_dir / "main.c").write_text(CONSUMER_NEB_C, encoding="utf-8")
    neb_flags = subprocess.run(
        [pkg_config, *extra_pc_args, "--cflags", "--libs", "cpmdc-neb"],
        check=True,
        capture_output=True,
        text=True,
        env=env,
    ).stdout.split()
    if compiler_links_libm(cc) and "-lm" not in neb_flags:
        raise SystemExit(f"cpmdc-neb pkg-config line has no -lm: {neb_flags}")
    neb_bin = neb_dir / "consumer"
    run([cc, neb_dir / "main.c", "-o", neb_bin] + neb_flags)
    run([neb_bin])

    ipi_client = prefix / "bin" / "cpmdc-ipi-c"
    if os.name == "posix" and not ipi_client.is_file():
        raise SystemExit(f"cpmdc-ipi-c not installed under {prefix}")
    # Same bare environment as the libcp2k consumer: the executable must
    # open libcpmdc through its install run path, not LD_LIBRARY_PATH.
    bare_env = dict(os.environ)
    bare_env["LD_LIBRARY_PATH"] = os.pathsep.join(extra_run_dirs)
    if ipi_client.is_file():
        run([ipi_client, "--help"], env=bare_env)

    cp2k_pcs = sorted(prefix.rglob("cpmdc/gromacs/pkgconfig/libcp2k.pc"))
    if not cp2k_pcs:
        raise SystemExit(
            f"libcp2k.pc not installed under {prefix}/LIBDIR/cpmdc/gromacs/pkgconfig"
        )
    cp2k_env = dict(os.environ)
    cp2k_env["PKG_CONFIG_PATH"] = str(cp2k_pcs[0].parent)
    cp2k_flags = []
    for query in ("--cflags", "--libs"):
        cp2k_flags += subprocess.run(
            [pkg_config, *extra_pc_args, query, "libcp2k"],
            check=True,
            capture_output=True,
            text=True,
            env=cp2k_env,
        ).stdout.split()
    if not any(flag.startswith("-Wl,-rpath,") for flag in cp2k_flags):
        raise SystemExit(f"libcp2k.pc Libs carry no run path: {cp2k_flags}")
    cp2k_dir = work_dir / "libcp2k-consumer"
    cp2k_dir.mkdir()
    (cp2k_dir / "main.c").write_text(CONSUMER_CP2K_C, encoding="utf-8")
    cp2k_bin = cp2k_dir / "consumer"
    run(
        [cc, cp2k_dir / "main.c", "-o", cp2k_bin]
        + libcp2k_loader_flags()
        + cp2k_flags
        + extra_link
    )
    run([cp2k_bin], env=bare_env)

    cmake = shutil.which("cmake")
    if cmake is None:
        print("cmake not found; skipping find_package leg", flush=True)
        return
    cmake_dir = work_dir / "cmake-consumer"
    if cmake_dir.exists():
        return
    cmake_dir.mkdir()
    (cmake_dir / "main.c").write_text(CONSUMER_C, encoding="utf-8")
    (cmake_dir / "CMakeLists.txt").write_text(CONSUMER_CMAKE, encoding="utf-8")
    cmake_build = cmake_dir / "build"
    config_files = list(prefix.rglob("cpmdcConfig.cmake"))
    if not config_files:
        raise SystemExit(f"cpmdcConfig.cmake not installed under {prefix}")
    run(
        [
            cmake,
            "-S",
            cmake_dir,
            "-B",
            cmake_build,
            f"-DCMAKE_PREFIX_PATH={prefix}",
            f"-Dcpmdc_DIR={config_files[0].parent}",
            f"-DCMAKE_C_COMPILER={cc}",
            "-DCMAKE_EXE_LINKER_FLAGS=" + " ".join(extra_link),
        ]
    )
    run([cmake, "--build", cmake_build])
    run([cmake_build / "consumer"], env=run_env)

    fire_cmake_dir = work_dir / "cmake-fire-consumer"
    fire_cmake_dir.mkdir()
    (fire_cmake_dir / "main.c").write_text(CONSUMER_FIRE_C, encoding="utf-8")
    (fire_cmake_dir / "CMakeLists.txt").write_text(
        CONSUMER_CMAKE_FIRE, encoding="utf-8"
    )
    fire_cmake_build = fire_cmake_dir / "build"
    run(
        [
            cmake,
            "-S",
            fire_cmake_dir,
            "-B",
            fire_cmake_build,
            f"-DCMAKE_PREFIX_PATH={prefix}",
            f"-Dcpmdc_DIR={config_files[0].parent}",
            f"-DCMAKE_C_COMPILER={cc}",
            "-DCMAKE_EXE_LINKER_FLAGS=" + " ".join(extra_link),
        ]
    )
    run([cmake, "--build", fire_cmake_build])
    link_files = list(fire_cmake_build.rglob("link.txt"))
    if not link_files:
        raise SystemExit("cmake fire consumer produced no link.txt")
    link_text = "\n".join(
        path.read_text(encoding="utf-8", errors="replace") for path in link_files
    )
    if "cpmdc_fire" not in link_text:
        raise SystemExit(
            f"cmake fire link line misses the fire archive: {link_text}"
        )
    if compiler_links_libm(cc) and "-lm" not in link_text.split():
        raise SystemExit(f"cmake fire link line misses -lm: {link_text}")
    run([fire_cmake_build / "consumer"], env=run_env)

    lbfgs_cmake_dir = work_dir / "cmake-lbfgs-consumer"
    lbfgs_cmake_dir.mkdir()
    (lbfgs_cmake_dir / "main.c").write_text(CONSUMER_LBFGS_C, encoding="utf-8")
    (lbfgs_cmake_dir / "CMakeLists.txt").write_text(
        CONSUMER_CMAKE_LBFGS, encoding="utf-8"
    )
    lbfgs_cmake_build = lbfgs_cmake_dir / "build"
    run(
        [
            cmake,
            "-S",
            lbfgs_cmake_dir,
            "-B",
            lbfgs_cmake_build,
            f"-DCMAKE_PREFIX_PATH={prefix}",
            f"-Dcpmdc_DIR={config_files[0].parent}",
            f"-DCMAKE_C_COMPILER={cc}",
            "-DCMAKE_EXE_LINKER_FLAGS=" + " ".join(extra_link),
        ]
    )
    run([cmake, "--build", lbfgs_cmake_build])
    lbfgs_link_files = list(lbfgs_cmake_build.rglob("link.txt"))
    if not lbfgs_link_files:
        raise SystemExit("cmake lbfgs consumer produced no link.txt")
    lbfgs_link_text = "\n".join(
        path.read_text(encoding="utf-8", errors="replace")
        for path in lbfgs_link_files
    )
    if "cpmdc_lbfgs" not in lbfgs_link_text:
        raise SystemExit(
            f"cmake lbfgs link line misses the lbfgs archive: {lbfgs_link_text}"
        )
    if compiler_links_libm(cc) and "-lm" not in lbfgs_link_text.split():
        raise SystemExit(f"cmake lbfgs link line misses -lm: {lbfgs_link_text}")
    run([lbfgs_cmake_build / "consumer"], env=run_env)

    bfgs_cmake_dir = work_dir / "cmake-bfgs-consumer"
    bfgs_cmake_dir.mkdir()
    (bfgs_cmake_dir / "main.c").write_text(CONSUMER_BFGS_C, encoding="utf-8")
    (bfgs_cmake_dir / "CMakeLists.txt").write_text(
        CONSUMER_CMAKE_BFGS, encoding="utf-8"
    )
    bfgs_cmake_build = bfgs_cmake_dir / "build"
    run(
        [
            cmake,
            "-S",
            bfgs_cmake_dir,
            "-B",
            bfgs_cmake_build,
            f"-DCMAKE_PREFIX_PATH={prefix}",
            f"-Dcpmdc_DIR={config_files[0].parent}",
            f"-DCMAKE_C_COMPILER={cc}",
            "-DCMAKE_EXE_LINKER_FLAGS=" + " ".join(extra_link),
        ]
    )
    run([cmake, "--build", bfgs_cmake_build])
    bfgs_link_files = list(bfgs_cmake_build.rglob("link.txt"))
    if not bfgs_link_files:
        raise SystemExit("cmake bfgs consumer produced no link.txt")
    bfgs_link_text = "\n".join(
        path.read_text(encoding="utf-8", errors="replace")
        for path in bfgs_link_files
    )
    if "cpmdc_bfgs" not in bfgs_link_text:
        raise SystemExit(
            f"cmake bfgs link line misses the bfgs archive: {bfgs_link_text}"
        )
    if compiler_links_libm(cc) and "-lm" not in bfgs_link_text.split():
        raise SystemExit(f"cmake bfgs link line misses -lm: {bfgs_link_text}")
    run([bfgs_cmake_build / "consumer"], env=run_env)

    cg_cmake_dir = work_dir / "cmake-cg-consumer"
    cg_cmake_dir.mkdir()
    (cg_cmake_dir / "main.c").write_text(CONSUMER_CG_C, encoding="utf-8")
    (cg_cmake_dir / "CMakeLists.txt").write_text(CONSUMER_CMAKE_CG, encoding="utf-8")
    cg_cmake_build = cg_cmake_dir / "build"
    run(
        [
            cmake,
            "-S",
            cg_cmake_dir,
            "-B",
            cg_cmake_build,
            f"-DCMAKE_PREFIX_PATH={prefix}",
            f"-Dcpmdc_DIR={config_files[0].parent}",
            f"-DCMAKE_C_COMPILER={cc}",
            "-DCMAKE_EXE_LINKER_FLAGS=" + " ".join(extra_link),
        ]
    )
    run([cmake, "--build", cg_cmake_build])
    cg_link_files = list(cg_cmake_build.rglob("link.txt"))
    if not cg_link_files:
        raise SystemExit("cmake cg consumer produced no link.txt")
    cg_link_text = "\n".join(
        path.read_text(encoding="utf-8", errors="replace") for path in cg_link_files
    )
    if "cpmdc_cg" not in cg_link_text:
        raise SystemExit(f"cmake cg link line misses the cg archive: {cg_link_text}")
    if compiler_links_libm(cc) and "-lm" not in cg_link_text.split():
        raise SystemExit(f"cmake cg link line misses -lm: {cg_link_text}")
    run([cg_cmake_build / "consumer"], env=run_env)

    steep_cmake_dir = work_dir / "cmake-steep-consumer"
    steep_cmake_dir.mkdir()
    (steep_cmake_dir / "main.c").write_text(CONSUMER_STEEP_C, encoding="utf-8")
    (steep_cmake_dir / "CMakeLists.txt").write_text(
        CONSUMER_CMAKE_STEEP, encoding="utf-8"
    )
    steep_cmake_build = steep_cmake_dir / "build"
    run(
        [
            cmake,
            "-S",
            steep_cmake_dir,
            "-B",
            steep_cmake_build,
            f"-DCMAKE_PREFIX_PATH={prefix}",
            f"-Dcpmdc_DIR={config_files[0].parent}",
            f"-DCMAKE_C_COMPILER={cc}",
            "-DCMAKE_EXE_LINKER_FLAGS=" + " ".join(extra_link),
        ]
    )
    run([cmake, "--build", steep_cmake_build])
    steep_link_files = list(steep_cmake_build.rglob("link.txt"))
    if not steep_link_files:
        raise SystemExit("cmake steep consumer produced no link.txt")
    steep_link_text = "\n".join(
        path.read_text(encoding="utf-8", errors="replace")
        for path in steep_link_files
    )
    if "cpmdc_steep" not in steep_link_text:
        raise SystemExit(
            f"cmake steep link line misses the steep archive: {steep_link_text}"
        )
    if compiler_links_libm(cc) and "-lm" not in steep_link_text.split():
        raise SystemExit(f"cmake steep link line misses -lm: {steep_link_text}")
    run([steep_cmake_build / "consumer"], env=run_env)

    baoab_cmake_dir = work_dir / "cmake-baoab-consumer"
    baoab_cmake_dir.mkdir()
    (baoab_cmake_dir / "main.c").write_text(CONSUMER_BAOAB_C, encoding="utf-8")
    (baoab_cmake_dir / "CMakeLists.txt").write_text(
        CONSUMER_CMAKE_BAOAB, encoding="utf-8"
    )
    baoab_cmake_build = baoab_cmake_dir / "build"
    run(
        [
            cmake,
            "-S",
            baoab_cmake_dir,
            "-B",
            baoab_cmake_build,
            f"-DCMAKE_PREFIX_PATH={prefix}",
            f"-Dcpmdc_DIR={config_files[0].parent}",
            f"-DCMAKE_C_COMPILER={cc}",
            "-DCMAKE_EXE_LINKER_FLAGS=" + " ".join(extra_link),
        ]
    )
    run([cmake, "--build", baoab_cmake_build])
    baoab_link_files = list(baoab_cmake_build.rglob("link.txt"))
    if not baoab_link_files:
        raise SystemExit("cmake baoab consumer produced no link.txt")
    baoab_link_text = "\n".join(
        path.read_text(encoding="utf-8", errors="replace")
        for path in baoab_link_files
    )
    if "cpmdc_baoab" not in baoab_link_text:
        raise SystemExit(
            f"cmake baoab link line misses the baoab archive: {baoab_link_text}"
        )
    if compiler_links_libm(cc) and "-lm" not in baoab_link_text.split():
        raise SystemExit(f"cmake baoab link line misses -lm: {baoab_link_text}")
    run([baoab_cmake_build / "consumer"], env=run_env)

    rdf_cmake_dir = work_dir / "cmake-rdf-consumer"
    rdf_cmake_dir.mkdir()
    (rdf_cmake_dir / "main.c").write_text(CONSUMER_RDF_C, encoding="utf-8")
    (rdf_cmake_dir / "CMakeLists.txt").write_text(CONSUMER_CMAKE_RDF, encoding="utf-8")
    rdf_cmake_build = rdf_cmake_dir / "build"
    run(
        [
            cmake,
            "-S",
            rdf_cmake_dir,
            "-B",
            rdf_cmake_build,
            f"-DCMAKE_PREFIX_PATH={prefix}",
            f"-Dcpmdc_DIR={config_files[0].parent}",
            f"-DCMAKE_C_COMPILER={cc}",
            "-DCMAKE_EXE_LINKER_FLAGS=" + " ".join(extra_link),
        ]
    )
    run([cmake, "--build", rdf_cmake_build])
    rdf_link_files = list(rdf_cmake_build.rglob("link.txt"))
    if not rdf_link_files:
        raise SystemExit("cmake rdf consumer produced no link.txt")
    rdf_link_text = "\n".join(
        path.read_text(encoding="utf-8", errors="replace") for path in rdf_link_files
    )
    if "cpmdc_rdf" not in rdf_link_text:
        raise SystemExit(
            f"cmake rdf link line misses the rdf archive: {rdf_link_text}"
        )
    if compiler_links_libm(cc) and "-lm" not in rdf_link_text.split():
        raise SystemExit(f"cmake rdf link line misses -lm: {rdf_link_text}")
    run([rdf_cmake_build / "consumer"], env=run_env)


    neb_cmake_dir = work_dir / "cmake-neb-consumer"
    neb_cmake_dir.mkdir()
    (neb_cmake_dir / "main.c").write_text(CONSUMER_NEB_C, encoding="utf-8")
    (neb_cmake_dir / "CMakeLists.txt").write_text(
        CONSUMER_CMAKE_NEB, encoding="utf-8"
    )
    neb_cmake_build = neb_cmake_dir / "build"
    run(
        [
            cmake,
            "-S",
            neb_cmake_dir,
            "-B",
            neb_cmake_build,
            f"-DCMAKE_PREFIX_PATH={prefix}",
            f"-Dcpmdc_DIR={config_files[0].parent}",
            f"-DCMAKE_C_COMPILER={cc}",
            "-DCMAKE_EXE_LINKER_FLAGS=" + " ".join(extra_link),
        ]
    )
    run([cmake, "--build", neb_cmake_build])
    neb_link_files = list(neb_cmake_build.rglob("link.txt"))
    if not neb_link_files:
        raise SystemExit("cmake neb consumer produced no link.txt")
    neb_link_text = "\n".join(
        path.read_text(encoding="utf-8", errors="replace")
        for path in neb_link_files
    )
    if "cpmdc_neb" not in neb_link_text:
        raise SystemExit(
            f"cmake neb link line misses the neb archive: {neb_link_text}"
        )
    if compiler_links_libm(cc) and "-lm" not in neb_link_text.split():
        raise SystemExit(f"cmake neb link line misses -lm: {neb_link_text}")
    run([neb_cmake_build / "consumer"], env=run_env)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-dir", required=True)
    parser.add_argument("--build-root", required=True)
    parser.add_argument("--install-prefix", required=True)
    parser.add_argument("--meson", default="meson")
    parser.add_argument("--cc", default=os.environ.get("CC", "cc"))
    parser.add_argument("--fc", default=os.environ.get("FC", "gfortran"))
    parser.add_argument("--pkg-config", default="pkg-config")
    args = parser.parse_args()
    _assert_origin_resolution()

    source = Path(args.source_dir).resolve()
    build_root = Path(args.build_root).resolve()
    prefix = Path(args.install_prefix).resolve()
    relocated = build_root / "relocated-prefix"
    for stale in (build_root, prefix):
        if stale.exists():
            shutil.rmtree(stale)
    build_root.mkdir(parents=True)

    # The nested setup compiles with the compilers of the outer build. A
    # launcher such as sccache in the host's CC does not reach it.
    setup_env = dict(os.environ)
    setup_env["CC"] = args.cc
    setup_env["FC"] = args.fc
    inner_build = build_root / "package-build"
    run(
        [
            args.meson,
            "setup",
            inner_build,
            source,
            "--prefix",
            prefix,
            "-Dwith_tests=false",
            "-Dwith_lammps_plugin=disabled",
        ],
        env=setup_env,
    )
    run([args.meson, "install", "-C", inner_build], env=setup_env)

    # libcpmdc.so carries the Fortran embed shell; point the linker and the
    # runtime at the toolchain's libgfortran when cc lives in a conda-style env.
    toolchain_lib = Path(args.cc).resolve().parents[1] / "lib"
    extra_link = []
    extra_run_dirs = []
    if toolchain_lib.is_dir():
        extra_link = [f"-L{toolchain_lib}", f"-Wl,-rpath-link,{toolchain_lib}"]
        extra_run_dirs = [str(toolchain_lib)]

    check_prefix(
        prefix,
        build_root / "in-place",
        args.pkg_config,
        args.cc,
        extra_link,
        extra_run_dirs,
        [],
    )

    shutil.move(str(prefix), str(relocated))
    reject_fixed_runpaths(relocated, [prefix, inner_build])
    for label, pc_args in (("plain", []), ("define-prefix", ["--define-prefix"])):
        check_prefix(
            relocated,
            build_root / f"relocated-{label}",
            args.pkg_config,
            args.cc,
            extra_link,
            extra_run_dirs,
            pc_args,
        )
    shutil.move(str(relocated), str(prefix))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
