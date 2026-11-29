"""The GLE propagator scales its semidefinite cutoff with the matrix."""

from __future__ import annotations

import ctypes
import math
import os
from pathlib import Path


def _library() -> ctypes.CDLL:
    named = os.environ.get("CPMDC_GLE_LIBRARY")
    if named:
        path = Path(named)
        if not path.is_file():
            raise AssertionError(f"CPMDC_GLE_LIBRARY is not a file: {path}")
    else:
        from conftest import packaged_gle_library

        found = packaged_gle_library()
        if found is None:
            raise AssertionError(
                "CPMDC_GLE_LIBRARY is unset and libcpmdc_gle_load is not "
                "installed beside the package"
            )
        path = found
    lib = ctypes.CDLL(str(path))
    fn = lib.cpmdc_gle_propagator
    fn.argtypes = [
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.c_double,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
    ]
    fn.restype = ctypes.c_int
    return lib


def _propagator(
    lib: ctypes.CDLL, a: list[float], covariance: list[float], dt: float
) -> tuple[int, list[float], list[float]]:
    if len(a) != len(covariance) or len(a) == 0:
        raise AssertionError("a and covariance must be the same square matrix")
    n = int(math.isqrt(len(a)))
    if n * n != len(a):
        raise AssertionError("matrix length is not a square")
    a_buf = (ctypes.c_double * len(a))(*a)
    c_buf = (ctypes.c_double * len(covariance))(*covariance)
    drift = (ctypes.c_double * len(a))(*([7.0] * len(a)))
    diffuse = (ctypes.c_double * len(a))(*([8.0] * len(a)))
    rc = lib.cpmdc_gle_propagator(n, a_buf, c_buf, dt, drift, diffuse)
    return rc, list(drift), list(diffuse)


def test_small_negative_eigenvalue_is_rejected() -> None:
    lib = _library()
    rc, drift, diffuse = _propagator(
        lib,
        [1.0, 0.0, 0.0, 1.0],
        [1.0e-4, 0.0, 0.0, -5.0e-13],
        0.2,
    )
    assert rc == -1
    assert drift == [7.0, 7.0, 7.0, 7.0]
    assert diffuse == [8.0, 8.0, 8.0, 8.0]


def test_small_zero_eigenvalue_is_accepted() -> None:
    lib = _library()
    rc, drift, diffuse = _propagator(
        lib,
        [1.0, 0.0, 0.0, 1.0],
        [1.0e-4, 0.0, 0.0, 0.0],
        0.2,
    )
    expected = math.sqrt(1.0e-4 * (1.0 - math.exp(-0.4)))
    assert rc == 0
    assert abs(drift[0] - math.exp(-0.2)) <= 1.0e-9
    assert abs(drift[3] - math.exp(-0.2)) <= 1.0e-9
    assert abs(diffuse[0] - expected) <= 1.0e-9
    assert diffuse[3] == 0.0


def test_well_scaled_white_noise_is_accepted() -> None:
    lib = _library()
    rc, drift, diffuse = _propagator(lib, [1.0], [1.0], 1.0)
    assert rc == 0
    assert abs(drift[0] - math.exp(-1.0)) <= 1.0e-9
    assert abs(diffuse[0] - math.sqrt(1.0 - math.exp(-2.0))) <= 1.0e-9


def test_all_zero_covariance_is_accepted() -> None:
    lib = _library()
    rc, drift, diffuse = _propagator(
        lib,
        [1.0, 0.0, 0.0, 1.0],
        [0.0, 0.0, 0.0, 0.0],
        0.2,
    )
    assert rc == 0
    assert abs(drift[0] - math.exp(-0.2)) <= 1.0e-9
    assert abs(drift[3] - math.exp(-0.2)) <= 1.0e-9
    assert diffuse == [0.0, 0.0, 0.0, 0.0]


def test_roundoff_negative_on_a_small_matrix_is_accepted() -> None:
    lib = _library()
    rc, drift, _diffuse = _propagator(
        lib,
        [1.0, 0.0, 0.0, 1.0],
        [1.0e-4, 0.0, 0.0, -1.0e-17],
        0.2,
    )
    assert rc == 0
    assert abs(drift[0] - math.exp(-0.2)) <= 1.0e-9
