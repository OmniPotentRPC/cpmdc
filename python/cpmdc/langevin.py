"""Opt-in white-noise Langevin step for ionic positions and velocities.

The session never calls this module. A host calls :func:`advance` with the
current force, evaluates the force at the updated positions, then calls
:func:`complete`. ``temperature_K`` and ``friction`` are the ASE names.
``friction`` is an inverse time. LAMMPS ``fix langevin`` ``damp`` and the
GROMACS ``sd`` ``tau-t`` are that coefficient's reciprocal, in the same time
unit as ``timestep``. ``kB`` converts one kelvin into the energy unit of the
forces, so an ASE force uses ``ase.units.kB`` and a Hartree force uses
:data:`HARTREE_PER_KELVIN`.
"""

from __future__ import annotations

import ctypes
import ctypes.util
import math
import os
from numbers import Real
from pathlib import Path

import numpy as np

from cpmdc import CPMDCError
from cpmdc.csvr import HARTREE_PER_KELVIN as _CSVR_HARTREE_PER_KELVIN

HARTREE_PER_KELVIN = _CSVR_HARTREE_PER_KELVIN

__all__ = ["HARTREE_PER_KELVIN", "advance", "coefficients", "complete"]

_MAX_ATOMS = 2147483647 // 3
_PACKAGE_DIR = Path(__file__).resolve().parent
_WHEEL_LIBS = _PACKAGE_DIR.parent / ".cpmdc.mesonpy.libs"
_SHARED_NAMES = ("libcpmdc_langevin.so", "libcpmdc_langevin.dylib")
_LIB: ctypes.CDLL | None = None


def _bind(lib: ctypes.CDLL) -> None:
    coeff = getattr(lib, "cpmdc_langevin_coefficients", None)
    step = getattr(lib, "cpmdc_langevin_advance", None)
    finish = getattr(lib, "cpmdc_langevin_complete", None)
    if coeff is None or step is None or finish is None:
        raise CPMDCError("libcpmdc_langevin is missing a required symbol")
    coeff.argtypes = [ctypes.c_double] * 4 + [ctypes.POINTER(ctypes.c_double)] * 5
    coeff.restype = ctypes.c_int
    step.argtypes = [
        ctypes.c_int,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
    ]
    step.restype = ctypes.c_int
    finish.argtypes = [
        ctypes.c_int,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
    ]
    finish.restype = ctypes.c_int


def _open_file(path: Path) -> ctypes.CDLL:
    try:
        lib = ctypes.CDLL(str(path))
    except OSError as exc:
        raise CPMDCError(f"libcpmdc_langevin failed to load: {path}") from exc
    _bind(lib)
    return lib


def _library() -> ctypes.CDLL:
    global _LIB
    if _LIB is not None:
        return _LIB
    named = os.environ.get("CPMDC_LANGEVIN_LIBRARY")
    if named:
        path = Path(named)
        if path.is_file():
            _LIB = _open_file(path)
            return _LIB
    for name in _SHARED_NAMES:
        candidate = _WHEEL_LIBS / name
        if candidate.is_file():
            _LIB = _open_file(candidate)
            return _LIB
    found = ctypes.util.find_library("cpmdc_langevin")
    if found:
        try:
            loaded = ctypes.CDLL(found)
        except OSError:
            loaded = None
        if loaded is not None:
            _bind(loaded)
            _LIB = loaded
            return _LIB
    for name in _SHARED_NAMES:
        for candidate in (Path("build") / name, _PACKAGE_DIR.parents[1] / "build" / name):
            if candidate.is_file():
                _LIB = _open_file(candidate)
                return _LIB
    raise CPMDCError(
        "libcpmdc_langevin was not found. Set CPMDC_LANGEVIN_LIBRARY to the shared library."
    )


def _real(name: str, value: object) -> float:
    if isinstance(value, bool) or not isinstance(value, Real):
        raise TypeError(f"{name} must be a real number")
    number = float(value)
    if not math.isfinite(number):
        raise ValueError(f"{name} must be finite")
    return number


def _flat(name: str, value: object, n: int, width: int, *, writable: bool) -> np.ndarray:
    if not isinstance(value, np.ndarray):
        raise TypeError(f"{name} must be a float64 ndarray")
    if value.dtype != np.float64:
        raise TypeError(f"{name} must be float64")
    if not value.flags.c_contiguous:
        raise ValueError(f"{name} must be C contiguous")
    if writable and not value.flags.writeable:
        raise ValueError(f"{name} must be writable")
    if width == 1 and value.shape == (n,):
        flat = value
    elif value.shape == (n, width):
        flat = value.reshape(n * width)
    else:
        raise ValueError(f"{name} has the wrong shape")
    if not np.all(np.isfinite(flat)):
        raise ValueError(f"{name} must be finite")
    return flat


def _temperature(temperature_K: object, kB: object) -> float:
    temperature = _real("temperature_K", temperature_K)
    boltzmann = _real("kB", kB)
    if temperature < 0.0:
        raise ValueError("temperature_K must be non-negative")
    if boltzmann < 0.0:
        raise ValueError("kB must be non-negative")
    thermal = boltzmann * temperature
    if not math.isfinite(thermal):
        raise ValueError("kB times temperature_K must be finite")
    return thermal


def _count(positions: np.ndarray) -> int:
    if positions.ndim == 2 and positions.shape[1] == 3:
        return int(positions.shape[0])
    raise ValueError("positions must have shape (n, 3)")


def _require_atoms(name: str, n: int) -> None:
    if n < 1:
        raise ValueError(f"{name} must contain at least one atom")
    if n > _MAX_ATOMS:
        raise ValueError(f"{name} must contain at most {_MAX_ATOMS} atoms")


def _no_overlap(
    left_name: str, left: np.ndarray, right_name: str, right: np.ndarray | None
) -> None:
    if right is not None and np.shares_memory(left, right):
        raise ValueError(f"{left_name} and {right_name} must not overlap")


def coefficients(
    mass: float,
    *,
    timestep: float,
    temperature_K: float,
    friction: float,
    kB: float,
) -> tuple[float, float, float, float, float]:
    """Return ``c1`` through ``c5`` for one mass."""
    mass_f = _real("mass", mass)
    step = _real("timestep", timestep)
    drag = _real("friction", friction)
    if mass_f <= 0.0:
        raise ValueError("mass must be positive")
    if step < 0.0:
        raise ValueError("timestep must be non-negative")
    if drag < 0.0:
        raise ValueError("friction must be non-negative")
    thermal = _temperature(temperature_K, kB)
    out = [ctypes.c_double() for _ in range(5)]
    rc = _library().cpmdc_langevin_coefficients(
        step,
        thermal,
        drag,
        mass_f,
        ctypes.byref(out[0]),
        ctypes.byref(out[1]),
        ctypes.byref(out[2]),
        ctypes.byref(out[3]),
        ctypes.byref(out[4]),
    )
    if rc != 0:
        raise CPMDCError("langevin coefficients rejected the arguments")
    return tuple(float(item.value) for item in out)  # type: ignore[return-value]


def advance(
    positions: np.ndarray,
    velocities: np.ndarray,
    forces: np.ndarray,
    masses: np.ndarray,
    xi: np.ndarray | None,
    eta: np.ndarray | None,
    *,
    timestep: float,
    temperature_K: float,
    friction: float,
    kB: float,
) -> np.ndarray:
    """Update positions and velocities and return the velocity noise.

    ``xi`` and ``eta`` are standard normal samples with the same shape as
    ``positions``. They are not read when ``friction`` is zero or the
    temperature is zero, and then they may be ``None``. The written arrays
    are ``positions``, ``velocities``, and the returned velocity noise.
    ``positions`` must not overlap ``velocities``. ``forces`` and ``masses``
    must not overlap ``positions`` or ``velocities``. When the samples are
    read, ``xi`` and ``eta`` must not overlap ``positions`` or
    ``velocities``. Position noise is written into ``positions``. The
    returned velocity noise is a new array, so it does not overlap the
    caller's arrays.
    """
    if not isinstance(positions, np.ndarray):
        raise TypeError("positions must be a float64 ndarray")
    n = _count(positions)
    _require_atoms("positions", n)
    pos = _flat("positions", positions, n, 3, writable=True)
    vel = _flat("velocities", velocities, n, 3, writable=True)
    frc = _flat("forces", forces, n, 3, writable=False)
    mass = _flat("masses", masses, n, 1, writable=False)
    step = _real("timestep", timestep)
    drag = _real("friction", friction)
    if step < 0.0:
        raise ValueError("timestep must be non-negative")
    if drag < 0.0:
        raise ValueError("friction must be non-negative")
    thermal = _temperature(temperature_K, kB)
    use_noise = drag != 0.0 and thermal != 0.0
    xi_flat: np.ndarray | None
    eta_flat: np.ndarray | None
    if use_noise:
        xi_flat = _flat("xi", xi, n, 3, writable=False)
        eta_flat = _flat("eta", eta, n, 3, writable=False)
    else:
        xi_flat = None
        eta_flat = None
    _no_overlap("positions", positions, "velocities", velocities)
    _no_overlap("forces", forces, "positions", positions)
    _no_overlap("forces", forces, "velocities", velocities)
    _no_overlap("masses", masses, "positions", positions)
    _no_overlap("masses", masses, "velocities", velocities)
    if xi_flat is not None:
        _no_overlap("xi", xi_flat, "positions", positions)
        _no_overlap("xi", xi_flat, "velocities", velocities)
    if eta_flat is not None:
        _no_overlap("eta", eta_flat, "positions", positions)
        _no_overlap("eta", eta_flat, "velocities", velocities)
    rnd = np.empty((n, 3), dtype=np.float64)
    _no_overlap("positions", positions, "rnd_vel", rnd)
    _no_overlap("velocities", velocities, "rnd_vel", rnd)
    _no_overlap("forces", forces, "rnd_vel", rnd)
    _no_overlap("masses", masses, "rnd_vel", rnd)
    if xi_flat is not None:
        _no_overlap("xi", xi_flat, "rnd_vel", rnd)
    if eta_flat is not None:
        _no_overlap("eta", eta_flat, "rnd_vel", rnd)
    rc = _library().cpmdc_langevin_advance(
        n,
        step,
        thermal,
        drag,
        mass.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        frc.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        pos.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        vel.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        None
        if xi_flat is None
        else xi_flat.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        None
        if eta_flat is None
        else eta_flat.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        rnd.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    if rc != 0:
        raise CPMDCError("langevin advance rejected the arguments")
    return rnd


def complete(
    velocities: np.ndarray,
    forces: np.ndarray,
    masses: np.ndarray,
    rnd_vel: np.ndarray | None,
    *,
    timestep: float,
    friction: float,
) -> None:
    """Apply the second velocity half, using the noise ``advance`` returned.

    ``rnd_vel`` may be ``None`` when ``friction`` is zero. When ``rnd_vel``
    is supplied, including when ``friction`` is zero, it must be a finite
    C-contiguous float64 array with the same shape as ``velocities``.
    A list raises ``TypeError``. A non-finite value raises ``ValueError``.
    The noise values are not added when ``friction`` is zero. The written
    array is ``velocities``. ``forces`` and ``masses`` must not overlap
    ``velocities``. Whenever ``rnd_vel`` is supplied, ``forces`` must not
    overlap ``rnd_vel`` and ``velocities`` must not overlap ``rnd_vel``.
    Those overlaps raise ``ValueError`` before any write.
    """
    if not isinstance(velocities, np.ndarray):
        raise TypeError("velocities must be a float64 ndarray")
    if velocities.ndim != 2 or velocities.shape[1] != 3:
        raise ValueError("velocities must have shape (n, 3)")
    n = int(velocities.shape[0])
    _require_atoms("velocities", n)
    vel = _flat("velocities", velocities, n, 3, writable=True)
    frc = _flat("forces", forces, n, 3, writable=False)
    mass = _flat("masses", masses, n, 1, writable=False)
    step = _real("timestep", timestep)
    drag = _real("friction", friction)
    if step < 0.0:
        raise ValueError("timestep must be non-negative")
    if drag < 0.0:
        raise ValueError("friction must be non-negative")
    rnd_flat: np.ndarray | None
    if rnd_vel is None and drag == 0.0:
        rnd_flat = None
    else:
        rnd_flat = _flat("rnd_vel", rnd_vel, n, 3, writable=False)
    _no_overlap("forces", forces, "velocities", velocities)
    _no_overlap("masses", masses, "velocities", velocities)
    if rnd_flat is not None:
        _no_overlap("forces", forces, "rnd_vel", rnd_flat)
        _no_overlap("velocities", velocities, "rnd_vel", rnd_flat)
    rc = _library().cpmdc_langevin_complete(
        n,
        step,
        drag,
        mass.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        frc.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        vel.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        None
        if rnd_flat is None
        else rnd_flat.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    if rc != 0:
        raise CPMDCError("langevin complete rejected the arguments")
