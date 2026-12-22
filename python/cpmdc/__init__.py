"""In-process session over libcpmdc.

Positions are Angstrom. :class:`Session` returns Hartree and Hartree/Bohr,
the native units of the C ABI. :class:`Potential` returns eV and eV/Angstrom
so an rgpot calculator can call it. One session is one handle. It is not
shared across threads: the C library keeps the active calculator in
process globals.

``CPMDC_LIBRARY``, then ``RGPOT_CPMDC_ENGINE``, then ``RGPOT_CPMD_ENGINE``,
name the shared library, which is the same order rgpot uses after an
explicit path. A wheel carries its own ``libcpmdc`` in
``.cpmdc.mesonpy.libs`` beside this package, and that copy is used when
none of the variables is set. A cell is encoded as ``ForceInput`` in
process. :func:`find_schema` returns ``schema/Potentials.capnp``, which a
wheel also carries, for encoding ``CPMDParams`` text with ``capnp encode``.
:class:`ConstantCutoff` turns on the constant-cutoff kinetic functional,
whose stress carries no Pulay stress.
"""

from __future__ import annotations

import ctypes
import ctypes.util
import math
import operator
import os
import struct
import sys
import warnings
from array import array
from collections.abc import Mapping
from dataclasses import asdict, dataclass
from itertools import chain
from numbers import Integral, Real
from pathlib import Path
from typing import Any, Sequence, cast

# src/cpmdc.c CPMDC_HARTREE_EV and src/cpmdc_params.h CPMDC_BOHR_TO_ANGSTROM.
HARTREE_TO_EV = 27.211386245988
BOHR_TO_ANGSTROM = 0.529177210903
# CODATA 2018 Hartree energy times the Avogadro constant, in thermochemical
# kilocalories (4184 J): the energy unit of LAMMPS "real" units.
HARTREE_TO_KCAL_PER_MOL = 4.3597447222071e-18 * 6.02214076e23 / 4184.0

__all__ = [
    "ATOMIC_NUMBER_MAX",
    "ATOMIC_NUMBER_MIN",
    "BOHR_TO_ANGSTROM",
    "HARTREE_TO_EV",
    "HARTREE_TO_KCAL_PER_MOL",
    "CPMDCError",
    "CPMDCInvalidArgument",
    "CPMDCUnavailable",
    "CPMDCUnsupportedPeriodicEmbedding",
    "CPMDCEvaluationFailed",
    "CPMDCDeckExternalPotential",
    "CPMDCUnsupportedResponse",
    "ConstantCutoff",
    "Evaluation",
    "MethodInfo",
    "Potential",
    "Session",
    "find_library",
    "find_schema",
    "dipole_to_e_angstrom",
    "forces_to_ev_per_angstrom",
    "params_method",
    "stress_to_ev_per_angstrom3",
]


class CPMDCError(RuntimeError):
    """The C library rejected a call, or the host could not load it.

    ``code`` is the ``CPMDCErrorCode`` of a library failure. It is 0 when the
    failure happened in Python, before the library ran.
    """

    code = 0

    def __init__(self, message: str = "", code: int | None = None) -> None:
        super().__init__(message)
        self.code = type(self).code if code is None else int(code)


class CPMDCInvalidArgument(CPMDCError):
    """The call passed a null handle, a bad buffer, or a value the library refuses."""

    code = 1


class CPMDCUnavailable(CPMDCError):
    """The CPMD backend is not linked, not ready, or this build is the link stub."""

    code = 2


class CPMDCUnsupportedPeriodicEmbedding(CPMDCError):
    """External charges were combined with a periodic cell."""

    code = 3


class CPMDCEvaluationFailed(CPMDCError):
    """The evaluation ran and did not produce a result."""

    code = 4


class CPMDCDeckExternalPotential(CPMDCError):
    """Session charges were combined with a deck-defined EXTERNAL POTENTIAL."""

    code = 5


class CPMDCUnsupportedResponse(CPMDCError):
    """The linear response of this deck, and so its Hessian, is not implemented."""

    code = 6


_ERRORS_BY_CODE = {
    CPMDCInvalidArgument.code: CPMDCInvalidArgument,
    CPMDCUnavailable.code: CPMDCUnavailable,
    CPMDCUnsupportedPeriodicEmbedding.code: CPMDCUnsupportedPeriodicEmbedding,
    CPMDCEvaluationFailed.code: CPMDCEvaluationFailed,
    CPMDCDeckExternalPotential.code: CPMDCDeckExternalPotential,
    CPMDCUnsupportedResponse.code: CPMDCUnsupportedResponse,
}


def _library_failure(lib: ctypes.CDLL, fallback: str, message: str = "") -> CPMDCError:
    """Typed exception for the library failure still stored on this thread.

    A library without ``cpmdc_last_error_code`` keeps the plain error and
    code 0. An empty stored message uses ``fallback``.
    """
    code_fn = getattr(lib, "cpmdc_last_error_code", None)
    code = 0 if code_fn is None else int(code_fn())
    if not message:
        raw = lib.cpmdc_last_error()
        message = raw.decode("utf-8", "replace") if raw else ""
    return _ERRORS_BY_CODE.get(code, CPMDCError)(message or fallback, code)


def __getattr__(name: str) -> Any:
    # CpmdcError, released in 0.4.0, is the same class under its old name.
    if name == "CpmdcError":
        warnings.warn(
            "cpmdc.CpmdcError is deprecated and will be removed; use cpmdc.CPMDCError, "
            "the same class",
            DeprecationWarning,
            stacklevel=2,
        )
        return CPMDCError
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


@dataclass(frozen=True)
class ConstantCutoff:
    """Constant-cutoff kinetic functional of a session, in Rydberg.

    The library adds ``CONSTANT CUTOFF`` to the ``&SYSTEM`` section of the
    deck, which replaces G^2 in the kinetic energy by
    ``G^2 + A [1 + erf((G^2 - E0) / sigma)]`` (Bernasconi et al., J. Phys.
    Chem. Solids 56, 501 (1995)). Plane waves above ``E0`` are penalized, so
    the energy and the stress belong to the constant cutoff ``E0`` while the
    basis keeps the cutoff of the ``CPMDParams`` message. The stress then
    carries no Pulay stress and follows the energy when the cell changes.

    ``cutoff_ry`` is ``E0``. ``height_ry`` is ``A``; ``None`` selects 50
    times the cutoff of the message. ``width_ry`` is ``sigma``; ``None``
    selects ``cutoff_ry / 10``. ``cutoff_ry + 2 * width_ry`` must not exceed
    the cutoff of the message.
    """

    cutoff_ry: float
    height_ry: float | None = None
    width_ry: float | None = None

    def __post_init__(self) -> None:
        for name, value in asdict(self).items():
            if value is None and name != "cutoff_ry":
                continue
            if isinstance(value, bool) or not isinstance(value, (int, float)):
                raise TypeError(f"{name} must be a number")
            if not math.isfinite(value) or value <= 0.0:
                raise ValueError(f"{name} must be finite and positive")
            object.__setattr__(self, name, float(value))

    @classmethod
    def coerce(cls, value: Any) -> ConstantCutoff | None:
        """``None``, a ``ConstantCutoff``, a mapping of its fields, or ``E0`` in Ry."""
        if value is None or isinstance(value, cls):
            return value
        if isinstance(value, Mapping):
            return cls(**value)
        return cls(value)

    def todict(self) -> dict[str, float]:
        """The fields that are set, in Rydberg, as JSON data."""
        return {name: value for name, value in asdict(self).items() if value is not None}


@dataclass(eq=False)
class Evaluation:
    """One finished step.

    ``energy_h`` is Hartree. ``forces_h_bohr`` is an N by 3 list of
    Hartree/Bohr forces (the negative nuclear gradient). ``stress_h_bohr3``
    is the row-major Cartesian tensor in Hartree/Bohr^3 when the step had a
    periodic cell, and ``None`` when the library did not compute stress. It
    has the OpenCPMD sign, ``-(1/V) dE/d(strain)``, the opposite of ASE's.
    ``dipole_e_bohr`` is the molecular dipole in electron Bohr when OpenCPMD
    recomputed it for this geometry, and ``None`` otherwise.
    ``charges_e`` is the per-atom Hirshfeld charge in units of e, in the
    caller's atom order, when OpenCPMD stored one for this geometry, and
    ``None`` otherwise.
    """

    energy_h: float
    forces_h_bohr: list[list[float]]
    stress_h_bohr3: list[float] | None
    dipole_e_bohr: list[float] | None = None
    charges_e: list[float] | None = None


@dataclass(frozen=True)
class MethodInfo:
    """Effective functional, charge, and multiplicity of ``CPMDParams``."""

    functional: str
    charge: int
    multiplicity: int


class _CResult(ctypes.Structure):
    _fields_ = [
        ("ok", ctypes.c_int),
        ("_pad", ctypes.c_int),
        ("energy_h", ctypes.c_double),
        ("message", ctypes.c_char * 512),
    ]


class _CStress(ctypes.Structure):
    _fields_ = [
        ("valid", ctypes.c_int),
        ("_pad", ctypes.c_int),
        ("values", ctypes.c_double * 9),
    ]


class _CDipole(ctypes.Structure):
    _fields_ = [
        ("valid", ctypes.c_int),
        ("_pad", ctypes.c_int),
        ("values", ctypes.c_double * 3),
    ]


class _CMethodInfo(ctypes.Structure):
    _fields_ = [
        ("functional", ctypes.c_char * 64),
        ("charge", ctypes.c_int),
        ("multiplicity", ctypes.c_int),
    ]


_PACKAGE_DIR = Path(__file__).resolve().parent
# meson-python's directory for libraries a wheel installs from libdir.
_WHEEL_LIBS = _PACKAGE_DIR.parent / ".cpmdc.mesonpy.libs"
_SHARED_NAMES = ("libcpmdc.so", "libcpmdc.dylib")


def _library_names() -> tuple[str, ...]:
    return ("CPMDC_LIBRARY", "RGPOT_CPMDC_ENGINE", "RGPOT_CPMD_ENGINE")


def find_library(path: str | os.PathLike[str] | None = None) -> Path:
    """Return the shared library path.

    An explicit ``path`` wins. Otherwise the environment variables
    ``CPMDC_LIBRARY``, ``RGPOT_CPMDC_ENGINE``, and ``RGPOT_CPMD_ENGINE``
    are tried in that order, then the library a wheel installs beside
    this package, then the dynamic linker, then ``build/libcpmdc.so``
    or ``build/libcpmdc.dylib`` in the working directory.
    """
    if path is not None:
        candidate = Path(path)
        if not candidate.is_file():
            raise CPMDCError(f"cpmdc library not found: {path}")
        return candidate
    for name in _library_names():
        value = os.environ.get(name)
        if value and Path(value).is_file():
            return Path(value)
    for name in _SHARED_NAMES:
        bundled = _WHEEL_LIBS / name
        if bundled.is_file():
            return bundled
    found = ctypes.util.find_library("cpmdc")
    if found:
        located = Path(found)
        if not located.is_file() and not located.is_absolute():
            # find_library() on Linux returns a soname with the directory
            # removed. ldconfig -p still has the real file.
            filename = located.name
            resolved = None
            for key in ("LD_LIBRARY_PATH", "DYLD_LIBRARY_PATH"):
                for entry in os.environ.get(key, "").split(os.pathsep):
                    if not entry:
                        continue
                    candidate = Path(entry) / filename
                    if candidate.is_file():
                        resolved = candidate
                        break
                if resolved is not None:
                    break
            if resolved is None:
                import subprocess
                try:
                    output = subprocess.check_output(
                        ["ldconfig", "-p"], stderr=subprocess.DEVNULL
                    )
                except (OSError, subprocess.CalledProcessError):
                    output = b""
                marker = "=> "
                for line in output.decode("utf-8", "replace").splitlines():
                    if filename not in line or marker not in line:
                        continue
                    candidate = Path(line.split(marker, 1)[1].strip())
                    if candidate.is_file() and (
                        candidate.name == filename
                        or candidate.name.startswith(filename + ".")
                    ):
                        resolved = candidate
                        break
            located = resolved if resolved is not None else located
        if located.is_file():
            return located
    for relative in (Path("build/libcpmdc.so"), Path("build/libcpmdc.dylib")):
        if relative.is_file():
            return relative
    raise CPMDCError(
        "cpmdc library not found. Set CPMDC_LIBRARY to the shared library."
    )


def find_schema(path: str | os.PathLike[str] | None = None) -> Path:
    """Return ``schema/Potentials.capnp``.

    An explicit ``path`` wins, then ``CPMDC_SCHEMA``, then the copy
    installed inside this package by a wheel, then
    ``schema/Potentials.capnp`` in the working directory.
    """
    if path is not None:
        candidate = Path(path)
        if not candidate.is_file():
            raise CPMDCError(f"CPMD schema not found: {path}")
        return candidate
    env = os.environ.get("CPMDC_SCHEMA")
    if env and Path(env).is_file():
        return Path(env)
    bundled = _PACKAGE_DIR / "schema" / "Potentials.capnp"
    if bundled.is_file():
        return bundled
    relative = Path("schema/Potentials.capnp")
    if relative.is_file():
        return relative
    raise CPMDCError(
        "CPMD schema not found. Set CPMDC_SCHEMA to schema/Potentials.capnp."
    )


def forces_to_ev_per_angstrom(forces_h_bohr: Sequence[Sequence[float]]) -> list[list[float]]:
    """Convert Hartree/Bohr forces to eV/Angstrom."""
    scale = HARTREE_TO_EV / BOHR_TO_ANGSTROM
    return [[component * scale for component in row] for row in forces_h_bohr]


def dipole_to_e_angstrom(dipole_e_bohr: Sequence[float]) -> list[float]:
    """Convert a three-component molecular dipole from electron Bohr to e*Angstrom."""
    values = list(dipole_e_bohr)
    if len(values) != 3:
        raise ValueError("dipole must have 3 components")
    return [component * BOHR_TO_ANGSTROM for component in values]


def stress_to_ev_per_angstrom3(stress_h_bohr3: Sequence[float]) -> list[float]:
    """Convert a row-major Hartree/Bohr^3 tensor to eV/Angstrom^3.

    The sign is kept; :meth:`Potential.evaluate` negates the result to
    ASE's ``(1/V) dE/d(strain)``.
    """
    if len(stress_h_bohr3) != 9:
        raise ValueError("stress must have 9 components")
    scale = HARTREE_TO_EV / (BOHR_TO_ANGSTROM ** 3)
    return [component * scale for component in stress_h_bohr3]


def _finite(value: Any, what: str) -> float:
    number = float(value)
    if number != number or number in (float("inf"), float("-inf")):
        raise ValueError(f"{what} must be finite")
    return number


_FORMATS = {ctypes.c_double: "d", ctypes.c_int: "i"}
# Exact types that array(typecode, items) converts the way the checked loops
# below do. A bool, a NumPy scalar, or a string is left to those loops, which
# keep their own acceptance rules and messages.
_PLAIN_SCALARS = {ctypes.c_double: frozenset({float, int}), ctypes.c_int: frozenset({int})}
_PLAIN_ROWS = frozenset({list, tuple})


def _packed(items: list[Any], ctype: Any, nested: bool) -> array[Any] | None:
    """``items`` as one array; ``None`` if a checked loop must decide.

    ``nested`` lets ``items`` be rows, lists or tuples that are flattened one
    level. Only plain ``float`` and ``int`` entries qualify (``int`` alone for
    ``c_int``), so the array holds exactly what the checked loops would
    accept, converted by the same rounding. Anything else, including a
    value ``array`` refuses, returns ``None``.
    """
    kinds = set(map(type, items))
    if nested and kinds and kinds <= _PLAIN_ROWS:
        items = list(chain.from_iterable(items))
        kinds = set(map(type, items))
    if not kinds <= _PLAIN_SCALARS[ctype]:
        return None
    try:
        return array(_FORMATS[ctype], items)
    except (TypeError, ValueError, OverflowError):
        return None


def _all_finite(values: Any) -> bool:
    """True when every entry is finite; False means "look closer", not "non-finite".

    A sum is finite only when every term is, since ``inf`` and ``nan``
    survive addition. A sum that overflows is also False, and the caller then
    checks the entries one by one.
    """
    return math.isfinite(sum(values))


def _positions(positions: Sequence[Sequence[float]]) -> tuple[int, array[float]]:
    view = _contiguous_rows(positions)
    if view is not None:
        flat = array("d")
        flat.frombytes(view.cast("B"))
        if _all_finite(flat):
            return len(flat) // 3, flat
    rows = list(positions)
    if not rows:
        raise ValueError("positions must contain at least one atom")
    if set(map(type, rows)) <= _PLAIN_ROWS and set(map(len, rows)) == {3}:
        packed = _packed(rows, ctypes.c_double, nested=True)
        if packed is not None and _all_finite(packed):
            return len(rows), packed
    flat = array("d")
    for index, row in enumerate(rows):
        coords = list(row)
        if len(coords) != 3:
            raise ValueError(f"position {index} must have three coordinates")
        for coord in coords:
            flat.append(_finite(coord, "positions"))
    return len(rows), flat


def _contiguous_rows(data: Any) -> memoryview | None:
    """``data`` as a C-contiguous ``float64`` buffer of shape (N, 3), N >= 1, else ``None``."""
    try:
        view = memoryview(data)
    except TypeError:
        return None
    shape = view.shape
    if (
        shape is None
        or view.ndim != 2
        or shape[1] != 3
        or shape[0] < 1
        or view.format.lstrip("@=") != "d"
        or view.itemsize != ctypes.sizeof(ctypes.c_double)
        or not view.c_contiguous
    ):
        return None
    return view


ATOMIC_NUMBER_MIN = 1
ATOMIC_NUMBER_MAX = 118
_ORBITAL_KEY_BITS = 63


def _integer(value: Any, what: str) -> int:
    """``value`` as an int; a float is accepted only when it is a whole number."""
    if isinstance(value, bool):
        raise TypeError(f"{what} must be an integer, not bool")
    if isinstance(value, Real) and not isinstance(value, Integral):
        whole = float(value)
        if not whole.is_integer():
            raise ValueError(f"{what} must be an integer, got {value!r}")
        return int(whole)
    try:
        return operator.index(value)
    except TypeError:
        raise TypeError(f"{what} must be an integer, got {type(value).__name__}") from None


def _real(value: Any, what: str) -> float:
    if isinstance(value, bool) or not isinstance(value, Real):
        raise TypeError(f"{what} must contain real numbers, got {type(value).__name__}")
    return _finite(value, what)


def _atomic_number(value: Any) -> int:
    number = _integer(value, "atomic_numbers")
    if number < ATOMIC_NUMBER_MIN or number > ATOMIC_NUMBER_MAX:
        raise ValueError(
            f"atomic numbers must be in {ATOMIC_NUMBER_MIN}..{ATOMIC_NUMBER_MAX}, got {number}"
        )
    return number


def _orbital_key(value: Any, what: str) -> int:
    key = _integer(value, what)
    if not -(1 << _ORBITAL_KEY_BITS) <= key < (1 << _ORBITAL_KEY_BITS):
        raise ValueError(f"{what} must fit a signed 64-bit integer, got {key}")
    return key


def _numbers(atomic_numbers: Sequence[int], n_atoms: int) -> array[int]:
    view = _contiguous(atomic_numbers, ctypes.c_int, n_atoms)
    if view is not None and view.ndim == 1:
        packed = array("i")
        packed.frombytes(view.cast("B"))
        if _atomic_numbers_in_range(packed):
            return packed
    items = list(atomic_numbers)
    if len(items) == n_atoms:
        plain = _packed(items, ctypes.c_int, nested=False)
        if plain is not None and _atomic_numbers_in_range(plain):
            return plain
    values = [_atomic_number(number) for number in items]
    if len(values) != n_atoms:
        raise ValueError("atomic_numbers must have one entry per atom")
    return array("i", values)


def _atomic_numbers_in_range(values: array[int]) -> bool:
    return bool(values) and ATOMIC_NUMBER_MIN <= min(values) and max(values) <= ATOMIC_NUMBER_MAX


def _cell(cell: Sequence[Sequence[float]] | Sequence[float] | None) -> list[float] | None:
    if cell is None:
        return None
    raw: list[Any] = list(cell)
    if len(raw) == 3 and all(not isinstance(item, (int, float)) for item in raw):
        flat: list[float] = []
        for row in raw:
            coords = list(row)
            if len(coords) != 3:
                raise ValueError("cell must be 3x3 or 9 numbers")
            flat.extend(_finite(coord, "cell") for coord in coords)
        return flat
    if len(raw) != 9:
        raise ValueError("cell must be 3x3 or 9 numbers")
    return [_finite(value, "cell") for value in raw]


def _contiguous(data: Any, ctype: Any, count: int) -> memoryview | None:
    try:
        view = memoryview(data)
    except TypeError:
        return None
    if (
        view.format.lstrip("@=") != _FORMATS[ctype]
        or view.itemsize != ctypes.sizeof(ctype)
        or not view.c_contiguous
        or view.nbytes != count * view.itemsize
    ):
        return None
    return view


def _flat(data: Any) -> list[Any]:
    flat: list[Any] = []
    for item in data:
        if hasattr(item, "__len__") and not isinstance(item, (str, bytes)):
            flat.extend(item)
        else:
            flat.append(item)
    return flat


def _checked_buffer(view: memoryview, ctype: Any, what: str) -> None:
    if ctype is ctypes.c_double:
        reals = view.cast("B").cast("d")
        if not _all_finite(reals) and not all(map(math.isfinite, reals)):
            raise ValueError(f"{what} must be finite")
    elif not all(
        ATOMIC_NUMBER_MIN <= value <= ATOMIC_NUMBER_MAX for value in view.cast("B").cast("i")
    ):
        raise ValueError(f"{what} must be in {ATOMIC_NUMBER_MIN}..{ATOMIC_NUMBER_MAX}")


def _in_array(data: Any, ctype: Any, count: int, what: str) -> Any:
    """``count`` values of ``ctype``; a matching writable buffer is not copied.

    A ``c_int`` array holds atomic numbers and a ``c_double`` array holds
    finite coordinates; both are checked.
    """
    view = _contiguous(data, ctype, count)
    if view is not None:
        _checked_buffer(view, ctype, what)
        if view.readonly:
            return (ctype * count).from_buffer_copy(view)
        return (ctype * count).from_buffer(data)
    items = list(data)
    plain = _packed(items, ctype, nested=True)
    if plain is not None and len(plain) == count:
        if ctype is ctypes.c_int:
            if _atomic_numbers_in_range(plain):
                return (ctype * count).from_buffer(plain)
        elif _all_finite(plain):
            return (ctype * count).from_buffer(plain)
    flat = _flat(items)
    if len(flat) != count:
        raise ValueError(f"{what} must have {count} values, got {len(flat)}")
    if ctype is ctypes.c_int:
        return (ctype * count)(*[_atomic_number(value) for value in flat])
    return (ctype * count)(*[_real(value, what) for value in flat])


def _out_array(data: Any, count: int, what: str) -> tuple[Any, Any]:
    if data is None:
        data = array("d", bytes(8 * count))
    view = _contiguous(data, ctypes.c_double, count)
    if view is None or view.readonly:
        raise ValueError(f"{what} must be a writable C-contiguous buffer of {count} doubles")
    return data, (ctypes.c_double * count).from_buffer(data)


# ForceInput in schema/Potentials.capnp: three data words (hasCharge,
# charge, hasMultiplicity, multiplicity, hasOrbitalKey, orbitalKey,
# wantStress, wantHessianVector; all zero is the schema default) and
# seven pointers (pos, atmnrs, box, lengthUnit, energyUnit, neighbors,
# hessianDisplacement).
_FORCE_INPUT_DATA_WORDS = 3
_FORCE_INPUT_POINTERS = 7
_ELEMENT_BYTE = 2
_ELEMENT_FOUR_BYTES = 4
_ELEMENT_EIGHT_BYTES = 5


def _little_endian(values: array[Any]) -> bytes:
    """The bytes of ``values`` in the little-endian order Cap'n Proto stores."""
    if sys.byteorder == "little":
        return values.tobytes()
    swapped = array(values.typecode, values)
    swapped.byteswap()
    return swapped.tobytes()


def _force_input_message(
    flat: array[float], numbers: array[int], cell: list[float] | None
) -> bytes:
    """Single-segment Cap'n Proto ``ForceInput``, laid out as ``capnp encode`` does."""
    lists: list[tuple[int, int, bytes]] = [
        (_ELEMENT_EIGHT_BYTES, len(flat), _little_endian(flat)),
        (_ELEMENT_FOUR_BYTES, len(numbers), _little_endian(numbers)),
    ]
    if cell is not None:
        lists.append((_ELEMENT_EIGHT_BYTES, 9, struct.pack("<9d", *cell)))
    for text in ("angstrom", "hartree"):
        raw = text.encode("ascii") + b"\0"
        lists.append((_ELEMENT_BYTE, len(raw), raw))
    struct_word = 1
    first_pointer = struct_word + _FORCE_INPUT_DATA_WORDS
    body = bytearray(8 * (_FORCE_INPUT_DATA_WORDS + _FORCE_INPUT_POINTERS))
    pointers: dict[int, int] = {}
    next_word = first_pointer + _FORCE_INPUT_POINTERS
    slots = [0, 1, 2, 3, 4] if cell is not None else [0, 1, 3, 4]
    for slot, (size, count, payload) in zip(slots, lists):
        pointer_word = first_pointer + slot
        offset = next_word - (pointer_word + 1)
        pointers[slot] = ((offset << 2) | 1) | ((size | (count << 3)) << 32)
        padded = payload + b"\0" * (-len(payload) % 8)
        body += padded
        next_word += len(padded) // 8
    for slot, value in pointers.items():
        start = 8 * (_FORCE_INPUT_DATA_WORDS + slot)
        body[start : start + 8] = struct.pack("<Q", value)
    root = struct.pack("<Q", (_FORCE_INPUT_DATA_WORDS | (_FORCE_INPUT_POINTERS << 16)) << 32)
    segment = root + bytes(body)
    return struct.pack("<II", 0, len(segment) // 8) + segment


def _warn_schema(stacklevel: int) -> None:
    warnings.warn(
        "the schema argument is ignored and will be removed: cpmdc encodes "
        "ForceInput in process and needs no schema file",
        DeprecationWarning,
        stacklevel=stacklevel,
    )


def _load(path: Path) -> ctypes.CDLL:
    try:
        lib = ctypes.CDLL(str(path))
    except OSError as exc:
        raise CPMDCError(f"failed to load {path}") from exc
    if hasattr(lib, "cpmdc_params_method"):
        lib.cpmdc_params_method.argtypes = [
            ctypes.c_void_p,
            ctypes.c_size_t,
            ctypes.POINTER(_CMethodInfo),
        ]
        lib.cpmdc_params_method.restype = ctypes.c_int
    lib.cpmdc_session_create.argtypes = [ctypes.c_void_p, ctypes.c_size_t]
    lib.cpmdc_session_create.restype = ctypes.c_void_p
    lib.cpmdc_session_destroy.argtypes = [ctypes.c_void_p]
    lib.cpmdc_session_destroy.restype = None
    if hasattr(lib, "cpmdc_session_set_constant_cutoff"):
        lib.cpmdc_session_set_constant_cutoff.argtypes = [
            ctypes.c_void_p,
            ctypes.c_double,
            ctypes.c_double,
            ctypes.c_double,
        ]
        lib.cpmdc_session_set_constant_cutoff.restype = ctypes.c_int
    lib.cpmdc_session_energy_forces.argtypes = [
        ctypes.c_void_p,
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_double),
    ]
    lib.cpmdc_session_energy_forces.restype = _CResult
    # Additive at ABI 0. An older library still loads.
    for name in ("cpmdc_session_hessian", "cpmdc_session_polarizability"):
        if hasattr(lib, name):
            response = getattr(lib, name)
            response.argtypes = [
                ctypes.c_void_p,
                ctypes.c_int,
                ctypes.POINTER(ctypes.c_double),
                ctypes.POINTER(ctypes.c_int),
                ctypes.POINTER(ctypes.c_double),
                ctypes.POINTER(ctypes.c_double),
            ]
            response.restype = _CResult
    lib.cpmdc_session_calculate_forces.argtypes = [
        ctypes.c_void_p,
        ctypes.c_void_p,
        ctypes.c_size_t,
        ctypes.POINTER(ctypes.c_double),
        ctypes.c_size_t,
    ]
    lib.cpmdc_session_calculate_forces.restype = _CResult
    lib.cpmdc_session_calculate_au.argtypes = [
        ctypes.c_void_p,
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
    ]
    lib.cpmdc_session_calculate_au.restype = ctypes.c_int
    lib.cpmdc_session_select_orbitals.argtypes = [ctypes.c_void_p, ctypes.c_longlong]
    lib.cpmdc_session_select_orbitals.restype = ctypes.c_int
    if hasattr(lib, "cpmdc_session_copy_orbitals"):
        lib.cpmdc_session_copy_orbitals.argtypes = [
            ctypes.c_void_p,
            ctypes.c_longlong,
            ctypes.c_longlong,
        ]
        lib.cpmdc_session_copy_orbitals.restype = ctypes.c_int
    if hasattr(lib, "cpmdc_session_set_external_charges"):
        lib.cpmdc_session_set_external_charges.argtypes = [
            ctypes.c_void_p,
            ctypes.c_size_t,
            ctypes.POINTER(ctypes.c_double),
            ctypes.POINTER(ctypes.c_double),
            ctypes.POINTER(ctypes.c_double),
        ]
        lib.cpmdc_session_set_external_charges.restype = ctypes.c_int
    if hasattr(lib, "cpmdc_session_last_external_charge_forces"):
        lib.cpmdc_session_last_external_charge_forces.argtypes = [
            ctypes.c_void_p,
            ctypes.POINTER(ctypes.c_double),
            ctypes.c_size_t,
        ]
        lib.cpmdc_session_last_external_charge_forces.restype = ctypes.c_int
    lib.cpmdc_adopt_calculator_comm.argtypes = [ctypes.c_void_p, ctypes.c_size_t, ctypes.c_int]
    lib.cpmdc_adopt_calculator_comm.restype = ctypes.c_int
    lib.cpmdc_session_last_stress.argtypes = [
        ctypes.c_void_p,
        ctypes.POINTER(_CStress),
    ]
    lib.cpmdc_session_last_stress.restype = ctypes.c_int
    # Additive at ABI 0. An older library still loads. Bind the symbol
    # only when this build exports it.
    if hasattr(lib, "cpmdc_session_last_dipole"):
        lib.cpmdc_session_last_dipole.argtypes = [
            ctypes.c_void_p,
            ctypes.POINTER(_CDipole),
        ]
        lib.cpmdc_session_last_dipole.restype = ctypes.c_int
    # Additive at ABI 0, same as the dipole reader.
    if hasattr(lib, "cpmdc_session_last_charges"):
        lib.cpmdc_session_last_charges.argtypes = [
            ctypes.c_void_p,
            ctypes.POINTER(ctypes.c_double),
            ctypes.c_size_t,
        ]
        lib.cpmdc_session_last_charges.restype = ctypes.c_int
    lib.cpmdc_last_error.argtypes = []
    lib.cpmdc_last_error.restype = ctypes.c_char_p
    if hasattr(lib, "cpmdc_last_error_code"):
        lib.cpmdc_last_error_code.argtypes = []
        lib.cpmdc_last_error_code.restype = ctypes.c_int
    lib.cpmdc_version.argtypes = []
    lib.cpmdc_version.restype = ctypes.c_char_p
    lib.cpmdc_abi_version.argtypes = []
    lib.cpmdc_abi_version.restype = ctypes.c_int
    if not hasattr(lib, "cpmdc_available"):
        raise CPMDCError(
            f"{path} has no cpmdc_available symbol; use a newer libcpmdc"
        )
    lib.cpmdc_available.argtypes = []
    lib.cpmdc_available.restype = ctypes.c_int
    return lib


def params_method(
    params: bytes | str | os.PathLike[str],
    *,
    library: str | os.PathLike[str] | None = None,
) -> MethodInfo:
    """Return the effective scalar method settings in ``CPMDParams``."""
    blob = Path(params).read_bytes() if not isinstance(params, bytes) else params
    if not blob:
        raise CPMDCError("CPMDParams buffer is empty")
    lib = _load(find_library(library))
    method_fn = getattr(lib, "cpmdc_params_method", None)
    if method_fn is None:
        raise CPMDCError(
            "this libcpmdc has no cpmdc_params_method; "
            "use a library built from cpmdc with method metadata support"
        )
    buffer = ctypes.create_string_buffer(blob)
    method = _CMethodInfo()
    if method_fn(buffer, len(blob), ctypes.byref(method)) != 0:
        raise _library_failure(
            lib, "cpmdc_params_method failed without an error message"
        )
    functional = bytes(method.functional).split(b"\0", 1)[0].decode(
        "utf-8", "replace"
    )
    return MethodInfo(functional, int(method.charge), int(method.multiplicity))


def _message(result: _CResult) -> str:
    raw = bytes(result.message).split(b"\0", 1)[0]
    return raw.decode("utf-8", "replace")


def _rows(values: array[float], n_rows: int, n_columns: int = 3) -> list[list[float]]:
    shaped = memoryview(values).cast("B").cast("d", (n_rows, n_columns))
    return cast("list[list[float]]", shaped.tolist())


class Session:
    """One ``CPMDCSession`` handle.

    ``params`` is a serialized ``CPMDParams`` message, or a path to that
    file. The session copies the bytes. ``library`` is the path of
    ``libcpmdc``; ``None`` uses :func:`find_library`. :meth:`energy_forces`
    takes Angstrom and returns Hartree, Hartree/Bohr, and Hartree/Bohr^3;
    :meth:`calculate_au` takes Bohr and returns Hartree, Hartree/Bohr, and
    Hartree. Close the session when the geometry series is finished. A
    change of atom count or elemental composition is an error from the
    library; start another session.

    ``constant_cutoff`` is a :class:`ConstantCutoff`, a mapping of its
    fields, or ``E0`` in Rydberg; the session then evaluates the
    constant-cutoff functional. A library without
    ``cpmdc_session_set_constant_cutoff``, or a value the message cannot
    take, raises :class:`CPMDCError`.

    ``schema`` is deprecated and ignored: a cell is encoded as
    ``ForceInput`` in process, so no schema file or ``capnp`` command is
    needed.
    """

    def __init__(
        self,
        params: bytes | str | os.PathLike[str],
        *,
        library: str | os.PathLike[str] | None = None,
        schema: str | os.PathLike[str] | None = None,
        constant_cutoff: ConstantCutoff | Mapping[str, float] | float | None = None,
    ) -> None:
        if schema is not None:
            _warn_schema(stacklevel=3)
        cutoff = ConstantCutoff.coerce(constant_cutoff)
        blob = Path(params).read_bytes() if not isinstance(params, bytes) else params
        if not blob:
            raise CPMDCError("CPMDParams buffer is empty")
        self._lib = _load(find_library(library))
        self._dipole_seen: bool | None = None
        self._charges_seen: bool | None = None
        self._charges_e: list[float] | None = None
        self._n_atoms = 0
        if cutoff is not None and not hasattr(self._lib, "cpmdc_session_set_constant_cutoff"):
            raise CPMDCError(
                "this libcpmdc has no cpmdc_session_set_constant_cutoff; "
                "use a library built from cpmdc with constant-cutoff support"
            )
        buffer = ctypes.create_string_buffer(blob)
        handle = self._lib.cpmdc_session_create(buffer, len(blob))
        if not handle:
            raise self._fail("cpmdc_session_create failed")
        self._handle = handle
        if cutoff is not None:
            # src/cpmdc_params.c treats a non-positive height or width as unset
            # and then uses 50 times the deck cutoff and a tenth of E0.
            height = 0.0 if cutoff.height_ry is None else cutoff.height_ry
            width = 0.0 if cutoff.width_ry is None else cutoff.width_ry
            status = self._lib.cpmdc_session_set_constant_cutoff(
                handle, cutoff.cutoff_ry, height, width
            )
            if status != 0:
                exc = self._fail("cpmdc_session_set_constant_cutoff failed")
                self.close()
                raise exc

    def _error(self) -> str:
        text = self._lib.cpmdc_last_error()
        return text.decode("utf-8", "replace") if text else ""

    def _fail(self, fallback: str, message: str = "") -> CPMDCError:
        """Typed exception for the library failure still stored on this thread."""
        return _library_failure(self._lib, fallback, message)

    def version(self) -> str:
        """Compiled library version string."""
        text = self._lib.cpmdc_version()
        return text.decode("utf-8", "replace") if text else ""

    def abi_version(self) -> int:
        """Numeric ABI generation of the loaded library."""
        return int(self._lib.cpmdc_abi_version())

    def available(self) -> bool:
        """True when this build is linked to OpenCPMD."""
        return bool(self._lib.cpmdc_available())

    def energy_forces(
        self,
        positions: Sequence[Sequence[float]],
        atomic_numbers: Sequence[int],
        cell: Sequence[Sequence[float]] | Sequence[float] | None = None,
    ) -> Evaluation:
        """Energy, forces, and stress for one geometry.

        ``positions`` is Angstrom, shape (N, 3). ``atomic_numbers`` has one
        entry per atom, in 1..118. ``cell`` is an Angstrom 3x3 matrix, or
        nine numbers in row-major order. Omit it for an isolated system.
        A cell is sent as a ``ForceInput`` message built in process.
        Returns :class:`Evaluation` in Hartree, Hartree/Bohr, and
        Hartree/Bohr^3. A closed session raises :class:`CPMDCError`.
        """
        n_atoms, flat = _positions(positions)
        numbers = _numbers(atomic_numbers, n_atoms)
        box = _cell(cell)
        forces = array("d", [0.0]) * (n_atoms * 3)
        force_buf = (ctypes.c_double * (n_atoms * 3)).from_buffer(forces)
        pos_buf = (ctypes.c_double * (n_atoms * 3)).from_buffer(flat)
        num_buf = (ctypes.c_int * n_atoms).from_buffer(numbers)
        if not getattr(self, "_handle", None):
            raise CPMDCError("the session is closed; open a new Session")
        self._clear_cached_charges()
        if box is None:
            result = self._lib.cpmdc_session_energy_forces(
                self._handle, n_atoms, pos_buf, num_buf, force_buf
            )
        else:
            encoded = _force_input_message(flat, numbers, box)
            payload = ctypes.create_string_buffer(encoded, len(encoded))
            result = self._lib.cpmdc_session_calculate_forces(
                self._handle, payload, len(encoded), force_buf, n_atoms * 3
            )
        if not result.ok:
            raise self._fail(
                "evaluation failed", _message(result) or self._error() or "evaluation failed"
            )
        stress = _CStress()
        have = self._lib.cpmdc_session_last_stress(self._handle, ctypes.byref(stress))
        tensor = [float(stress.values[i]) for i in range(9)] if have == 0 and stress.valid else None
        dipole_value = self._last_dipole()
        self._n_atoms = n_atoms
        charges_value = self._last_charges()
        return Evaluation(
            float(result.energy_h),
            _rows(forces, n_atoms),
            tensor,
            dipole_value,
            charges_value,
        )

    def hessian(
        self,
        positions: Sequence[Sequence[float]],
        atomic_numbers: Sequence[int],
        cell: Sequence[Sequence[float]] | Sequence[float] | None = None,
    ) -> list[list[float]]:
        """Second derivatives of the energy in the nuclear positions.

        The arguments are those of :meth:`energy_forces`. Returns ``3 N``
        rows of ``3 N`` values in Hartree/Bohr^2, in the order of the
        positions: ``h[3 * a + i][3 * b + j]`` is ``d^2E / dR_ai dR_bj``.
        With OpenCPMD linked it is analytic, from linear response. A deck
        whose response OpenCPMD does not have raises
        :class:`CPMDCUnsupportedResponse` before its SCF; differences of
        :meth:`energy_forces` give its Hessian. A library without
        ``cpmdc_session_hessian`` raises :class:`CPMDCError`.
        """
        n_atoms, values = self._response(
            "cpmdc_session_hessian", "Hessian", positions, atomic_numbers, cell
        )
        return _rows(values, 3 * n_atoms, 3 * n_atoms)

    def polarizability(
        self,
        positions: Sequence[Sequence[float]],
        atomic_numbers: Sequence[int],
        cell: Sequence[Sequence[float]] | Sequence[float] | None = None,
    ) -> list[list[float]]:
        """Static dipole polarizability of the electrons at fixed nuclei.

        The arguments are those of :meth:`energy_forces`. Returns the
        symmetric 3x3 tensor in Bohr^3. In a periodic cell it is the response
        of the cell dipole to the macroscopic field. The failures are those
        of :meth:`hessian`.
        """
        _, values = self._response(
            "cpmdc_session_polarizability", "polarizability", positions, atomic_numbers, cell
        )
        return _rows(values, 3)

    def _response(
        self,
        symbol: str,
        quantity: str,
        positions: Sequence[Sequence[float]],
        atomic_numbers: Sequence[int],
        cell: Sequence[Sequence[float]] | Sequence[float] | None,
    ) -> tuple[int, array[float]]:
        """The atom count and the values one linear-response call wrote."""
        n_atoms, flat = _positions(positions)
        numbers = _numbers(atomic_numbers, n_atoms)
        box = _cell(cell)
        if not getattr(self, "_handle", None):
            raise CPMDCError("the session is closed; open a new Session")
        function = getattr(self._lib, symbol, None)
        if function is None:
            raise CPMDCError(
                f"this libcpmdc has no {symbol}; "
                f"use a library built from cpmdc with {quantity} support"
            )
        count = 9 * n_atoms * n_atoms if quantity == "Hessian" else 9
        values, buffer = _out_array(None, count, quantity)
        self._clear_cached_charges()
        result = function(
            self._handle,
            n_atoms,
            (ctypes.c_double * (n_atoms * 3)).from_buffer(flat),
            (ctypes.c_int * n_atoms).from_buffer(numbers),
            None if box is None else (ctypes.c_double * 9)(*box),
            buffer,
        )
        if not result.ok:
            raise self._fail(
                "evaluation failed", _message(result) or self._error() or "evaluation failed"
            )
        self._n_atoms = n_atoms
        self._last_dipole()
        self._last_charges()
        return n_atoms, values

    def _dipole_reader(self) -> Any:
        return getattr(self._lib, "cpmdc_session_last_dipole", None)

    def _missing_dipole_symbol(self) -> str | None:
        """Error text when this library cannot return a dipole, else ``None``."""
        if self._dipole_reader() is None:
            return (
                "this libcpmdc has no cpmdc_session_last_dipole; "
                "use a library built from cpmdc with dipole support"
            )
        return None

    def _last_dipole(self) -> list[float] | None:
        """The dipole of the last evaluation in electron Bohr, or ``None``.

        Also records whether that evaluation produced one, for
        :meth:`dipole_possible`. A library without
        ``cpmdc_session_last_dipole`` leaves the dipole unavailable and does
        not fail the evaluation. Requesting the dipole, as ASE does, is what
        raises.
        """
        reader = self._dipole_reader()
        if reader is None:
            self._dipole_seen = False
            return None
        dipole = _CDipole()
        have = reader(self._handle, ctypes.byref(dipole))
        value = (
            [float(dipole.values[i]) for i in range(3)]
            if have == 0 and dipole.valid
            else None
        )
        self._dipole_seen = value is not None
        return value

    def dipole_possible(self) -> bool:
        """Whether this session can produce a molecular dipole.

        Only a library that exports ``cpmdc_session_last_dipole`` and is
        linked to OpenCPMD can, and only for a periodic Gamma-point deck
        that asks for ``DIPOLE DYNAMICS`` or ``PROP / DIPOLE MOMENT BERRY``.
        The reference evaluator never can, and neither can a library built
        before that symbol existed. Before the first evaluation the deck is
        not known to OpenCPMD, so a linked library that has the symbol
        answers ``True``. After an evaluation the answer is whether that
        evaluation produced a dipole. A closed session answers ``False``.
        """
        if not getattr(self, "_handle", None):
            return False
        if self._dipole_reader() is None:
            return False
        if not self.available():
            return False
        return self._dipole_seen is not False

    def _charges_reader(self) -> Any:
        return getattr(self._lib, "cpmdc_session_last_charges", None)

    def _missing_charges_symbol(self) -> str | None:
        """Error text when this library cannot return charges, else ``None``."""
        if self._charges_reader() is None:
            return (
                "this libcpmdc has no cpmdc_session_last_charges; "
                "use a library built from cpmdc with Hirshfeld charge support"
            )
        return None

    def _clear_cached_charges(self) -> None:
        """Drop Hirshfeld charges cached from an earlier successful step.

        The library clears its charge snapshot for the step it is about
        to run. A failed step must not leave the previous values visible.
        """
        self._charges_e = None
        self._charges_seen = False

    def _last_charges(self) -> list[float] | None:
        """Hirshfeld charges of the last evaluation, in e, or ``None``.

        A 0 return writes one value per atom. The library stores one
        charge per atom of that evaluation, outside
        ``CPMDCPropertySnapshot``, so a buffer one shorter than the atom
        count must fail and the full buffer must succeed.
        """
        reader = self._charges_reader()
        n = self._n_atoms
        if reader is None or not getattr(self, "_handle", None) or n < 1:
            self._charges_seen = False
            self._charges_e = None
            return None
        buf = (ctypes.c_double * n)()
        if n > 1 and int(reader(self._handle, buf, n - 1)) == 0:
            self._charges_seen = False
            self._charges_e = None
            return None
        if int(reader(self._handle, buf, n)) != 0:
            self._charges_seen = False
            self._charges_e = None
            return None
        self._charges_seen = True
        self._charges_e = [float(buf[i]) for i in range(n)]
        return list(self._charges_e)

    def charges(self) -> list[float] | None:
        """Per-atom Hirshfeld charges of the last evaluation, in e.

        ``None`` when the session is closed, before the first evaluation,
        when that evaluation stored no charges, and after an evaluation
        that failed. The reference evaluator and a library without
        ``cpmdc_session_last_charges`` store none.
        """
        if not getattr(self, "_handle", None):
            return None
        stored = self._charges_e
        return None if stored is None else list(stored)

    def charges_possible(self) -> bool:
        """Whether this session can produce per-atom Hirshfeld charges.

        Only a library that exports ``cpmdc_session_last_charges`` and is
        linked to OpenCPMD can. The reference evaluator never can, and
        neither can a library built before that symbol existed. Before the
        first evaluation the deck is not known, so a linked library that
        has the symbol answers ``True``. After an evaluation the answer is
        whether that evaluation stored charges. K points, broken symmetry,
        a species without a weight function, an unconverged SCF, and
        ``CPMDC_CHARGE_SNAPSHOT=0`` store none. A closed session answers
        ``False``.
        """
        if not getattr(self, "_handle", None):
            return False
        if self._charges_reader() is None:
            return False
        if not self.available():
            return False
        return self._charges_seen is not False

    def calculate_au(
        self,
        positions_bohr: Any,
        atomic_numbers: Any,
        cell_bohr: Any = None,
        *,
        forces: Any = None,
        virial: Any = None,
    ) -> tuple[float, Any, Any]:
        """One step through ``cpmdc_session_calculate_au()``, atomic units.

        ``positions_bohr`` holds ``3 * N`` Bohr coordinates, atom-major, flat
        or as N rows. ``atomic_numbers`` has N entries. ``cell_bohr`` is
        ``None`` for a system without a cell, or nine Bohr values (or three
        rows) with one lattice vector per row. A C-contiguous ``float64`` or
        ``int32`` buffer of the right size, such as a NumPy array, is passed
        without a copy.

        Returns ``(energy_h, forces, virial)``: Hartree, ``3 * N``
        Hartree/Bohr forces ``-dE/dR``, and the nine-component row-major
        virial ``-dE/d(strain)`` in Hartree, zero without a cell or a
        stress tensor. ``forces`` and ``virial`` may name writable
        ``float64`` buffers of ``3 * N`` and nine values to fill in place;
        otherwise new ``array('d')`` objects are returned.
        """
        n_atoms = len(atomic_numbers)
        if n_atoms < 1:
            raise ValueError("atomic_numbers must contain at least one atom")
        numbers = _in_array(atomic_numbers, ctypes.c_int, n_atoms, "atomic_numbers")
        positions = _in_array(positions_bohr, ctypes.c_double, 3 * n_atoms, "positions_bohr")
        cell = None if cell_bohr is None else _in_array(cell_bohr, ctypes.c_double, 9, "cell_bohr")
        forces, force_buf = _out_array(forces, 3 * n_atoms, "forces")
        virial, virial_buf = _out_array(virial, 9, "virial")
        energy = ctypes.c_double()
        if not getattr(self, "_handle", None):
            raise CPMDCError("the session is closed; open a new Session")
        self._clear_cached_charges()
        status = self._lib.cpmdc_session_calculate_au(
            self._handle, n_atoms, positions, numbers, cell, ctypes.byref(energy),
            force_buf, virial_buf,
        )
        if status != 0:
            raise self._fail("evaluation failed")
        self._n_atoms = n_atoms
        self._last_dipole()
        self._last_charges()
        return float(energy.value), forces, virial

    def set_external_charges(
        self,
        positions_angstrom: Any,
        charges_e: Any,
        widths_angstrom: Any = None,
    ) -> None:
        """Set Gaussian MM point charges for subsequent evaluations.

        Positions and optional widths are in Angstrom and charges are in units
        of the elementary charge. Passing empty positions and charges clears
        the environment. When widths are omitted, the library default is used.
        A width below 1e-12 Angstrom, or a value that is not finite, raises
        :class:`CPMDCInvalidArgument` and keeps the previous charges. Periodic
        evaluations with external charges are rejected unless
        ``CPMDC_PERIODIC_EMBEDDING`` is ``1`` on a reference build, which uses
        the Ewald field described in the C ABI reference. An OpenCPMD build
        still rejects them. A library without
        ``cpmdc_session_set_external_charges`` raises :class:`CPMDCError`.
        """
        n_charges = len(charges_e)
        positions = _in_array(
            positions_angstrom, ctypes.c_double, 3 * n_charges, "positions_angstrom"
        )
        charges = _in_array(charges_e, ctypes.c_double, n_charges, "charges_e")
        widths = (
            None
            if widths_angstrom is None
            else _in_array(widths_angstrom, ctypes.c_double, n_charges, "widths_angstrom")
        )
        if not getattr(self, "_handle", None):
            raise CPMDCError("the session is closed; open a new Session")
        set_fn = getattr(self._lib, "cpmdc_session_set_external_charges", None)
        if set_fn is None:
            raise CPMDCError(
                "this libcpmdc has no cpmdc_session_set_external_charges; "
                "use a library built from cpmdc with electrostatic embedding support"
            )
        status = set_fn(self._handle, n_charges, positions, charges, widths)
        if status != 0:
            raise self._fail("setting external charges failed")

    def external_charge_forces_au(self, n_charges: int) -> Any:
        """Return forces on the last evaluation's MM charges, Hartree/Bohr."""
        if n_charges < 0:
            raise ValueError("n_charges must be non-negative")
        values, buffer = _out_array(None, 3 * n_charges, "external_charge_forces")
        if not getattr(self, "_handle", None):
            raise CPMDCError("the session is closed; open a new Session")
        forces_fn = getattr(self._lib, "cpmdc_session_last_external_charge_forces", None)
        if forces_fn is None:
            raise CPMDCError(
                "this libcpmdc has no cpmdc_session_last_external_charge_forces; "
                "use a library built from cpmdc with electrostatic embedding support"
            )
        status = forces_fn(self._handle, buffer, 3 * n_charges)
        if status != 0:
            raise self._fail("external charge forces are unavailable")
        return values

    def select_orbitals(self, key: int) -> None:
        """Select the signed 64-bit integer orbital ``key`` this session evaluates under."""
        if not getattr(self, "_handle", None):
            raise CPMDCError("the session is closed; open a new Session")
        status = self._lib.cpmdc_session_select_orbitals(
            self._handle, _orbital_key(key, "key")
        )
        if status != 0:
            raise CPMDCError(self._error() or "cpmdc_session_select_orbitals failed")

    def copy_orbitals(self, from_key: int, to_key: int) -> None:
        """Copy stored orbitals from signed 64-bit integer ``from_key`` to ``to_key``."""
        if not getattr(self, "_handle", None):
            raise CPMDCError("the session is closed; open a new Session")
        copy_fn = getattr(self._lib, "cpmdc_session_copy_orbitals", None)
        if copy_fn is None:
            raise CPMDCError(
                "this libcpmdc has no cpmdc_session_copy_orbitals; "
                "use a library built from cpmdc with orbital copy support"
            )
        status = copy_fn(
            self._handle,
            _orbital_key(from_key, "from_key"),
            _orbital_key(to_key, "to_key"),
        )
        if status != 0:
            raise CPMDCError(self._error() or "cpmdc_session_copy_orbitals failed")

    def close(self) -> None:
        """Destroy the session handle. A second close does nothing."""
        handle = getattr(self, "_handle", None)
        if handle:
            self._lib.cpmdc_session_destroy(handle)
            self._handle = None

    def __enter__(self) -> Session:
        return self

    def __exit__(self, *_exc: object) -> None:
        self.close()

    def __del__(self) -> None:
        try:
            self.close()
        except Exception:
            return


class Potential:
    """rgpot-shaped provider.

    ``params`` is a serialized ``CPMDParams`` message or a path to that
    file; ``library`` is the path of ``libcpmdc`` or ``None`` for
    :func:`find_library`; ``constant_cutoff`` (in Rydberg) is passed to
    :class:`Session`; ``schema`` is deprecated and ignored, as for
    :class:`Session`. :meth:`evaluate` takes Angstrom ``positions``, atomic
    ``numbers``, and an optional row-major ``box`` in Angstrom. It returns
    ``energy`` in eV, ``forces`` in eV/Angstrom with shape (N, 3), and
    ``stress`` as nine eV/Angstrom^3 components in row-major order when the
    library computed a tensor. The stress sign is ASE's,
    ``(1/V) dE/d(strain)``. It includes ``dipole`` in e*Angstrom only when
    OpenCPMD recomputed one for the current geometry.
    It includes ``charges`` in units of e, one per atom in the caller's
    order, only when OpenCPMD stored Hirshfeld charges for that step.
    :meth:`caps` reports that stress may be present, that a dipole may be
    present only when the evaluator can produce one, that charges may be
    present only when the evaluator can produce them, and that per-atom
    energies are not.
    """

    def __init__(
        self,
        params: bytes | str | os.PathLike[str],
        *,
        library: str | os.PathLike[str] | None = None,
        schema: str | os.PathLike[str] | None = None,
        constant_cutoff: ConstantCutoff | Mapping[str, float] | float | None = None,
    ) -> None:
        if schema is not None:
            _warn_schema(stacklevel=3)
        self._session = Session(params, library=library, constant_cutoff=constant_cutoff)

    def caps(self) -> dict[str, bool]:
        """Capabilities an rgpot calculator consults before a step.

        ``dipole`` is :meth:`Session.dipole_possible`: false for the reference
        evaluator, for a library without ``cpmdc_session_last_dipole``, and
        for a deck whose last evaluation produced no dipole. ``charges`` is
        :meth:`Session.charges_possible`. The dict is not a constant: it
        follows that session.
        """
        return {
            "stress": True,
            "dipole": self._session.dipole_possible(),
            "charges": self._session.charges_possible(),
            "energies": False,
        }

    def evaluate(
        self,
        positions: Sequence[Sequence[float]],
        numbers: Sequence[int],
        box: Sequence[Sequence[float]] | Sequence[float] | None = None,
    ) -> dict[str, Any]:
        """One step from Angstrom ``positions`` and ``box`` to eV, eV/Angstrom, and eV/Angstrom^3."""
        done = self._session.energy_forces(positions, numbers, box)
        out: dict[str, Any] = {
            "energy": done.energy_h * HARTREE_TO_EV,
            "forces": forces_to_ev_per_angstrom(done.forces_h_bohr),
        }
        if done.stress_h_bohr3 is not None:
            # The C tensor uses the OpenCPMD sign, volume * sigma = -dE/d(eps).
            # rgpot and ASE want sigma = (1/V) dE/d(eps).
            out["stress"] = [
                -component
                for component in stress_to_ev_per_angstrom3(done.stress_h_bohr3)
            ]
        if done.dipole_e_bohr is not None:
            out["dipole"] = dipole_to_e_angstrom(done.dipole_e_bohr)
        if done.charges_e is not None:
            out["charges"] = [float(value) for value in done.charges_e]
        return out

    def close(self) -> None:
        """Close the session this provider owns."""
        self._session.close()

    def __enter__(self) -> Potential:
        return self

    def __exit__(self, *_exc: object) -> None:
        self.close()
