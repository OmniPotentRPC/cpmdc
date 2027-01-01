"""Harmonic vibrational frequencies and normal modes from a nuclear Hessian.

This module turns a Cartesian nuclear Hessian in Hartree/Bohr^2, such as the
analytic linear-response tensor returned by :meth:`cpmdc.Session.hessian` or a
central-difference tensor from :func:`numeric_hessian`, into harmonic
wavenumbers (cm^-1), unit-normalized Cartesian normal modes, and harmonic
zero-point energy (Hartree).

Masses default to IUPAC standard atomic weights in atomic mass units (amu) for
atomic numbers 1..118. Translational and rotational degrees of freedom are
projected out in mass-weighted Eckart coordinates before diagonalizing the
internal dynamical matrix, so a zero-frequency internal mode or a saddle-point
imaginary mode is never confused with a rigid-body motion.
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass
from numbers import Integral, Real
from typing import Any

import numpy as np

from cpmdc import (
    ATOMIC_NUMBER_MAX,
    ATOMIC_NUMBER_MIN,
    BOHR_TO_ANGSTROM,
    CPMDCUnsupportedResponse,
    Session,
)

# CODATA 2018 Hartree energy in inverse centimetres: E_h / (h * c).
CM1_PER_HARTREE = 219474.6313632

# CODATA 2018 constants used to convert sqrt(Hartree / (Bohr^2 * amu)) to cm^-1.
_HARTREE_J = 4.3597447222071e-18
_BOHR_M = BOHR_TO_ANGSTROM * 1.0e-10
_AMU_KG = 1.66053906660e-27
_SPEED_OF_LIGHT_CM_S = 2.99792458e10
_CM1_PER_SQRT_H_BOHR2_AMU = math.sqrt(_HARTREE_J / (_BOHR_M * _BOHR_M * _AMU_KG)) / (
    2.0 * math.pi * _SPEED_OF_LIGHT_CM_S
)

# Standard atomic weights (IUPAC) in amu for atomic numbers 1..118; radioactive
# elements without a standard weight use the mass number of a long-lived isotope.
_ATOMIC_MASSES_AMU: tuple[float, ...] = (
    1.007975,  # 1 H
    4.002602,  # 2 He
    6.9675,  # 3 Li
    9.0121831,  # 4 Be
    10.8135,  # 5 B
    12.0106,  # 6 C
    14.006855,  # 7 N
    15.9994,  # 8 O
    18.998403163,  # 9 F
    20.1797,  # 10 Ne
    22.98976928,  # 11 Na
    24.3055,  # 12 Mg
    26.9815384,  # 13 Al
    28.085,  # 14 Si
    30.973761998,  # 15 P
    32.0675,  # 16 S
    35.4515,  # 17 Cl
    39.948,  # 18 Ar
    39.0983,  # 19 K
    40.078,  # 20 Ca
    44.955908,  # 21 Sc
    47.867,  # 22 Ti
    50.9415,  # 23 V
    51.9961,  # 24 Cr
    54.938043,  # 25 Mn
    55.845,  # 26 Fe
    58.933194,  # 27 Co
    58.6934,  # 28 Ni
    63.546,  # 29 Cu
    65.38,  # 30 Zn
    69.723,  # 31 Ga
    72.63,  # 32 Ge
    74.921595,  # 33 As
    78.971,  # 34 Se
    79.904,  # 35 Br
    83.798,  # 36 Kr
    85.4678,  # 37 Rb
    87.62,  # 38 Sr
    88.90584,  # 39 Y
    91.224,  # 40 Zr
    92.90637,  # 41 Nb
    95.95,  # 42 Mo
    98.0,  # 43 Tc
    101.07,  # 44 Ru
    102.90549,  # 45 Rh
    106.42,  # 46 Pd
    107.8682,  # 47 Ag
    112.414,  # 48 Cd
    114.818,  # 49 In
    118.71,  # 50 Sn
    121.76,  # 51 Sb
    127.6,  # 52 Te
    126.90447,  # 53 I
    131.293,  # 54 Xe
    132.90545196,  # 55 Cs
    137.327,  # 56 Ba
    138.90547,  # 57 La
    140.116,  # 58 Ce
    140.90766,  # 59 Pr
    144.242,  # 60 Nd
    145.0,  # 61 Pm
    150.36,  # 62 Sm
    151.964,  # 63 Eu
    157.25,  # 64 Gd
    158.925354,  # 65 Tb
    162.5,  # 66 Dy
    164.930328,  # 67 Ho
    167.259,  # 68 Er
    168.934218,  # 69 Tm
    173.045,  # 70 Yb
    174.9668,  # 71 Lu
    178.486,  # 72 Hf
    180.94788,  # 73 Ta
    183.84,  # 74 W
    186.207,  # 75 Re
    190.23,  # 76 Os
    192.217,  # 77 Ir
    195.084,  # 78 Pt
    196.96657,  # 79 Au
    200.592,  # 80 Hg
    204.3835,  # 81 Tl
    207.2,  # 82 Pb
    208.9804,  # 83 Bi
    209.0,  # 84 Po
    210.0,  # 85 At
    222.0,  # 86 Rn
    223.0,  # 87 Fr
    226.0,  # 88 Ra
    227.0,  # 89 Ac
    232.0377,  # 90 Th
    231.03588,  # 91 Pa
    238.02891,  # 92 U
    237.0,  # 93 Np
    244.0,  # 94 Pu
    243.0,  # 95 Am
    247.0,  # 96 Cm
    247.0,  # 97 Bk
    251.0,  # 98 Cf
    252.0,  # 99 Es
    257.0,  # 100 Fm
    258.0,  # 101 Md
    259.0,  # 102 No
    266.0,  # 103 Lr
    267.0,  # 104 Rf
    268.0,  # 105 Db
    269.0,  # 106 Sg
    270.0,  # 107 Bh
    277.0,  # 108 Hs
    278.0,  # 109 Mt
    281.0,  # 110 Ds
    282.0,  # 111 Rg
    285.0,  # 112 Cn
    286.0,  # 113 Nh
    289.0,  # 114 Fl
    290.0,  # 115 Mc
    293.0,  # 116 Lv
    294.0,  # 117 Ts
    294.0,  # 118 Og
)

_PROJECTIONS = frozenset({"tr", "t", "none"})
_METHODS = frozenset({"auto", "analytic", "numeric"})

__all__ = [
    "CM1_PER_HARTREE",
    "VibrationalAnalysis",
    "atomic_mass_amu",
    "numeric_hessian",
    "session_vibrational_analysis",
    "vibrational_analysis",
]


def _check_real(value: Any, what: str) -> float:
    if isinstance(value, bool) or not isinstance(value, Real):
        raise TypeError(f"{what} must be a real number, got {type(value).__name__}")
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f"{what} must be finite")
    return result


def _check_atomic_number(value: Any) -> int:
    if isinstance(value, bool):
        raise TypeError("atomic_number must be an integer, not bool")
    if isinstance(value, Real) and not isinstance(value, Integral):
        whole = float(value)
        if not whole.is_integer():
            raise ValueError(f"atomic_number must be an integer, got {value!r}")
        number = int(whole)
    elif isinstance(value, Integral):
        number = int(value)
    else:
        raise TypeError(f"atomic_number must be an integer, got {type(value).__name__}")
    if number < ATOMIC_NUMBER_MIN or number > ATOMIC_NUMBER_MAX:
        raise ValueError(
            f"atomic_number must be in {ATOMIC_NUMBER_MIN}..{ATOMIC_NUMBER_MAX}, "
            f"got {number}"
        )
    return number


def atomic_mass_amu(atomic_number: int) -> float:
    """Return the IUPAC standard atomic weight in amu for ``atomic_number``."""
    number = _check_atomic_number(atomic_number)
    return _ATOMIC_MASSES_AMU[number - 1]


def _validate_positions(
    positions: Sequence[Sequence[float]],
) -> np.ndarray[Any, np.dtype[np.float64]]:
    rows = list(positions)
    if not rows:
        raise ValueError("positions must contain at least one atom")
    coords: list[list[float]] = []
    for index, row in enumerate(rows):
        items = list(row)
        if len(items) != 3:
            raise ValueError(f"position {index} must have three coordinates")
        coords.append([_check_real(item, "positions") for item in items])
    return np.asarray(coords, dtype=np.float64)


def _validate_masses(
    atomic_numbers: Sequence[int],
    n_atoms: int,
    masses_amu: Sequence[float] | None,
) -> np.ndarray[Any, np.dtype[np.float64]]:
    numbers = [_check_atomic_number(z) for z in atomic_numbers]
    if len(numbers) != n_atoms:
        raise ValueError("atomic_numbers must have one entry per atom")
    if masses_amu is None:
        return np.asarray(
            [_ATOMIC_MASSES_AMU[z - 1] for z in numbers], dtype=np.float64
        )
    raw = list(masses_amu)
    if len(raw) != n_atoms:
        raise ValueError("masses_amu must have one entry per atom")
    checked: list[float] = []
    for value in raw:
        mass = _check_real(value, "masses_amu")
        if mass <= 0.0:
            raise ValueError("masses_amu entries must be positive")
        checked.append(mass)
    return np.asarray(checked, dtype=np.float64)


def _validate_hessian(
    hessian_h_bohr2: Sequence[Sequence[float]],
    n_atoms: int,
) -> np.ndarray[Any, np.dtype[np.float64]]:
    dim = 3 * n_atoms
    rows = list(hessian_h_bohr2)
    if len(rows) != dim:
        raise ValueError(f"hessian_h_bohr2 must have shape ({dim}, {dim})")
    matrix: list[list[float]] = []
    for row in rows:
        items = list(row)
        if len(items) != dim:
            raise ValueError(f"hessian_h_bohr2 must have shape ({dim}, {dim})")
        matrix.append([_check_real(item, "hessian_h_bohr2") for item in items])
    return np.asarray(matrix, dtype=np.float64)


def _signed_cm1(eigenvalue: float) -> float:
    if eigenvalue == 0.0:
        return 0.0
    magnitude = math.sqrt(abs(eigenvalue)) * _CM1_PER_SQRT_H_BOHR2_AMU
    return -magnitude if eigenvalue < 0.0 else magnitude


def _external_basis(
    positions: np.ndarray[Any, np.dtype[np.float64]],
    masses: np.ndarray[Any, np.dtype[np.float64]],
    projection: str,
) -> np.ndarray[Any, np.dtype[np.float64]]:
    n_atoms = int(positions.shape[0])
    dim = 3 * n_atoms
    if projection == "none":
        return np.zeros((dim, 0), dtype=np.float64)
    sqrt_m = np.sqrt(masses)
    columns: list[np.ndarray[Any, np.dtype[np.float64]]] = []
    for axis in range(3):
        vec = np.zeros((n_atoms, 3), dtype=np.float64)
        vec[:, axis] = sqrt_m
        columns.append(vec.reshape(dim))
    if projection == "tr" and n_atoms > 1:
        total_mass = float(np.sum(masses))
        com = np.sum(masses[:, None] * positions, axis=0) / total_mass
        shifted = positions - com
        inertia = np.zeros((3, 3), dtype=np.float64)
        for atom in range(n_atoms):
            r = shifted[atom]
            inertia += masses[atom] * (float(np.dot(r, r)) * np.eye(3) - np.outer(r, r))
        _, axes = np.linalg.eigh(0.5 * (inertia + inertia.T))
        for col in range(3):
            axis_vec = axes[:, col]
            rot = np.cross(axis_vec[None, :], shifted) * sqrt_m[:, None]
            columns.append(rot.reshape(dim))
    raw = np.column_stack(columns)
    left, singular, _ = np.linalg.svd(raw, full_matrices=False)
    if singular.size == 0 or singular[0] <= 0.0:
        return np.zeros((dim, 0), dtype=np.float64)
    tol = 1.0e-10 * float(singular[0])
    keep = singular > tol
    result: np.ndarray[Any, np.dtype[np.float64]] = left[:, keep]
    return result


@dataclass(frozen=True)
class VibrationalAnalysis:
    """Harmonic vibrational frequencies, normal modes, and zero-point energy.

    ``frequencies_cm1`` holds the ``3 N - projected_count`` internal harmonic
    wavenumbers in cm^-1, sorted ascending, with negative entries denoting
    imaginary modes. ``all_frequencies_cm1`` holds all ``3 N`` unprojected
    wavenumbers in cm^-1 so residual rigid-body drift can be inspected.
    ``eigenvalues_h_bohr2_amu`` holds the internal mass-weighted Hessian
    eigenvalues in Hartree/(Bohr^2 amu). ``normal_modes`` holds one unit-norm
    Cartesian displacement tuple of shape ``(N, 3)`` per internal mode.
    ``projected_count`` is the number of translational and rotational degrees
    of freedom removed before diagonalization. ``imaginary_count`` is the
    number of internal modes below ``-imaginary_cutoff_cm1``. ``zpe_h`` is the
    harmonic zero-point energy in Hartree over strictly positive internal
    modes. ``asymmetry_max_h_bohr2`` is ``max |H - H^T|`` in Hartree/Bohr^2
    before symmetrization.
    """

    frequencies_cm1: tuple[float, ...]
    all_frequencies_cm1: tuple[float, ...]
    eigenvalues_h_bohr2_amu: tuple[float, ...]
    normal_modes: tuple[tuple[tuple[float, float, float], ...], ...]
    projected_count: int
    imaginary_count: int
    zpe_h: float
    asymmetry_max_h_bohr2: float


def vibrational_analysis(
    hessian_h_bohr2: Sequence[Sequence[float]],
    positions: Sequence[Sequence[float]],
    atomic_numbers: Sequence[int],
    *,
    masses_amu: Sequence[float] | None = None,
    projection: str = "tr",
    imaginary_cutoff_cm1: float = 0.0,
) -> VibrationalAnalysis:
    """Diagonalize a Cartesian nuclear Hessian into harmonic normal modes.

    ``hessian_h_bohr2`` is a ``3 N`` by ``3 N`` matrix in Hartree/Bohr^2 in the
    order of ``positions`` (Angstrom). ``projection`` is ``"tr"`` (project
    translations and nonzero principal-axis rotations: 5 for linear molecules,
    6 for nonlinear molecules, 3 for a single atom), ``"t"`` (project the 3
    translations, for periodic cells), or ``"none"`` (no projection).
    ``imaginary_cutoff_cm1`` must be non-negative; internal modes with signed
    frequency strictly below ``-imaginary_cutoff_cm1`` are counted in
    ``imaginary_count``.
    """
    if not isinstance(projection, str):
        raise TypeError("projection must be a string")
    if projection not in _PROJECTIONS:
        raise ValueError(
            f"projection must be one of {sorted(_PROJECTIONS)}, got {projection!r}"
        )
    cutoff = _check_real(imaginary_cutoff_cm1, "imaginary_cutoff_cm1")
    if cutoff < 0.0:
        raise ValueError("imaginary_cutoff_cm1 must be non-negative")

    pos = _validate_positions(positions)
    n_atoms = int(pos.shape[0])
    masses = _validate_masses(atomic_numbers, n_atoms, masses_amu)
    hess = _validate_hessian(hessian_h_bohr2, n_atoms)

    asymmetry = float(np.max(np.abs(hess - hess.T)))
    sym = 0.5 * (hess + hess.T)
    inv_sqrt_m = np.repeat(1.0 / np.sqrt(masses), 3)
    dynamical = sym * np.outer(inv_sqrt_m, inv_sqrt_m)
    dynamical = 0.5 * (dynamical + dynamical.T)

    all_eigvals = np.linalg.eigvalsh(dynamical)
    all_freqs = tuple(_signed_cm1(float(val)) for val in all_eigvals)

    q_ext = _external_basis(pos, masses, projection)
    projected_count = int(q_ext.shape[1])
    dim = 3 * n_atoms
    n_internal = dim - projected_count

    if n_internal == 0:
        return VibrationalAnalysis(
            frequencies_cm1=(),
            all_frequencies_cm1=all_freqs,
            eigenvalues_h_bohr2_amu=(),
            normal_modes=(),
            projected_count=projected_count,
            imaginary_count=0,
            zpe_h=0.0,
            asymmetry_max_h_bohr2=asymmetry,
        )

    if projected_count == 0:
        int_eigvals, mw_modes = np.linalg.eigh(dynamical)
    else:
        u_full, _, _ = np.linalg.svd(q_ext, full_matrices=True)
        basis = u_full[:, projected_count:]
        reduced = basis.T @ dynamical @ basis
        reduced = 0.5 * (reduced + reduced.T)
        int_eigvals, red_vecs = np.linalg.eigh(reduced)
        mw_modes = basis @ red_vecs

    freqs = tuple(_signed_cm1(float(val)) for val in int_eigvals)
    eigvals = tuple(float(val) for val in int_eigvals)

    modes_out: list[tuple[tuple[float, float, float], ...]] = []
    for col in range(n_internal):
        cart = mw_modes[:, col] * inv_sqrt_m
        norm = float(np.linalg.norm(cart))
        if norm > 0.0:
            cart = cart / norm
        reshaped = cart.reshape(n_atoms, 3)
        mode_rows = tuple(
            (float(reshaped[a, 0]), float(reshaped[a, 1]), float(reshaped[a, 2]))
            for a in range(n_atoms)
        )
        modes_out.append(mode_rows)

    imaginary_count = sum(1 for freq in freqs if freq < -cutoff)
    zpe_h = 0.5 * sum(freq for freq in freqs if freq > 0.0) / CM1_PER_HARTREE

    return VibrationalAnalysis(
        frequencies_cm1=freqs,
        all_frequencies_cm1=all_freqs,
        eigenvalues_h_bohr2_amu=eigvals,
        normal_modes=tuple(modes_out),
        projected_count=projected_count,
        imaginary_count=imaginary_count,
        zpe_h=zpe_h,
        asymmetry_max_h_bohr2=asymmetry,
    )


def numeric_hessian(
    session: Session,
    positions: Sequence[Sequence[float]],
    atomic_numbers: Sequence[int],
    cell: Sequence[Sequence[float]] | Sequence[float] | None = None,
    *,
    step_ang: float = 0.005,
) -> list[list[float]]:
    """Compute the nuclear Hessian by central differences of session forces.

    Each of the ``3 N`` Cartesian coordinates is displaced by ``+-step_ang``
    Angstrom and evaluated through :meth:`cpmdc.Session.energy_forces`. Returns
    the symmetrized ``3 N`` by ``3 N`` Hessian in Hartree/Bohr^2.
    """
    if not isinstance(session, Session):
        raise TypeError("session must be a cpmdc.Session")
    delta_ang = _check_real(step_ang, "step_ang")
    if delta_ang <= 0.0:
        raise ValueError("step_ang must be positive")
    pos = _validate_positions(positions)
    n_atoms = int(pos.shape[0])
    numbers = [_check_atomic_number(z) for z in atomic_numbers]
    if len(numbers) != n_atoms:
        raise ValueError("atomic_numbers must have one entry per atom")

    dim = 3 * n_atoms
    delta_bohr = delta_ang / BOHR_TO_ANGSTROM
    scale = -1.0 / (2.0 * delta_bohr)
    hess = np.zeros((dim, dim), dtype=np.float64)

    for col in range(dim):
        atom = col // 3
        axis = col % 3

        plus = pos.copy()
        plus[atom, axis] += delta_ang
        f_plus = np.asarray(
            session.energy_forces(plus.tolist(), numbers, cell).forces_h_bohr,
            dtype=np.float64,
        ).reshape(dim)

        minus = pos.copy()
        minus[atom, axis] -= delta_ang
        f_minus = np.asarray(
            session.energy_forces(minus.tolist(), numbers, cell).forces_h_bohr,
            dtype=np.float64,
        ).reshape(dim)

        hess[:, col] = (f_plus - f_minus) * scale

    sym = 0.5 * (hess + hess.T)
    return [[float(sym[i, j]) for j in range(dim)] for i in range(dim)]


def session_vibrational_analysis(
    session: Session,
    positions: Sequence[Sequence[float]],
    atomic_numbers: Sequence[int],
    cell: Sequence[Sequence[float]] | Sequence[float] | None = None,
    *,
    method: str = "auto",
    step_ang: float = 0.005,
    masses_amu: Sequence[float] | None = None,
    projection: str | None = None,
    imaginary_cutoff_cm1: float = 0.0,
) -> VibrationalAnalysis:
    """Compute a Hessian on ``session`` and return its vibrational analysis.

    ``method`` is ``"auto"`` (try :meth:`cpmdc.Session.hessian` and fall back
    to :func:`numeric_hessian` only on :class:`cpmdc.CPMDCUnsupportedResponse`),
    ``"analytic"`` (require :meth:`cpmdc.Session.hessian`), or ``"numeric"``
    (use :func:`numeric_hessian`). When ``projection`` is ``None``, a call with
    ``cell=None`` projects translations and rotations (``"tr"``) and a call with
    a periodic ``cell`` projects translations only (``"t"``).
    """
    if not isinstance(session, Session):
        raise TypeError("session must be a cpmdc.Session")
    if not isinstance(method, str):
        raise TypeError("method must be a string")
    if method not in _METHODS:
        raise ValueError(f"method must be one of {sorted(_METHODS)}, got {method!r}")

    effective_projection = (
        ("t" if cell is not None else "tr") if projection is None else projection
    )
    if not isinstance(effective_projection, str):
        raise TypeError("projection must be a string or None")
    if effective_projection not in _PROJECTIONS:
        raise ValueError(
            f"projection must be one of {sorted(_PROJECTIONS)}, "
            f"got {effective_projection!r}"
        )
    cutoff = _check_real(imaginary_cutoff_cm1, "imaginary_cutoff_cm1")
    if cutoff < 0.0:
        raise ValueError("imaginary_cutoff_cm1 must be non-negative")
    if method in ("auto", "numeric"):
        delta_ang = _check_real(step_ang, "step_ang")
        if delta_ang <= 0.0:
            raise ValueError("step_ang must be positive")
    pos = _validate_positions(positions)
    n_atoms = int(pos.shape[0])
    _validate_masses(atomic_numbers, n_atoms, masses_amu)

    if method == "analytic":
        hess = session.hessian(positions, atomic_numbers, cell)
    elif method == "numeric":
        hess = numeric_hessian(
            session, positions, atomic_numbers, cell, step_ang=step_ang
        )
    else:
        try:
            hess = session.hessian(positions, atomic_numbers, cell)
        except CPMDCUnsupportedResponse:
            hess = numeric_hessian(
                session, positions, atomic_numbers, cell, step_ang=step_ang
            )

    return vibrational_analysis(
        hess,
        positions,
        atomic_numbers,
        masses_amu=masses_amu,
        projection=effective_projection,
        imaginary_cutoff_cm1=imaginary_cutoff_cm1,
    )
