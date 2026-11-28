"""The Langevin step matches the published coefficients and leaves bad input alone."""

from __future__ import annotations

import ctypes
import math

import numpy as np
import pytest

from cpmdc import CPMDCError
from cpmdc.langevin import HARTREE_PER_KELVIN, _library, advance, coefficients, complete


def _formula(dt: float, kT: float, friction: float, mass: float) -> tuple[float, ...]:
    c1 = dt / 2.0 - dt * dt * friction / 8.0
    c2 = dt * friction / 2.0 - dt * dt * friction * friction / 8.0
    if friction == 0.0 or kT == 0.0:
        return (c1, c2, 0.0, 0.0, 0.0)
    sigma = math.sqrt(2.0 * kT * friction / mass)
    sdt = math.sqrt(dt)
    dt15 = dt * sdt
    c3 = sdt * sigma / 2.0 - dt15 * friction * sigma / 8.0
    c5 = dt15 * sigma / (2.0 * math.sqrt(3.0))
    c4 = friction / 2.0 * c5
    return (c1, c2, c3, c4, c5)


def test_coefficients_match_the_formula() -> None:
    got = coefficients(4.0, timestep=0.1, temperature_K=2.0, friction=0.3, kB=1.0)
    expect = _formula(0.1, 2.0, 0.3, 4.0)
    assert got == pytest.approx(expect, rel=1e-12, abs=1e-12)


def test_zero_friction_allows_samples_aliased_to_positions() -> None:
    positions = np.array([[0.0, 0.0, 0.0]], dtype=np.float64)
    velocities = np.array([[1.0, 0.0, 0.0]], dtype=np.float64)
    forces = np.array([[4.0, 0.0, 0.0]], dtype=np.float64)
    masses = np.array([2.0], dtype=np.float64)
    rnd = advance(
        positions,
        velocities,
        forces,
        masses,
        positions,
        positions,
        timestep=0.5,
        temperature_K=1.0,
        friction=0.0,
        kB=1.0,
    )
    assert velocities[0, 0] == 1.5
    assert positions[0, 0] == 0.75
    assert rnd[0, 0] == 0.0


def test_zero_temperature_with_friction_is_deterministic() -> None:
    dt = 0.5
    friction = 0.5
    mass = 2.0
    c1, c2, c3, c4, c5 = _formula(dt, 0.0, friction, mass)
    assert (c3, c4, c5) == (0.0, 0.0, 0.0)
    positions = np.array([[0.0, 0.0, 0.0]], dtype=np.float64)
    velocities = np.array([[1.0, 0.0, 0.0]], dtype=np.float64)
    forces = np.array([[4.0, 0.0, 0.0]], dtype=np.float64)
    masses = np.array([mass], dtype=np.float64)
    samples = np.array([[3.0, -1.0, 0.5]], dtype=np.float64)
    rnd = advance(
        positions,
        velocities,
        forces,
        masses,
        samples,
        samples,
        timestep=dt,
        temperature_K=0.0,
        friction=friction,
        kB=1.0,
    )
    expect_v = 1.0 + c1 * 4.0 / mass - c2 * 1.0
    expect_x = dt * expect_v
    assert velocities[0, 0] == pytest.approx(expect_v, rel=0.0, abs=0.0)
    assert positions[0, 0] == pytest.approx(expect_x, rel=0.0, abs=0.0)
    assert rnd[0, 0] == 0.0


def test_friction_zero_is_velocity_verlet() -> None:
    positions = np.array([[0.0, 0.0, 0.0]], dtype=np.float64)
    velocities = np.array([[1.0, 3.0, 5.0]], dtype=np.float64)
    forces = np.array([[4.0, 0.0, 0.0]], dtype=np.float64)
    masses = np.array([2.0], dtype=np.float64)
    noise = np.array([[math.nan, math.nan, math.nan]], dtype=np.float64)
    rnd = advance(
        positions,
        velocities,
        forces,
        masses,
        noise,
        noise,
        timestep=0.5,
        temperature_K=1.0,
        friction=0.0,
        kB=1.0,
    )
    assert velocities[0, 0] == 1.5
    assert positions[0, 0] == 0.75
    assert rnd[0, 0] == 0.0
    assert velocities[0, 1] == 3.0
    forces[0, 0] = -2.0
    complete(velocities, forces, masses, None, timestep=0.5, friction=0.0)
    assert velocities[0, 0] == 1.25


def test_general_step_matches_the_formula() -> None:
    dt = 0.1
    kT = 2.0
    friction = 0.3
    mass = 4.0
    c1, c2, c3, c4, c5 = _formula(dt, kT, friction, mass)
    positions = np.array([[-0.5, 1.0, 2.0]], dtype=np.float64)
    velocities = np.array([[0.25, 0.0, 0.0]], dtype=np.float64)
    forces = np.array([[1.5, 0.0, 0.0]], dtype=np.float64)
    masses = np.array([mass], dtype=np.float64)
    xi = np.array([[0.7, 0.0, 0.0]], dtype=np.float64)
    eta = np.array([[-1.1, 0.0, 0.0]], dtype=np.float64)
    rnd = advance(
        positions,
        velocities,
        forces,
        masses,
        xi,
        eta,
        timestep=dt,
        temperature_K=kT,
        friction=friction,
        kB=1.0,
    )
    rv = c3 * 0.7 - c4 * -1.1
    rp = c5 * -1.1
    expect_v = 0.25 + c1 * 1.5 / mass - c2 * 0.25 + rv
    expect_x = -0.5 + dt * expect_v + rp
    assert velocities[0, 0] == pytest.approx(expect_v, rel=1e-12, abs=1e-12)
    assert positions[0, 0] == pytest.approx(expect_x, rel=1e-12, abs=1e-12)
    assert rnd[0, 0] == pytest.approx(rv, rel=1e-12, abs=1e-12)
    forces[0, 0] = -0.25
    complete(velocities, forces, masses, rnd, timestep=dt, friction=friction)
    expect_v2 = expect_v + c1 * -0.25 / mass - c2 * expect_v + rv
    assert velocities[0, 0] == pytest.approx(expect_v2, rel=1e-12, abs=1e-12)


def test_rejection_leaves_the_arrays() -> None:
    positions = np.array([[1.25, 0.0, 0.0]], dtype=np.float64)
    velocities = np.array([[2.5, 0.0, 0.0]], dtype=np.float64)
    forces = np.array([[1.0, 0.0, 0.0]], dtype=np.float64)
    masses = np.array([1.0], dtype=np.float64)
    with pytest.raises(ValueError):
        advance(
            positions,
            velocities,
            forces,
            masses,
            None,
            None,
            timestep=0.1,
            temperature_K=1.0,
            friction=-0.2,
            kB=1.0,
        )
    assert positions[0, 0] == 1.25
    assert velocities[0, 0] == 2.5
    with pytest.raises(ValueError):
        coefficients(1.0, timestep=0.1, temperature_K=1.0, friction=0.2, kB=math.nan)
    with pytest.raises(CPMDCError):
        coefficients(1.0, timestep=1e300, temperature_K=1.0, friction=1.0, kB=1.0)


def test_zero_temperature_damps_a_harmonic_oscillator() -> None:
    def energy_after(friction: float) -> float:
        positions = np.array([[1.0, 0.0, 0.0]], dtype=np.float64)
        velocities = np.zeros((1, 3), dtype=np.float64)
        masses = np.array([1.0], dtype=np.float64)
        dt = 0.05
        for _ in range(400):
            forces = -positions.copy()
            rnd = advance(
                positions,
                velocities,
                forces,
                masses,
                None,
                None,
                timestep=dt,
                temperature_K=0.0,
                friction=friction,
                kB=1.0,
            )
            forces = -positions.copy()
            complete(velocities, forces, masses, rnd, timestep=dt, friction=friction)
        return float(0.5 * velocities[0, 0] ** 2 + 0.5 * positions[0, 0] ** 2)

    held = energy_after(0.0)
    damped = energy_after(0.2)
    assert held == pytest.approx(0.5, abs=0.02)
    assert damped < 0.25


def test_nonfinite_real_is_rejected() -> None:
    with pytest.raises(ValueError, match="finite"):
        coefficients(math.nan, timestep=0.1, temperature_K=1.0, friction=0.0, kB=1.0)
    with pytest.raises(ValueError, match="finite"):
        coefficients(1.0, timestep=math.inf, temperature_K=1.0, friction=0.0, kB=1.0)


def test_bool_timestep_and_mass_are_rejected() -> None:
    with pytest.raises(TypeError, match="real"):
        coefficients(True, timestep=0.1, temperature_K=1.0, friction=0.0, kB=1.0)
    with pytest.raises(TypeError, match="real"):
        coefficients(1.0, timestep=True, temperature_K=1.0, friction=0.0, kB=1.0)


def test_dtype_and_shape_are_rejected() -> None:
    positions = np.zeros((1, 3), dtype=np.float32)
    velocities = np.zeros((1, 3), dtype=np.float64)
    forces = np.zeros((1, 3), dtype=np.float64)
    masses = np.ones(1, dtype=np.float64)
    with pytest.raises(TypeError, match="float64"):
        advance(
            positions,
            velocities,
            forces,
            masses,
            None,
            None,
            timestep=0.0,
            temperature_K=0.0,
            friction=0.0,
            kB=1.0,
        )
    positions64 = np.zeros((1, 3), dtype=np.float64)
    bad_velocity = np.zeros((1, 4), dtype=np.float64)
    with pytest.raises(ValueError, match="shape"):
        advance(
            positions64,
            bad_velocity,
            forces,
            masses,
            None,
            None,
            timestep=0.0,
            temperature_K=0.0,
            friction=0.0,
            kB=1.0,
        )
    bad_mass = np.ones((2,), dtype=np.float64)
    with pytest.raises(ValueError, match="shape"):
        advance(
            positions64,
            velocities,
            forces,
            bad_mass,
            None,
            None,
            timestep=0.0,
            temperature_K=0.0,
            friction=0.0,
            kB=1.0,
        )


def test_atom_count_bound_has_its_own_message() -> None:
    limit = 2147483647 // 3
    empty = np.zeros((0, 3), dtype=np.float64)
    with pytest.raises(ValueError, match="at least one atom"):
        advance(
            empty,
            empty,
            empty,
            np.zeros((0,), dtype=np.float64),
            None,
            None,
            timestep=0.0,
            temperature_K=0.0,
            friction=0.0,
            kB=1.0,
        )
    with pytest.raises(ValueError, match="at least one atom"):
        complete(empty, empty, np.zeros((0,), dtype=np.float64), None, timestep=0.0, friction=0.0)
    base = np.zeros((1, 3), dtype=np.float64)
    huge = np.lib.stride_tricks.as_strided(
        base, shape=(limit + 1, 3), strides=(0, base.strides[1])
    )
    with pytest.raises(ValueError, match=f"at most {limit} atoms"):
        advance(
            huge,
            huge,
            huge,
            np.zeros((1,), dtype=np.float64),
            None,
            None,
            timestep=0.0,
            temperature_K=0.0,
            friction=0.0,
            kB=1.0,
        )
    with pytest.raises(ValueError, match=f"at most {limit} atoms"):
        complete(
            huge,
            huge,
            np.zeros((1,), dtype=np.float64),
            None,
            timestep=0.0,
            friction=0.0,
        )


def test_negative_friction_with_noise_arrays_is_rejected() -> None:
    positions = np.array([[1.25, 0.0, 0.0]], dtype=np.float64)
    velocities = np.array([[2.5, 0.0, 0.0]], dtype=np.float64)
    forces = np.array([[1.0, 0.0, 0.0]], dtype=np.float64)
    masses = np.array([1.0], dtype=np.float64)
    xi = np.zeros((1, 3), dtype=np.float64)
    eta = np.zeros((1, 3), dtype=np.float64)
    with pytest.raises(ValueError, match="friction"):
        advance(
            positions,
            velocities,
            forces,
            masses,
            xi,
            eta,
            timestep=0.1,
            temperature_K=1.0,
            friction=-0.2,
            kB=1.0,
        )
    assert positions[0, 0] == 1.25
    assert velocities[0, 0] == 2.5
    with pytest.raises(TypeError, match="ndarray"):
        advance(
            positions,
            velocities,
            forces,
            masses,
            None,
            None,
            timestep=0.1,
            temperature_K=1.0,
            friction=0.2,
            kB=1.0,
        )
    assert positions[0, 0] == 1.25


def test_hartree_per_kelvin_matches_csvr() -> None:
    from cpmdc.csvr import HARTREE_PER_KELVIN as csvr_value

    assert HARTREE_PER_KELVIN == csvr_value
    assert HARTREE_PER_KELVIN == 1.380649e-23 / 4.3597447222071e-18


def _quiet(**overrides: float) -> dict[str, float]:
    values = {"timestep": 0.5, "temperature_K": 0.0, "friction": 0.0, "kB": 1.0}
    values.update(overrides)
    return values


def test_noncontiguous_and_fortran_arrays_are_rejected() -> None:
    base = np.zeros((4, 3), dtype=np.float64)
    positions = base[::2]
    velocities = np.ones((2, 3), dtype=np.float64)
    forces = np.zeros((2, 3), dtype=np.float64)
    masses = np.ones(2, dtype=np.float64)
    assert positions.shape == (2, 3)
    assert not positions.flags.c_contiguous
    with pytest.raises(ValueError, match="C contiguous"):
        advance(positions, velocities, forces, masses, None, None, **_quiet())
    assert base[0, 0] == 0.0
    assert velocities[0, 0] == 1.0
    vbase = np.ones((4, 3), dtype=np.float64)
    strided = vbase[::2]
    assert strided.shape == (2, 3) and not strided.flags.c_contiguous
    kick = np.full((2, 3), 2.0, dtype=np.float64)
    with pytest.raises(ValueError, match="C contiguous"):
        complete(strided, kick, masses, None, timestep=0.5, friction=0.0)
    assert vbase[0, 0] == 1.0
    fortran = np.asfortranarray(np.zeros((2, 3), dtype=np.float64))
    fortran_v = np.ones((2, 3), dtype=np.float64)
    assert not fortran.flags.c_contiguous
    with pytest.raises(ValueError, match="C contiguous"):
        advance(
            fortran,
            fortran_v,
            np.zeros((2, 3), dtype=np.float64),
            np.ones(2, dtype=np.float64),
            None,
            None,
            **_quiet(),
        )
    assert fortran[0, 0] == 0.0
    fortran_vel = np.asfortranarray(np.ones((2, 3), dtype=np.float64))
    with pytest.raises(ValueError, match="C contiguous"):
        complete(
            fortran_vel,
            np.full((2, 3), 2.0, dtype=np.float64),
            np.ones(2, dtype=np.float64),
            None,
            timestep=0.5,
            friction=0.0,
        )
    assert fortran_vel[0, 0] == 1.0


def test_read_only_arrays_are_rejected() -> None:
    positions = np.zeros((1, 3), dtype=np.float64)
    positions.setflags(write=False)
    velocities = np.array([[1.0, 0.0, 0.0]], dtype=np.float64)
    forces = np.zeros((1, 3), dtype=np.float64)
    masses = np.ones(1, dtype=np.float64)
    with pytest.raises(ValueError, match="writable"):
        advance(positions, velocities, forces, masses, None, None, **_quiet())
    assert positions[0, 0] == 0.0
    frozen = np.array([[1.0, 0.0, 0.0]], dtype=np.float64)
    frozen.setflags(write=False)
    kick = np.array([[2.0, 0.0, 0.0]], dtype=np.float64)
    with pytest.raises(ValueError, match="writable"):
        advance(np.zeros((1, 3), dtype=np.float64), frozen, kick, masses, None, None, **_quiet())
    assert frozen[0, 0] == 1.0
    with pytest.raises(ValueError, match="writable"):
        complete(frozen, kick, masses, None, timestep=0.5, friction=0.0)
    assert frozen[0, 0] == 1.0
    sliced = np.zeros((4, 3), dtype=np.float64)[::2]
    assert sliced.shape == (2, 3) and not sliced.flags.c_contiguous
    sliced.setflags(write=False)
    with pytest.raises(ValueError):
        advance(
            sliced,
            np.ones((2, 3), dtype=np.float64),
            np.zeros((2, 3), dtype=np.float64),
            np.ones(2, dtype=np.float64),
            None,
            None,
            **_quiet(),
        )
    assert sliced[0, 0] == 0.0


def test_contiguous_view_is_updated_in_place() -> None:
    base = np.zeros((2, 3), dtype=np.float64)
    positions = base[:1]
    velocities = base[1:]
    velocities[0, 0] = 1.0
    forces = np.zeros((1, 3), dtype=np.float64)
    masses = np.ones(1, dtype=np.float64)
    assert positions.flags.c_contiguous and velocities.flags.c_contiguous
    assert not np.shares_memory(positions, velocities)
    advance(positions, velocities, forces, masses, None, None, **_quiet())
    assert positions[0, 0] == pytest.approx(0.5)
    assert velocities[0, 0] == pytest.approx(1.0)
    assert base[0, 0] == pytest.approx(0.5)
    assert base[1, 0] == pytest.approx(1.0)


def test_overlapping_positions_and_velocities_are_rejected() -> None:
    shared = np.array([[1.0, 0.0, 0.0]], dtype=np.float64)
    forces = np.zeros((1, 3), dtype=np.float64)
    masses = np.ones(1, dtype=np.float64)
    with pytest.raises(ValueError, match="overlap"):
        advance(shared, shared, forces, masses, None, None, **_quiet())
    assert shared[0, 0] == 1.0
    view = shared[:, :]
    with pytest.raises(ValueError, match="overlap"):
        advance(shared, view, forces, masses, None, None, **_quiet())
    assert shared[0, 0] == 1.0


def test_nonfinite_array_is_rejected() -> None:
    positions = np.array([[math.nan, 0.0, 0.0]], dtype=np.float64)
    velocities = np.zeros((1, 3), dtype=np.float64)
    forces = np.zeros((1, 3), dtype=np.float64)
    masses = np.ones(1, dtype=np.float64)
    with pytest.raises(ValueError, match="positions must be finite"):
        advance(positions, velocities, forces, masses, None, None, **_quiet())
    positions = np.zeros((1, 3), dtype=np.float64)
    velocities[0, 0] = math.nan
    with pytest.raises(ValueError, match="velocities must be finite"):
        advance(positions, velocities, forces, masses, None, None, **_quiet())
    velocities[0, 0] = 0.0
    forces[0, 0] = math.inf
    with pytest.raises(ValueError, match="forces must be finite"):
        advance(positions, velocities, forces, masses, None, None, **_quiet())
    masses[0] = math.nan
    forces[0, 0] = 0.0
    with pytest.raises(ValueError, match="masses must be finite"):
        complete(velocities, forces, masses, None, timestep=0.5, friction=0.0)


def test_temperature_and_boltzmann_signs_are_rejected() -> None:
    positions = np.zeros((1, 3), dtype=np.float64)
    velocities = np.ones((1, 3), dtype=np.float64)
    forces = np.zeros((1, 3), dtype=np.float64)
    masses = np.ones(1, dtype=np.float64)
    with pytest.raises(ValueError, match="temperature_K must be non-negative"):
        advance(positions, velocities, forces, masses, None, None, **_quiet(temperature_K=-1.0))
    with pytest.raises(ValueError, match="kB must be non-negative"):
        advance(positions, velocities, forces, masses, None, None, **_quiet(kB=-1.0))
    with pytest.raises(ValueError, match="kB times temperature_K must be finite"):
        advance(
            positions,
            velocities,
            forces,
            masses,
            None,
            None,
            **_quiet(temperature_K=1.0e308, kB=1.0e308),
        )
    assert positions[0, 0] == 0.0
    assert velocities[0, 0] == 1.0


def test_coefficient_signs_are_rejected() -> None:
    with pytest.raises(ValueError, match="mass must be positive"):
        coefficients(-1.0, timestep=0.1, temperature_K=0.0, friction=0.0, kB=1.0)
    with pytest.raises(ValueError, match="timestep must be non-negative"):
        coefficients(1.0, timestep=-0.1, temperature_K=0.0, friction=0.0, kB=1.0)
    with pytest.raises(ValueError, match="friction must be non-negative"):
        coefficients(1.0, timestep=0.1, temperature_K=0.0, friction=-0.2, kB=1.0)


def test_advance_and_complete_reject_bad_scalars_and_status() -> None:
    positions = np.zeros((1, 3), dtype=np.float64)
    velocities = np.array([[1.0, 0.0, 0.0]], dtype=np.float64)
    forces = np.zeros((1, 3), dtype=np.float64)
    masses = np.ones(1, dtype=np.float64)
    with pytest.raises(ValueError, match="timestep must be non-negative"):
        advance(positions, velocities, forces, masses, None, None, **_quiet(timestep=-0.1))
    with pytest.raises(ValueError, match="timestep must be non-negative"):
        complete(velocities, forces, masses, None, timestep=-0.1, friction=0.0)
    with pytest.raises(ValueError, match="friction must be non-negative"):
        complete(velocities, forces, masses, np.zeros((1, 3)), timestep=0.1, friction=-0.2)
    assert positions[0, 0] == 0.0
    assert velocities[0, 0] == 1.0
    many_x = np.zeros((2, 3), dtype=np.float64)
    many_v = np.zeros((2, 3), dtype=np.float64)
    many_v[0, 0] = 0.25
    many_f = np.zeros((2, 3), dtype=np.float64)
    many_f[1, 0] = 1.0e308
    many_m = np.array([1.0, 1.0e-300], dtype=np.float64)
    with pytest.raises(CPMDCError, match="advance"):
        advance(many_x, many_v, many_f, many_m, None, None, **_quiet(timestep=0.1))
    assert many_x[0, 0] == 0.0
    assert many_v[0, 0] == 0.25
    with pytest.raises(CPMDCError, match="complete"):
        complete(many_v, many_f, many_m, None, timestep=0.1, friction=0.0)
    assert many_v[0, 0] == 0.25


def test_force_aliased_with_positions_is_rejected() -> None:
    store = np.zeros(8, dtype=np.float64)
    store[0] = 1.0
    store[4] = 3.0
    saved = store.copy()
    forces = store[0:3].reshape(1, 3)
    positions = store[1:4].reshape(1, 3)
    velocities = store[5:8].reshape(1, 3)
    masses = np.array([1.0e-300], dtype=np.float64)
    assert forces.flags.c_contiguous and positions.flags.c_contiguous
    assert velocities.flags.c_contiguous
    assert np.shares_memory(forces, positions)
    assert not np.shares_memory(forces, velocities)
    assert not np.shares_memory(positions, velocities)
    with pytest.raises(ValueError, match="overlap"):
        advance(
            positions,
            velocities,
            forces,
            masses,
            None,
            None,
            **_quiet(timestep=1.0),
        )
    assert np.array_equal(store, saved)
    assert masses[0] == 1.0e-300


def test_force_aliased_with_velocities_is_rejected() -> None:
    store = np.array([2.0, 0.0, 0.0, 0.0], dtype=np.float64)
    saved = store.copy()
    forces = store[0:3].reshape(1, 3)
    velocities = store[1:4].reshape(1, 3)
    positions = np.array([[0.25, 0.25, 0.25]], dtype=np.float64)
    positions_saved = positions.copy()
    masses = np.ones(1, dtype=np.float64)
    with pytest.raises(ValueError, match="overlap"):
        advance(positions, velocities, forces, masses, None, None, **_quiet(timestep=1.0))
    assert np.array_equal(store, saved)
    assert np.array_equal(positions, positions_saved)


def test_complete_rejects_force_overlapping_velocities() -> None:
    store = np.array([1.0, 0.0, 0.0, 0.0], dtype=np.float64)
    saved = store.copy()
    forces = store[0:3].reshape(1, 3)
    velocities = store[1:4].reshape(1, 3)
    masses = np.array([1.0e-300], dtype=np.float64)
    with pytest.raises(ValueError, match="overlap"):
        complete(velocities, forces, masses, None, timestep=1.0, friction=0.0)
    assert np.array_equal(store, saved)
    assert masses[0] == 1.0e-300


def test_complete_rejects_force_overlapping_noise() -> None:
    store = np.array([2.0, 0.3, 0.3, 0.3], dtype=np.float64)
    saved = store.copy()
    forces = store[0:3].reshape(1, 3)
    rnd = store[1:4].reshape(1, 3)
    velocities = np.array([[1.0, 0.0, 0.0]], dtype=np.float64)
    velocities_saved = velocities.copy()
    masses = np.ones(1, dtype=np.float64)
    with pytest.raises(ValueError, match="overlap"):
        complete(velocities, forces, masses, rnd, timestep=0.5, friction=0.2)
    assert np.array_equal(store, saved)
    assert np.array_equal(velocities, velocities_saved)


def test_complete_rejects_velocity_overlapping_noise() -> None:
    velocities = np.array([[1.0, 0.0, 0.0]], dtype=np.float64)
    saved = velocities.copy()
    forces = np.zeros((1, 3), dtype=np.float64)
    forces_saved = forces.copy()
    masses = np.ones(1, dtype=np.float64)
    with pytest.raises(ValueError, match="overlap"):
        complete(velocities, forces, masses, velocities, timestep=0.5, friction=0.2)
    assert np.array_equal(velocities, saved)
    assert np.array_equal(forces, forces_saved)


def _pointer(values: np.ndarray | None):
    if values is None:
        return None
    return values.ctypes.data_as(ctypes.POINTER(ctypes.c_double))


def _c_complete(
    n: int,
    dt: float,
    friction: float,
    mass: np.ndarray,
    force: np.ndarray,
    v: np.ndarray,
    rnd: np.ndarray | None,
) -> int:
    return int(
        _library().cpmdc_langevin_complete(
            n,
            dt,
            friction,
            _pointer(mass),
            _pointer(force),
            _pointer(v),
            _pointer(rnd),
        )
    )


def _c_advance(
    n: int,
    dt: float,
    kT: float,
    friction: float,
    mass: np.ndarray,
    force: np.ndarray,
    x: np.ndarray,
    v: np.ndarray,
    xi: np.ndarray | None,
    eta: np.ndarray | None,
    rnd: np.ndarray,
) -> int:
    return int(
        _library().cpmdc_langevin_advance(
            n,
            dt,
            kT,
            friction,
            _pointer(mass),
            _pointer(force),
            _pointer(x),
            _pointer(v),
            _pointer(xi),
            _pointer(eta),
            _pointer(rnd),
        )
    )


def test_advance_rejects_positions_overlapping_noise() -> None:
    mass = np.array([1.0], dtype=np.float64)
    force = np.zeros(3, dtype=np.float64)
    shared = np.array([1.0, 0.0, 0.0], dtype=np.float64)
    saved = shared.copy()
    velocity = np.array([0.5, 0.0, 0.0], dtype=np.float64)
    velocity_saved = velocity.copy()
    rc = _c_advance(1, 0.5, 0.0, 0.0, mass, force, shared, velocity, None, None, shared)
    assert rc == -1
    assert np.array_equal(shared, saved)
    assert np.array_equal(velocity, velocity_saved)


def test_advance_rejects_velocities_overlapping_noise() -> None:
    mass = np.array([1.0], dtype=np.float64)
    force = np.zeros(3, dtype=np.float64)
    shared = np.array([0.5, 0.0, 0.0], dtype=np.float64)
    saved = shared.copy()
    positions = np.array([1.0, 0.0, 0.0], dtype=np.float64)
    positions_saved = positions.copy()
    rc = _c_advance(1, 0.5, 0.0, 0.0, mass, force, positions, shared, None, None, shared)
    assert rc == -1
    assert np.array_equal(shared, saved)
    assert np.array_equal(positions, positions_saved)


def test_advance_rejects_masses_overlapping_positions() -> None:
    store = np.array([2.0, 0.25, 0.25, 0.5, 0.0, 0.0], dtype=np.float64)
    saved = store.copy()
    positions = store[0:3].reshape(1, 3)
    velocities = store[3:6].reshape(1, 3)
    masses = store[0:1]
    forces = np.zeros((1, 3), dtype=np.float64)
    assert np.shares_memory(masses, positions)
    assert not np.shares_memory(positions, velocities)
    with pytest.raises(ValueError, match="masses and positions must not overlap"):
        advance(positions, velocities, forces, masses, None, None, **_quiet())
    assert np.array_equal(store, saved)


def test_advance_rejects_masses_overlapping_velocities() -> None:
    store = np.array([1.0, 0.0, 0.0, 2.0, 0.0, 0.0], dtype=np.float64)
    saved = store.copy()
    positions = store[0:3].reshape(1, 3)
    velocities = store[3:6].reshape(1, 3)
    masses = store[3:4]
    forces = np.zeros((1, 3), dtype=np.float64)
    assert np.shares_memory(masses, velocities)
    with pytest.raises(ValueError, match="masses and velocities must not overlap"):
        advance(positions, velocities, forces, masses, None, None, **_quiet())
    assert np.array_equal(store, saved)


def test_advance_rejects_masses_overlapping_noise() -> None:
    mass = np.array([2.0, 4.0, 4.0], dtype=np.float64)
    saved = mass.copy()
    positions = np.array([1.0, 0.0, 0.0], dtype=np.float64)
    velocity = np.array([0.5, 0.0, 0.0], dtype=np.float64)
    force = np.zeros(3, dtype=np.float64)
    rc = _c_advance(1, 0.5, 0.0, 0.0, mass, force, positions, velocity, None, None, mass)
    assert rc == -1
    assert np.array_equal(mass, saved)
    assert positions[0] == 1.0
    assert velocity[0] == 0.5


def test_advance_rejects_xi_overlapping_positions() -> None:
    positions = np.array([[0.2, 0.1, 0.1]], dtype=np.float64)
    saved = positions.copy()
    velocities = np.array([[0.5, 0.0, 0.0]], dtype=np.float64)
    forces = np.zeros((1, 3), dtype=np.float64)
    masses = np.ones(1, dtype=np.float64)
    eta = np.array([[0.4, 0.1, 0.1]], dtype=np.float64)
    with pytest.raises(ValueError, match="xi and positions must not overlap"):
        advance(
            positions,
            velocities,
            forces,
            masses,
            positions,
            eta,
            timestep=0.1,
            temperature_K=1.0,
            friction=0.2,
            kB=1.0,
        )
    assert np.array_equal(positions, saved)
    assert velocities[0, 0] == 0.5


def test_advance_rejects_xi_overlapping_velocities() -> None:
    positions = np.array([[0.2, 0.1, 0.1]], dtype=np.float64)
    velocities = np.array([[0.5, 0.0, 0.0]], dtype=np.float64)
    saved = velocities.copy()
    forces = np.zeros((1, 3), dtype=np.float64)
    masses = np.ones(1, dtype=np.float64)
    eta = np.array([[0.4, 0.1, 0.1]], dtype=np.float64)
    with pytest.raises(ValueError, match="xi and velocities must not overlap"):
        advance(
            positions,
            velocities,
            forces,
            masses,
            velocities,
            eta,
            timestep=0.1,
            temperature_K=1.0,
            friction=0.2,
            kB=1.0,
        )
    assert np.array_equal(velocities, saved)
    assert positions[0, 0] == 0.2


def test_advance_rejects_xi_overlapping_noise() -> None:
    mass = np.array([1.0], dtype=np.float64)
    force = np.zeros(3, dtype=np.float64)
    positions = np.array([0.2, 0.1, 0.1], dtype=np.float64)
    velocity = np.array([0.5, 0.0, 0.0], dtype=np.float64)
    shared = np.array([0.3, 0.0, 0.0], dtype=np.float64)
    saved = shared.copy()
    eta = np.array([0.4, 0.1, 0.1], dtype=np.float64)
    rc = _c_advance(1, 0.1, 1.0, 0.2, mass, force, positions, velocity, shared, eta, shared)
    assert rc == -1
    assert np.array_equal(shared, saved)
    assert positions[0] == 0.2
    assert velocity[0] == 0.5


def test_advance_rejects_eta_overlapping_positions() -> None:
    positions = np.array([[0.2, 0.1, 0.1]], dtype=np.float64)
    saved = positions.copy()
    velocities = np.array([[0.5, 0.0, 0.0]], dtype=np.float64)
    forces = np.zeros((1, 3), dtype=np.float64)
    masses = np.ones(1, dtype=np.float64)
    xi = np.array([[0.4, 0.1, 0.1]], dtype=np.float64)
    with pytest.raises(ValueError, match="eta and positions must not overlap"):
        advance(
            positions,
            velocities,
            forces,
            masses,
            xi,
            positions,
            timestep=0.1,
            temperature_K=1.0,
            friction=0.2,
            kB=1.0,
        )
    assert np.array_equal(positions, saved)
    assert velocities[0, 0] == 0.5


def test_advance_rejects_eta_overlapping_velocities() -> None:
    positions = np.array([[0.2, 0.1, 0.1]], dtype=np.float64)
    velocities = np.array([[0.5, 0.0, 0.0]], dtype=np.float64)
    saved = velocities.copy()
    forces = np.zeros((1, 3), dtype=np.float64)
    masses = np.ones(1, dtype=np.float64)
    xi = np.array([[0.4, 0.1, 0.1]], dtype=np.float64)
    with pytest.raises(ValueError, match="eta and velocities must not overlap"):
        advance(
            positions,
            velocities,
            forces,
            masses,
            xi,
            velocities,
            timestep=0.1,
            temperature_K=1.0,
            friction=0.2,
            kB=1.0,
        )
    assert np.array_equal(velocities, saved)
    assert positions[0, 0] == 0.2


def test_advance_rejects_eta_overlapping_noise() -> None:
    mass = np.array([1.0], dtype=np.float64)
    force = np.zeros(3, dtype=np.float64)
    positions = np.array([0.2, 0.1, 0.1], dtype=np.float64)
    velocity = np.array([0.5, 0.0, 0.0], dtype=np.float64)
    shared = np.array([0.4, 0.1, 0.1], dtype=np.float64)
    saved = shared.copy()
    xi = np.array([0.3, 0.0, 0.0], dtype=np.float64)
    rc = _c_advance(1, 0.1, 1.0, 0.2, mass, force, positions, velocity, xi, shared, shared)
    assert rc == -1
    assert np.array_equal(shared, saved)
    assert positions[0] == 0.2
    assert velocity[0] == 0.5


def test_complete_rejects_masses_overlapping_velocities() -> None:
    store = np.array([0.5, 0.0, 0.0], dtype=np.float64)
    saved = store.copy()
    velocities = store.reshape(1, 3)
    masses = store[0:1]
    forces = np.zeros((1, 3), dtype=np.float64)
    assert np.shares_memory(masses, velocities)
    with pytest.raises(ValueError, match="masses and velocities must not overlap"):
        complete(velocities, forces, masses, None, timestep=0.5, friction=0.0)
    assert np.array_equal(store, saved)


def test_complete_rejects_velocity_overlapping_noise_at_zero_friction() -> None:
    velocities = np.array([[0.5, 0.0, 0.0]], dtype=np.float64)
    saved = velocities.copy()
    forces = np.array([[4.0, 0.0, 0.0]], dtype=np.float64)
    forces_saved = forces.copy()
    masses = np.array([1.0], dtype=np.float64)
    rc = _c_complete(1, 0.5, 0.0, masses, forces.reshape(3), velocities.reshape(3), velocities.reshape(3))
    assert rc == -1
    assert np.array_equal(velocities, saved)
    with pytest.raises(ValueError, match="velocities and rnd_vel must not overlap"):
        complete(velocities, forces, masses, velocities, timestep=0.5, friction=0.0)
    assert np.array_equal(velocities, saved)
    assert np.array_equal(forces, forces_saved)


def test_complete_rejects_force_overlapping_noise_at_zero_friction() -> None:
    store = np.array([4.0, 0.0, 0.0, 0.0], dtype=np.float64)
    saved = store.copy()
    forces = store[0:3].reshape(1, 3)
    rnd = store[1:4].reshape(1, 3)
    velocities = np.array([[0.5, 0.0, 0.0]], dtype=np.float64)
    velocities_saved = velocities.copy()
    masses = np.array([1.0], dtype=np.float64)
    assert np.shares_memory(forces, rnd)
    rc = _c_complete(1, 0.5, 0.0, masses, forces.reshape(3), velocities.reshape(3), rnd.reshape(3))
    assert rc == -1
    assert np.array_equal(velocities, velocities_saved)
    assert np.array_equal(store, saved)
    with pytest.raises(ValueError, match="forces and rnd_vel must not overlap"):
        complete(velocities, forces, masses, rnd, timestep=0.5, friction=0.0)
    assert np.array_equal(velocities, velocities_saved)
    assert np.array_equal(store, saved)


def test_complete_rejects_list_noise_at_zero_friction() -> None:
    velocities = np.array([[0.5, 0.0, 0.0]], dtype=np.float64)
    saved = velocities.copy()
    forces = np.array([[4.0, 0.0, 0.0]], dtype=np.float64)
    masses = np.array([1.0], dtype=np.float64)
    with pytest.raises(TypeError, match="rnd_vel must be a float64 ndarray"):
        complete(velocities, forces, masses, [0.0, 0.0, 0.0], timestep=0.5, friction=0.0)  # type: ignore[arg-type]
    assert np.array_equal(velocities, saved)
    assert forces[0, 0] == 4.0


def test_complete_rejects_nan_noise_at_zero_friction() -> None:
    velocities = np.array([[0.5, 0.0, 0.0]], dtype=np.float64)
    saved = velocities.copy()
    forces = np.array([[4.0, 0.0, 0.0]], dtype=np.float64)
    masses = np.array([1.0], dtype=np.float64)
    rnd = np.array([[math.nan, 0.0, 0.0]], dtype=np.float64)
    with pytest.raises(ValueError, match="rnd_vel must be finite"):
        complete(velocities, forces, masses, rnd, timestep=0.5, friction=0.0)
    assert np.array_equal(velocities, saved)
    assert forces[0, 0] == 4.0


def test_complete_ignores_finite_noise_values_at_zero_friction() -> None:
    velocities = np.array([[0.5, 0.0, 0.0]], dtype=np.float64)
    forces = np.array([[4.0, 0.0, 0.0]], dtype=np.float64)
    masses = np.array([1.0], dtype=np.float64)
    rnd = np.array([[100.0, 0.0, 0.0]], dtype=np.float64)
    rnd_saved = rnd.copy()
    complete(velocities, forces, masses, rnd, timestep=0.5, friction=0.0)
    assert velocities[0, 0] == 1.5
    assert np.array_equal(rnd, rnd_saved)
