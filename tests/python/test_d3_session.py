"""The default session energy is unchanged when the dispersion library exists."""

from __future__ import annotations

from conftest import WATER

from cpmdc import Session


def test_default_water_energy_matches_base(params):
    with Session(params.read_bytes()) as session:
        done = session.energy_forces(WATER, [8, 1, 1])
    assert abs(done.energy_h - 0.0021689563713000546) <= 1e-9
