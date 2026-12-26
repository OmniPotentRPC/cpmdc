"""The default session energy is unchanged when the dispersion library exists."""

from __future__ import annotations

import pytest
from conftest import WATER

from cpmdc import Session


@pytest.mark.cpmd_backend("reference", reason="the number is the energy of the reference well")
def test_default_water_energy_matches_base(params, cpmd_backend):
    with Session(params.read_bytes()) as session:
        done = session.energy_forces(WATER, [8, 1, 1])
    assert abs(done.energy_h - 0.0021689563713000546) <= 1e-9


@pytest.mark.cpmd_backend("opencpmd", reason="the number is the BLYP energy of OpenCPMD")
def test_default_opencpmd_water_energy_matches_base(params, cpmd_backend):
    """The BLYP energy of the 50 Ry deck, to what its SCF converges."""
    with Session(params.read_bytes()) as session:
        done = session.energy_forces(WATER, [8, 1, 1])
    assert abs(done.energy_h - -17.05583379) <= 1e-6
