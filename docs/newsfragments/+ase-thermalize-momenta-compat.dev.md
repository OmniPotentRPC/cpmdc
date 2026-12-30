Use
`constant_cutoff_npt.thermalize_momenta` in `tests/python/test_constant_cutoff_npt_integrators.py` instead of importing `ase.md.velocitydistribution.thermalize_momenta`
directly.
This keeps pytest collection working on ASE releases before 3.29, and adds a
regression test for the `MaxwellBoltzmannDistribution` fallback.
