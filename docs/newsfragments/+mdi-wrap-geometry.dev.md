The MDI wrap path evaluates the water geometry instead of a separated triple.
That triple left the DIIS gradient at 1.262e-3 after 40 steps, above
`CONVERGENCE ORBITALS` 1e-5.
The engines run before the direct calls, so each comparison starts from the
orbitals of one converged pass and stays equal to the bit.
At least one lattice image has to change the bits of a direct call.
