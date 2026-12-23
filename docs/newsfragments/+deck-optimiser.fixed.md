The first call of a setup runs the optimiser of the deck, as every later call does.
Since 0.9.0 a call without stored orbitals ran `PCG MINIMIZE`, whichever optimiser the deck names.
That failed with k points, for which OpenCPMD has no line search, and it left a larger error in the forces than the default optimiser: 2.1e-3 against 0.9e-3 eV/A for water at `CONVERGENCE ORBITALS` 1e-5.
A deck that names both `PCG MINIMIZE` and `ODIIS` runs `PCG MINIMIZE` from the guess and `ODIIS` from stored orbitals.
