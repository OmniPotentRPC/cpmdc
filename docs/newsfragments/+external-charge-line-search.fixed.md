A cold SCF next to external charges converges like the SCF of the bare molecule.
The PCG line search compared total energies that lack the energy of the charges, and could stall above `CONVERGENCE ORBITALS`.
`tools/opencpmd_external_charges.patch` changes `pcgrad_driver` for this, so the OpenCPMD tree has to be rebuilt.
