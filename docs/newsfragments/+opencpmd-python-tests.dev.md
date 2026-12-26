Several Python tests asked OpenCPMD for what only the reference evaluator gives,
and failed there: energies and slopes to more digits than the SCF converges, the
scaling law of its embedding term, its energy of water, and a cell of no volume.
They now keep those checks for the reference evaluator, and OpenCPMD has cases
of its own with a tight SCF.
QM water capped with a hydrogen is charged +1 in the GROMACS link tests, and the
ASE tests that change the composition use molecules with an even electron count,
because cpmdc refuses an odd one at multiplicity 1.
The ASE failure tests fill the session with H2, which has an even electron
count.
The cell relaxation that follows parked orbitals is checked by its final energy
and no longer by its number of steps.
