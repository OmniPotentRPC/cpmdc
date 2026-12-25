A deck with `FREE ENERGY FUNCTIONAL`, Fermi `smearing`,
`LANCZOS DIAGONALIZATION`, or `DAVIDSON DIAGONALIZATION` returns an energy.
Before, the first call of a process replaced its diagonalization with
`PCG MINIMIZE`, which gave eigenvalues of NaN and a failed call.
On a system of hydrogen alone the process ended with `SIGFPE`; the new OpenCPMD
patch `tools/opencpmd_free_energy.patch` corrects that, so rebuild the OpenCPMD
archive.
A hydrogen atom, which has a spin channel without electrons, stopped with
`BISECTION DID NOT CONVERGE`; the same patch corrects that too.
It also corrects `FIXRHO UPWFN`, which could return a wrong energy without an
error: 0.640 hartree for H2 in place of -1.153.
