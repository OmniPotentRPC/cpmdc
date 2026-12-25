A deck with `FREE ENERGY FUNCTIONAL` or Fermi `smearing` returns an energy.
Before, the first call of a process replaced its diagonalization with `PCG MINIMIZE`, which gave eigenvalues of NaN and a failed call.
On a system of hydrogen alone the process ended with `SIGFPE`; the new OpenCPMD patch `tools/opencpmd_free_energy.patch` corrects that, so rebuild the OpenCPMD archive.
The same patch corrects the eigenvalues of `FIXRHO UPWFN`.
