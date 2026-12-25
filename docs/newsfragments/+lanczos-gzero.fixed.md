`FREE ENERGY FUNCTIONAL` and `LANCZOS DIAGONALIZATION` work with a long Krylov
subspace in `LANCZOS PARAMETERS`.
From a subspace of about 10 on, the energy could become NaN, and the call could
fail or end the process with a segmentation fault.
The new OpenCPMD patch `tools/opencpmd_lanczos_gzero.patch` corrects that, so
rebuild the OpenCPMD archive.
