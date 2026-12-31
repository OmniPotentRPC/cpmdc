With k points an ODIIS pass that stops at `MAXITER` continues with `PCG` from
its own orbitals.
It continued with `PCG MINIMIZE`, for which OpenCPMD has no line search with k
points, and the call failed.
`cpmdc_session_last_wavefunction_optimiser` reports `PCG` for such a call.
`tools/opencpmd_embed_rwfopt.patch` changes for this, so the OpenCPMD tree has
to be rebuilt.
