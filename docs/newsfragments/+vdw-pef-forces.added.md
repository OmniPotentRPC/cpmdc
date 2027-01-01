- Support empirical (DFT-D2, DFT-D3, DFT-D3(BJ)), Wannier wavefunction
  (`VDW WANNIER`), and `DCACP` van der Waals nuclear forces and stress on the
  embedded OpenCPMD PEF path: align typed `&VDW` rendering with OpenCPMD
  `empvdwin` keywords, auto-enable `&CPMD VDW CORRECTION` / `VDW WANNIER` when
  `&VDW` requests them, refresh Wannier centers on warm-start evaluations, and
  add `tools/opencpmd_embed_vdw.patch` for teardown reset, Wannier file-write
  guards, and `updrho` MPI/energy consistency.
