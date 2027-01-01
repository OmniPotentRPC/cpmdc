Support harmonic geometric restraints (`RESTRAINTS`: `DIST`, `STRETCH`, `BEND`,
`TORSION`, `OUTP`, `DIFFER`, `DISAXIS`, `RESPOS`, `COORD`, `COORSP`, `COOR_RF`,
`BNSWT`, `TOT_COOR`) and fixed nuclear coordinates (`FIX ATOM`,
`FIX COORDINATES`, `FIX ELEMENT`, `FIX SEQUENCE`, `FIX ELEMENT SEQUENCE`,
`FIX PPTYPE SEQUENCE`, `FIX ALL`, `FIX COM`) on the embedded OpenCPMD PEF path
via `opencpmd_embed_restraints.patch`, `coninp`-faithful `CONSTRAINTS`
atom-index remapping, `erestr` total-energy folding and `CPMDCEnergyComponents`
export, `taucl(fion)` masking across ODIIS/PCG/k-point/`cntl%tdiag` paths,
cluster recentering and periodic stress guards, and clean teardown resets.
