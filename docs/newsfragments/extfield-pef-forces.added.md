Support external homogeneous electric field forces (`&SYSTEM EXTERNAL FIELD`) on
the live OpenCPMD PEF path: validate finite 3-component `system.externalField`
vectors, export `CPMDCEnergyComponents.eefield` when active while keeping the
field-off export path unchanged, refuse unsupported k-point, diagonalization,
and non-orthogonal orbital combinations before SCF, and add
`tools/opencpmd_embed_extfield.patch` to reset `efield_utils` work maps across
teardowns, update lattice-frame fields on in-place cell moves, fix `setdip` for
`CELL VECTORS` under stress export, and route `PCG MINIMIZE` line search through
forces for `cntl%tfield` and `cntl%texpot`.
