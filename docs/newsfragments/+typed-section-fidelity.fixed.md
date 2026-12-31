Typed section renderers in `src/cpmdc_params.c` now emit OpenCPMD 062582b reader
syntax across `&VDW`, `&DFT`, `&CPMD`, `&ATOMS`, `&PIMD`, `&TDDFT`, `&PATH`,
`&RESP`, `&EXTE`, and `&VECTORS`, eliminating all remaining expected failures in
`cpmd-inscan-token-fidelity`:

- `&VDW`: `vdwParams` renders `EMPIRICAL CORRECTION` blocks closed by
  `END EMPIRICAL CORRECTION` with `ALL DFT-D2` or `ALL DFT-D3` plus
  `DFT-D3 FUNCTIONAL VERSION=3|4` and `S6GRIMME` (rejecting unmappable `s6`
  values outside OpenCPMD's `set_s6` table), nests `VDW-CUTOFF` and `VDW-CELL`
  inside the empirical block, and auto-enables `VDW CORRECTION` in `&CPMD` when
  no other dispersion mode is set.
- `&DFT`: `hfx` emits `HARTREE-FOCK`, numeric `hfxScreening` and `hfxWfcCutoff`
  emit the required `RADIUS` qualifier before the numeric line, and
  `hfxDistribution` normalizes `BLOCK-CYCLIC` to `BLOCK_CYCLIC`.
- `&CPMD`: `rattle` without `rattleParameters` supplies OpenCPMD's default
  `30 1.0e-6` payload; wire-compatibility field `shake` is no longer emitted and
  `catalog.cpmd.SHAKE` is removed from the keyword catalog.
- `&ATOMS`: `CONSTRAINTS` emits `FIX ATOM` with leading atom count and wraps
  geometric constraints under `FIX STRUCTURE` with constraint count;
  `VELOCITIES` writes the count and atom indices on one header line before
  velocity rows; `DUMMY ATOMS` writes the atom count on `TYPE2`/`TYPE3`/`TYPE4`
  lines; and `GENERATE COORDINATES` writes per-species counts.
  `src/cpmdc_atoms_extras.c` preserves leading count tokens when remapping
  `FIX ATOM` and `DUMMY ATOMS` atom indices during geometry rebuild, and
  `deck_has_real_atoms` in `src/cpmd_embed_c_api.F90` inspects species blocks
  with positive atom counts so directive lines with three or more numbers do
  not bypass geometry merge.
- `&PIMD` and `&TDDFT`: `NORMAL MODES` and `STAGING` emit the required `1.0`
  scale factor line, and `STATES` emits `STATES SINGLET`.
- Wire-compatibility-only fields whose keywords OpenCPMD 062582b does not read
  in the owning section (`vdwParams.radius`, `pathParams.nebSpring`,
  `respParams.{restraintStrength,hyperbolic,tightness}`,
  `exteParams.externalField`, `vectorsParams.{newOrtho,overlap}`, `cpmd.shake`)
  remain on the Cap'n Proto schema and are not written.
