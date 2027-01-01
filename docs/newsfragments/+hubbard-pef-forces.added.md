Added DFT+U (Hubbard) nuclear force support on the embedded PEF path.

- Added `tools/opencpmd_embed_hubbard.patch` fixing closed-shell Hubbard nuclear
  forces in `domdr`, indexing `HUBBE` directly via `hubbu%uatm`, auto-resolving
  shell `0` by angular momentum in `dftuinit`, guarding `OCCMAT` writes with
  `embed_write_files`, broadcasting projector read errors across MPI ranks, and
  resetting `hubbu` and `LOADUPROJ` state on embed teardown.
- Expanded structured `dft.hubbardU` per-species entries across every matching
  atom in `&ATOMS` species order during both geometry-aware rendering
  (`cpmdc_params_render_deck_with_geometry`) and cold-deck assembly
  (`cpmdc_hubbard_expand`), rejecting invalid elements, angular momenta outside
  `0..3`, non-finite U values, and expansions above `MAXUATM` (150).
- Added unit tests and live OpenCPMD finite-difference force checks covering
  closed-shell H2O, open-shell LSD OH and FeO, species reordering, warm-start
  and teardown reset, `OCCMAT` leak prevention, and clean error recovery.
