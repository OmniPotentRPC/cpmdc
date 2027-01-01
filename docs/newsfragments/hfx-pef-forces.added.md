Support exact exchange (HFX) and hybrid DFT nuclear forces on the live OpenCPMD
PEF path: render `HARTREE-FOCK`, `HFX-SCREENING` subkeywords, and `hfxWfcCutoff`
`HFX SCREENING RADIUS` cleanly while auto-selecting `POISSON SOLVER TUCKERMAN`
for isolated hybrid, Hartree-Fock, `XC_DRIVER`, and `HFX_SCALE` decks (leaving
`HSE06` on Hockney); leave stress invalid and trigger cold `scgx` rebuild on
periodic cell moves when exact exchange is active; refuse screened HFX with
diagonalization and HFX with ultrasoft pseudopotentials before SCF; and extend
`tools/opencpmd_embed_teardown.patch` and `tools/rebuild_opencpmd_embed.sh` to
reset `cp_xc_utils`, `scex_utils`, `wannier_center_utils`, `lxc_utils`, and
`embed_scf_calls` across warm calls and teardowns without leaking Wannier files.
