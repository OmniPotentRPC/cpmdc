Support constrained DFT (`CDFT`, `CDFT SPIN`, `CDFT ALL`, and `WGAUSS`) nuclear
forces on the PEF OpenCPMD embed path via `tools/opencpmd_cdft_forces.patch`,
caller-to-species remapping of `&SYSTEM` `DONOR` and `ACCEPTOR` atom indices,
honest `stress = None` reporting under periodic CDFT, pre-SCF refusals for
unsupported CDFT options, and teardown state resets.
