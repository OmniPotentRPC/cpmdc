A process can set up a second cell with k points.
`bzdefi` returned after its first call, so the second setup reduced its mesh
with undefined Brillouin zone planes and stopped in `BZRDUC`.
`tools/opencpmd_bzdefi_planes.patch` is new, so the OpenCPMD tree has to be
rebuilt.
