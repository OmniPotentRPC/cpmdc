Guard OpenCPMD `zhrwf`, `rv30`, and `rdkpoints` in the new patch
`tools/opencpmd_restart_stopgm.patch` so a missing, empty, or corrupt `RESTART`
file under `RESTART WAVEFUNCTION` or `RESTART KPOINTS` returns a `CPMDCError`
instead of falling through a returning `stopgm` into an unguarded `READ(nr)`
that creates `fort.1` and aborts the host process with Fortran runtime EOF.
Agree the stop code across calculator ranks after `wfopts` so non-parent ranks
do not enter the PCG continuation after an I/O-rank stop.
