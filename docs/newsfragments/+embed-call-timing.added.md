`CPMDC_SCF_STEPS=1` now writes
`cpmdc_call_timing setup=S initrun=I scf=C export=E` to the error stream after
each OpenCPMD evaluation, giving wall-clock seconds for cold setup (or an
in-place cell update, zero on a warm call at the same cell), OpenCPMD `initrun`,
the remaining `wfopts` SCF phase, and post-`wfopts` force and property export.
`tests/test_embed_call_timing.py` guards the timing path.
`tests/python/test_cold_start.py` verifies the split on a two-call live run.
