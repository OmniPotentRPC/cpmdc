Surface OpenCPMD `LocalError` procedure and message details in
`CPMDCResult.message` on `stopgm` across single-rank and multi-rank calculators,
leave `rwfopt` cleanly on a multi-rank `embed_restore_orbitals` shape mismatch
without deadlocking, and drop the warm orbital store without calling `stopgm`
when `embed_save_orbitals` cannot allocate storage.
