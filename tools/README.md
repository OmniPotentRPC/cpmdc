# OpenCPMD patches required for live `libcpmdc` embed

Build OpenCPMD’s `libcpmd.a` as usual, then apply these patches to the same
source tree before recompiling the affected objects into `libcpmd.a` and linking
`libcpmdc`.

| Patch | Purpose |
| --- | --- |
| `opencpmd_embed_rinitwf.patch` | Publish `embed_have_orbitals`. When that flag is true, `rinitwf` returns after `phfac` and, when `corel%tinlc`, `copot`. The atomic, random, and primitive guesses do not run. `cpmd.x` never sets the flag. Apply this before the rwfopt patch |
| `opencpmd_embed_geometry.patch` | Add `embed_ctrl` and `embed_write_files` (default `.TRUE.`). `embed_set_write_files(.FALSE.)` skips the `geofile` `GEOMETRY` write in `initrun` as well as the `zhwwf` and `geofile` writes in `rwfopt`. `wrgeof` still prints coordinates. Apply this before the rwfopt patch |
| `opencpmd_embed_rwfopt.patch` | Publish `embed_set_warm_orbitals`, `embed_set_need_forces`, `embed_reset_warm_orbitals`, and `embed_set_write_files`. Leave `fion` allocated only when `embed_need_forces` is true. An unconverged call leaves `fion` zero. Save `c0` when `embed_warm_orbitals` is true and the SCF converged. Copy that `c0` in before `initrun` and again after it. An unconverged pass keeps a partial copy only while no converged copy exists, and only the PCG continuation restores it. With k points that continuation has no line search, and the density of its first iteration is built from the partial copy. `embed_set_warm_orbitals(.FALSE.)` frees the saved copy. A shape mismatch on restore calls `stopgm`. `embed_select_orbital_slot` parks and restores `c0` per caller key, and every copy carries the geometry it converged at: `embed_choose_warm_start` starts the SCF from the nearest stored copy within a caller's root-mean-square limit and drops the store beyond it, so `rinitwf` builds the guess. `embed_copy_orbital_slot` duplicates one key's converged `c0` and geometry into another key and leaves a store owned by a different key in place. A stale donor is refused, including a parked copy and a copy onto the same key. `CPMDC_ORBITAL_SLOT_LIMIT`, when set to a positive integer, is the most parked copies with this patch alone; `opencpmd_embed_extrapolate.patch` adds every populated extrapolation-history entry to that count. A new park past that limit fails and leaves the copies already stored unchanged |
| `opencpmd_converged_state.patch` | Keep the converged `c0` synchronized with the energy and forces computed by `forcedr`. DIIS/PCG/steepest-descent updates run only while the pre-update gradient is unconverged. Steepest descent with `iproj <= 1` raises `gemax` before that check |
| `opencpmd_kpoints_inputfile.patch` | Name the deck CPMD read (`cnts%inputfile`) in the k-point report instead of `argv[1]`, which in an embedding host is the host's own argument and stops CPMD with `STOP 12345` when it is missing or longer than 80 characters |
| `opencpmd_stopgm_return.patch` | Publish `cpmd_stopgm_hook`. While an embed call is armed, cpmdc installs a catch that records the stop code and returns 1, so `stopgm` returns instead of calling `my_stopall`. The wavefunction and forces of that call are undefined, the next call sets CPMD up again, and a stop that has returned to the setup list is agreed before the next collective, while a rank already waiting in a different collective is not reached by that agreement. A null hook leaves `cpmd.x` calling `my_stopall` |
| `opencpmd_tistopgm.patch` | `tistopgm` prints the call stack only when `trace_depth` lies inside `trace_names`. Before `tistart` the depth is `HUGE(0)`, and the unguarded walk faults instead of writing `LocalError` |
| `opencpmd_c_mem_addrs.patch` | `cGetMemAddrs` returns the pointer as `size_t`. `cuda_get_address` stores that integer. GCC 14 rejects the stock return of a `size_t` pointer |
| `opencpmd_embed_teardown.patch` | Add `embed_teardown_state` (module `embed_teardown`) and the counter `embed_teardowns` in `embed_ctrl`. The routine frees the saved orbitals, the communicators of `set_cp_grp`, and every `ALLOCATABLE` module variable and component a `USE` reaches, outside the timer, stop and CUDA device modules, then moves the counter. 39 routines that keep first-call state behind a `SAVE` flag (`phfac`, `setbasis`, `hf_init`, `addfftnset`, `stress`, the density mixers, the symmetry setup, `localize2`, ...) free their `SAVE` arrays and run as a first call again when the counter moved, so one process can set CPMD up again for another basis or after a `stopgm`. `tistart` keeps its state. Apply this after the patches above |
| `opencpmd_embed_extrapolate.patch` | Keep the `EXTRAPOLATE WFN` request that `control_test` turns off outside Born-Oppenheimer molecular dynamics (BO-MD) in `embed_extrap_wfn` of `embed_ctrl`. Park each key's extrapolation ring with its `c0`, and count populated ring entries against `CPMDC_ORBITAL_SLOT_LIMIT` |
| `opencpmd_embed_dipole.patch` | Recompute `dipomod%moment%dmom` from the converged wavefunction when the embed requests a snapshot and a periodic Gamma-point deck sets `DIPOLE DYNAMICS` or `PROP / DIPOLE MOMENT BERRY`. Publish the value and its per-evaluation validity; `cpmd.x` does not request the snapshot. The embed calls the new entry point `ddipo_embed`; `ddipo` keeps its argument list, so only `ddipo_utils` and `wfopts_utils` need recompiling. The Berry-phase dipole is defined only for a neutral cell and only modulo the lattice quantum |
| `opencpmd_embed_charges.patch` | After a converged Gamma-point SCF, build the density and call `atomc` for Hirshfeld charges (`q = Z_v - n`), then restore the charge integrals and the kinetic energy that build rewrites. Publish the charges and their per-evaluation validity. K points, broken symmetry, and a species without a weight function leave them invalid. `cpmd.x` does not request the snapshot. Apply this after the dipole patch. Rebuild `atomc_utils` and `wfopts_utils` |
| `opencpmd_omp_info.patch` | The I/O node supplies the report array size to every calculator rank. Unequal numbers of ranks on different nodes otherwise produce mismatched `MPI_Allreduce` counts. OpenMP place lists also use the reporting rank's broadcast size |
| `opencpmd_constant_cutoff_precon.patch` | Add the `CONSTANT CUTOFF` penalty `A [1 + erf((G^2 - E0) / sigma)]` to the kinetic diagonal of the ODIIS preconditioner in `hesele`, which `kin_energy` and `vpsi` already apply. Without it ODIIS stops at its step limit on a constant-cutoff deck and the PCG fallback is about six times slower. A deck without `CONSTANT CUTOFF` is unchanged. Optional; rebuild with `rebuild_opencpmd_constant_cutoff.sh` |
| `opencpmd_atomwf_kpts_ortho.patch` | Fix k-point atomic wavefunction initialization (`atomwf` and `gs_ortho_c`) when `nstate > atwp%nattot`. `gs_ortho_c` passed `2*np*n0` to `mp_sum` on a `COMPLEX(real_8)` array (`MPI_DOUBLE_COMPLEX`), reading and overwriting twice the overlap matrix size. `atomwf` also passed `zmatat(atwp%nattot, atwp%nattot)` instead of sizing the scratch array to `(nleft, MAX(atwp%nattot, nleft))` and passed a rank-1 slice `c0(:, atwp%nattot+1, ikind)` in the `tlsd2` spin-up call |
| `opencpmd_ovlap_lsd.patch` | `ovlap_c` overlaps both spins whenever the deck is spin-polarised. A caller that already passed one spin has only that many columns, and the beta index `nsup+1` writes past that block. The two-spin overlap runs only when `nstate` is `nsup+nsdown` |
| `opencpmd_bzdefi_planes.patch` | `bzdefi` returned after its first call in a process, although the planes it finds are local arrays of its caller. The second k-point setup of a process then reduced its mesh with undefined planes and stopped in `BZRDUC`. The planes are computed in every call |
| `opencpmd_external_charges.patch` | Add an optional density-force hook to `efld`/`eextern`. cpmdc installs it only while Gaussian external charges are active, so the converged density supplies equal-and-opposite MM forces; `cpmd.x` leaves the hook null. While an external potential acts, the PCG line search of `pcgrad_driver` uses the orbital forces from the first step: the total energy it otherwise compares does not contain the energy of the external potential |
| `opencpmd_free_energy.patch` | Free energy functional and fixed-density optimization. `calc_alm` sized two arrays by a division by the number of nonlocal projectors, which is 0 when every pseudopotential is local, so `FREE ENERGY FUNCTIONAL` on hydrogen ended with `SIGFPE`. `ev_ksener` gave `DSYEV` `2*N-1` words where it needs `3*N-1`, so `DSYEV` refused and the eigenvalues of a `FIXRHO UPWFN` deck stayed unset. `adjmu` allowed an error of 0 for the electron count of a spin channel without electrons, so its bisection never converged for a hydrogen atom. Apply this after the teardown patch |
| `opencpmd_lanczos_gzero.patch` | Lanczos diagonalization at the Gamma point. The imaginary part of the G=0 coefficient has to stay zero. `dotp` ignores it, so `krylov_ref` never saw it grow, by a factor of about 115 at each step on an OH cell. After about ten steps it swamped the Lanczos vectors, the energy became NaN, and the process ended with a segmentation fault. The patch clears it at each step |
| `opencpmd_embed_vdw.patch` | In-process empirical, Wannier, and DCACP van der Waals support. Adds `dcacp_reset` and resets `vdwcmod` / `dftd3` / `dcacp` module state on `embed_teardown_state` so later sessions never inherit stale dispersion flags (`tdftd3`, `vdwl`, `dcacp%active`). Keeps Grimme's `set_criteria` periodic image counts in `dftd3_pbc_dispersion` when `VDW-CELL` defaults to zero while honoring positive `VDW-CELL` caps, and converts `dftd3`'s intensive stress (`-dE/d eps / V`) to extensive virial (`devdw = -stress * parm%omega`) in `dftd3_driver` so `totstr` and `cpmdc` report full D3/D3(BJ) stress. Guards `wwannier` and `wc_trajectory` file writes behind `embed_write_files`, resets Wannier trajectory `SAVE` counters on teardown, broadcasts `vdwr%evdw` and `fion` across calculator ranks in `updrho`, and adds `vdwr%evdw` to `ener_com%etot` on `updrho` convergence |
| `opencpmd_response_isolated.patch` | Linear response for cells that are not periodic. The first-order Hartree potential and the Hartree terms of the Hessian use the Hockney kernel with `POISSON SOLVER HOCKNEY`, which stopped `do_perturbation`. `RAMAN` in a cell that is isolated in all three directions uses the position operator in real space instead of the Berry-phase operator |
| `opencpmd_embed_response.patch` | Add the module `embed_response`. `wfopts` calls it after a converged SCF, and it runs `do_perturbation` with `RAMAN` or `PHONON` when `embed_want_polarizability` or `embed_want_hessian` of `embed_ctrl` asks for it, leaves the tensor in `embed_ctrl`, and restores the energies, forces, and convergence state of the SCF. A deck whose response OpenCPMD does not have is named by `embed_response_refusal` before the SCF. The response routines with first-call state start again when `embed_responses` moves. `cpmd.x` never sets a request. Apply this last |
| PEF stress (no extra OpenCPMD patch) | Embed sets `cntl%tpres` before `wfopts`; snapshots `paiu/omega` (Ha/Bohr^3) into the caller image and `PotentialResult.stress` |

When `embed_extrap_wfn` is set and a call starts from stored orbitals, `rwfopt`
passes them to `extrapwf`.
`extrapwf` adds them to a ring of the orbitals earlier calls converged.
From that ring, `extrapwf` returns the always stable predictor-corrector (ASPC)
or polynomial prediction.
`embed_extrapolation_used` returns how many sets that prediction combined.
A call that does not converge, a store beyond the distance limit, or a reset
empties the active key's ring.
`embed_copy_orbital_slot` from another key empties the destination key's ring.
A copy of a key onto itself returns before it changes the orbitals or the ring.
`embed_clear_orbital_key` empties the ring of the key it clears, and with `drop_history`
set it empties the ring even when no key was selected; cpmdc sets it when the
session that evaluated last is destroyed.
Switching keys parks and restores each key's own ring with its stored orbitals.
An unconverged pass does so even when a converged copy is already stored.
The rwfopt patch marks that donor stale, and the extrapolate patch breaks the
ring on that branch.
`cpmd.x` never sets `embed_warm_orbitals`, so it never takes this path.
Apply `opencpmd_embed_extrapolate.patch` after the teardown patch.

```bash
# from the OpenCPMD/CPMD tree used as -Dcpmd_root=
patch -p1 < /path/to/cpmdc/tools/opencpmd_embed_rinitwf.patch
patch -p1 < /path/to/cpmdc/tools/opencpmd_embed_geometry.patch
patch -p1 < /path/to/cpmdc/tools/opencpmd_embed_rwfopt.patch
patch -p1 < /path/to/cpmdc/tools/opencpmd_converged_state.patch
patch -p1 < /path/to/cpmdc/tools/opencpmd_kpoints_inputfile.patch
patch -p1 < /path/to/cpmdc/tools/opencpmd_stopgm_return.patch
patch -p1 < /path/to/cpmdc/tools/opencpmd_tistopgm.patch
patch -p1 < /path/to/cpmdc/tools/opencpmd_c_mem_addrs.patch
patch -p1 < /path/to/cpmdc/tools/opencpmd_embed_teardown.patch
patch -p1 < /path/to/cpmdc/tools/opencpmd_embed_extrapolate.patch
patch -p1 < /path/to/cpmdc/tools/opencpmd_embed_dipole.patch
patch -p1 < /path/to/cpmdc/tools/opencpmd_embed_charges.patch
patch -p1 < /path/to/cpmdc/tools/opencpmd_omp_info.patch
patch -p1 < /path/to/cpmdc/tools/opencpmd_pcg_step.patch
patch -p1 < /path/to/cpmdc/tools/opencpmd_constant_cutoff_precon.patch
patch -p1 < /path/to/cpmdc/tools/opencpmd_atomwf_kpts_ortho.patch
patch -p1 < /path/to/cpmdc/tools/opencpmd_external_charges.patch
patch -p1 < /path/to/cpmdc/tools/opencpmd_ovlap_lsd.patch
patch -p1 < /path/to/cpmdc/tools/opencpmd_bzdefi_planes.patch
patch -p1 < /path/to/cpmdc/tools/opencpmd_free_energy.patch
patch -p1 < /path/to/cpmdc/tools/opencpmd_lanczos_gzero.patch
patch -p1 < /path/to/cpmdc/tools/opencpmd_embed_vdw.patch
patch -p1 < /path/to/cpmdc/tools/opencpmd_response_isolated.patch
patch -p1 < /path/to/cpmdc/tools/opencpmd_embed_response.patch
/path/to/cpmdc/tools/rebuild_opencpmd_embed.sh /path/to/cpmd-root
/path/to/cpmdc/tools/rebuild_opencpmd_omp_info.sh /path/to/cpmd-root
/path/to/cpmdc/tools/rebuild_opencpmd_pcg_step.sh /path/to/cpmd-root
/path/to/cpmdc/tools/rebuild_opencpmd_constant_cutoff.sh /path/to/cpmd-root
# rebuild libcpmdc against the updated archive
```

`rebuild_opencpmd_embed.sh` recompiles each patched member it owns, including
`gsortho_utils.mod.o` and `atomwf_utils.mod.o` from
`opencpmd_atomwf_kpts_ortho.patch`, `ovlap_utils.mod.o` from
`opencpmd_ovlap_lsd.patch`, `k290_2_utils.mod.o` from
`opencpmd_bzdefi_planes.patch`, and `dcacp_utils.mod.o`,
`wannier_center_utils.mod.o`, `updrho_utils.mod.o`, and `vdw_utils.mod.o` from
`opencpmd_embed_vdw.patch`, then replaces those members in `lib/libcpmd.a`.
`rebuild_opencpmd_omp_info.sh`, `rebuild_opencpmd_pcg_step.sh`, and
`rebuild_opencpmd_constant_cutoff.sh` replace `rggen_utils.mod.o`,
`pcgrad_driver.mod.o`, and `hesele_utils.mod.o`.

The OpenMP report regression compiles the actual patched reporting routine with
MPI interfaces that represent unequal node populations.
Run it inside an allocation with at least three MPI ranks:

```bash
/path/to/cpmdc/tools/check_opencpmd_omp_info.sh /path/to/OpenCPMD /path/to/build/omp-info
```

It exits zero for consistent collective sizes.
The unpatched routine exits nonzero and reports
`inconsistent native report counts`.
This checks reporting collectives; native energy and force calculations still
require their own tests.

`header` calls `timetag`.
OpenCPMD compiles `src/timetag.F90` to `obj/timetag.o` outside `libcpmd.a`, and
the embed link needs that object:

```bash
make -C /path/to/cpmd-root/obj -f /path/to/cpmd-root/Makefile timetag.o
```

The helper rebuilds the module objects with one Make job, then replaces those
members with `ar r`.
OpenCPMD build trees contain a directory named `lib`, and the generated Makefile
may set `AR` to the archiver with no operation letter, so `make lib` does not
refresh `lib/libcpmd.a`.
`FFLAGS` and `CFLAGS` in that Makefile need `-fPIC`: `libcpmdc` is a shared
library, and a non-PIC member fails the link with `R_X86_64_PC32` on x86_64.
`tools/LINUX-X86_64-GFORTRAN-MPI-PIC` and `tools/LINUX-AARCH64-GFORTRAN-MPI-PIC`
are the configurations the archive how-to copies into `configure/` before
`configure.sh`.
Each adds `-fPIC` and `-ffp-contract=off`, links `-lopenblas`, and adds
`-fallow-argument-mismatch` when `mpif90` accepts that flag.
`LINUX-X86_64-GFORTRAN-MPI-PIC` passes `-march=x86-64` on debug and release
`FFLAGS` and `CFLAGS`.
GCC 11 on RHEL 9 defaults to x86-64-v2, and GCC 14 on RHEL 10 defaults to
x86-64-v3 with AVX2 and FMA.
`LINUX-AARCH64-GFORTRAN-MPI-PIC` passes `-march=armv8-a` on those same flags.
`-ffp-contract=off` keeps results equal across those build targets.

Cold embed path also requires at runtime:

```bash
export CPMDC_PSEUDO_DIR=/path/to/pseudopotentials   # relative *PP basenames
# optional synonym used by OpenCPMD recpnew (trailing slash required):
export CPMD_PP_LIBRARY_PATH=$CPMDC_PSEUDO_DIR/
```

`libcpmdc` cold start calls
`cpmdc_prepare_pp_cwd` (chdir into the library) before OpenCPMD `ratom`/`recpnew`, then `cpmdc_restore_host_cwd`
after the first force.
That is required when the host process has `argc>1` (Catch2 filters, eOn CLI
args): stock OpenCPMD
`get_pplib` then treats `argv[2]` as the PP library path and ignores `CPMD_PP_LIBRARY_PATH`,
so relative `*PP` basenames only resolve via the CWD fallback after the chdir.

Without the patches, multi-force may still return energies but nuclear force
buffers can be all zeros, warm re-entry can lose its orbitals, and the saved
orbitals can describe a DIIS update made after the reported result.
