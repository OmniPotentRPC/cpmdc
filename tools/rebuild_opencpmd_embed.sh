#!/usr/bin/env bash
set -euo pipefail

cpmd_root=${1:?usage: rebuild_opencpmd_embed.sh CPMD_ROOT}
make_program=${MAKE:-make}

if [[ ! -f "$cpmd_root/Makefile" ]]; then
  printf 'missing OpenCPMD Makefile: %s\n' "$cpmd_root/Makefile" >&2
  exit 2
fi
if [[ ! -d "$cpmd_root/obj" || ! -d "$cpmd_root/lib" ]]; then
  printf 'incomplete OpenCPMD build tree: %s\n' "$cpmd_root" >&2
  exit 2
fi

# One object per OpenCPMD source file this script recompiles, in module
# dependency order. opencpmd_omp_info.patch and
# opencpmd_constant_cutoff_precon.patch are rebuilt by their own scripts.
# opencpmd_pcg_step.patch has one too, for a tree without the others.
#   error_handling.mod.o   opencpmd_stopgm_return.patch
#   efld.mod.o             opencpmd_external_charges.patch
#   eextern_utils.mod.o    opencpmd_external_charges.patch
#   embed_ctrl.mod.o       opencpmd_embed_geometry.patch (new module),
#                          opencpmd_embed_teardown.patch,
#                          opencpmd_embed_extrapolate.patch,
#                          opencpmd_embed_response.patch
#   atomc_utils.mod.o      opencpmd_embed_charges.patch (resets the first-call
#                          spline tables when the embed teardown counter moves);
#                          cdft_utils reads putrho and positx from it
#   cdft_utils.mod.o       opencpmd_cdft_forces.patch (adds cdft_forces_rhoe,
#                          teardown reset, file guards, and WGAUSS derivatives);
#                          rscpot_utils, rwfopt_utils, and updrho_utils read it
#   rscpot_utils.mod.o     opencpmd_cdft_forces.patch
#   control_test_utils.mod.o  opencpmd_embed_extrapolate.patch
#   rinitwf_driver.mod.o   opencpmd_embed_rinitwf.patch
#   initrun_driver.mod.o   opencpmd_embed_geometry.patch
#   rwfopt_utils.mod.o     opencpmd_embed_rwfopt.patch,
#                          opencpmd_embed_extrapolate.patch,
#                          opencpmd_cdft_forces.patch
#   ddipo_utils.mod.o      opencpmd_embed_dipole.patch (adds ddipo_embed;
#                          ddipo keeps its argument list, so proppt_utils,
#                          prcpmd_utils, mm_mdshop_cp_utils and the other
#                          callers keep their objects)
#   v1ofrho_p_utils.mod.o  opencpmd_response_isolated.patch
#   d_mat_p_utils.mod.o    opencpmd_response_isolated.patch
#   perturbation_p_utils.mod.o  opencpmd_embed_response.patch
#   pcgrad_p_utils.mod.o   opencpmd_embed_response.patch
#   rwfopt_p_utils.mod.o   opencpmd_embed_response.patch
#   respin_p_utils.mod.o   opencpmd_embed_response.patch
#   raman_p_utils.mod.o    opencpmd_response_isolated.patch and
#   phonons_p_utils.mod.o  opencpmd_embed_response.patch; both read the
#                          objects above
#   do_perturbation_p_utils.mod.o  opencpmd_response_isolated.patch
#   embed_response.mod.o   opencpmd_embed_response.patch (new module); reads
#                          do_perturbation_p_utils and respin_p_utils
#   wfopts_utils.mod.o     opencpmd_embed_dipole.patch,
#                          opencpmd_embed_charges.patch, and
#                          opencpmd_embed_response.patch; reads ddipo_utils,
#                          atomc_utils, and embed_response, so those objects
#                          come first
#   updwf_utils.mod.o      opencpmd_converged_state.patch
#   rkpnt_utils.mod.o      opencpmd_kpoints_inputfile.patch
#   timer.mod.o            opencpmd_tistopgm.patch
#   c_mem_utils.o          opencpmd_c_mem_addrs.patch
#   gsortho_utils.mod.o    opencpmd_atomwf_kpts_ortho.patch
#   atomwf_utils.mod.o     opencpmd_atomwf_kpts_ortho.patch
#                          atomwf uses gsortho, so gsortho is first
#   ovlap_utils.mod.o      opencpmd_ovlap_lsd.patch
#   k290_2_utils.mod.o     opencpmd_bzdefi_planes.patch
#   pcgrad_driver.mod.o    opencpmd_external_charges.patch,
#                          opencpmd_pcg_step.patch, and
#                          opencpmd_cdft_forces.patch; reads efld
#   adjmu_utils.mod.o      opencpmd_free_energy.patch
#   friesner_utils.mod.o   opencpmd_lanczos_gzero.patch
#   k_forces_driver.mod.o  opencpmd_free_energy.patch, which also changes
#                          calc_alm_utils below
#   broyden_utils.mod.o .. opencpmd_embed_teardown.patch, the 34 modules
#   vpsi_utils.mod.o       whose first-call state the teardown resets
#   embed_teardown.mod.o   opencpmd_embed_teardown.patch (new module)
# scex_utils.mod.o carries no patch. gfortran stores a copy of Scex_t in
# rwfopt_utils.mod, so scex_utils.mod is written before rwfopt_utils reads
# it. A parallel rebuild leaves the two module files naming different
# vtable components, and the next USE rwfopt_utils stops.
# rwfopt_utils reads embed_have_orbitals from rinitwf_driver and
# embed_write_files from embed_ctrl; initrun_driver reads both modules.
# The teardown patch adds embed_teardowns to embed_ctrl, which its 34
# modules read, and embed_teardown reads rwfopt_utils, so it is last.
objects=(
  error_handling.mod.o
  scex_utils.mod.o
  efld.mod.o
  eextern_utils.mod.o
  embed_ctrl.mod.o
  atomc_utils.mod.o
  cdft_utils.mod.o
  rscpot_utils.mod.o
  control_test_utils.mod.o
  rinitwf_driver.mod.o
  initrun_driver.mod.o
  rwfopt_utils.mod.o
  ddipo_utils.mod.o
  v1ofrho_p_utils.mod.o
  d_mat_p_utils.mod.o
  perturbation_p_utils.mod.o
  pcgrad_p_utils.mod.o
  rwfopt_p_utils.mod.o
  respin_p_utils.mod.o
  raman_p_utils.mod.o
  phonons_p_utils.mod.o
  do_perturbation_p_utils.mod.o
  embed_response.mod.o
  wfopts_utils.mod.o
  updwf_utils.mod.o
  rkpnt_utils.mod.o
  timer.mod.o
  c_mem_utils.o
  gsortho_utils.mod.o
  atomwf_utils.mod.o
  pcgrad_driver.mod.o
  adjmu_utils.mod.o
  friesner_utils.mod.o
  k_forces_driver.mod.o
  broyden_utils.mod.o
  calc_alm_utils.mod.o
  chksym_utils.mod.o
  detdof_utils.mod.o
  drhov_utils.mod.o
  ehpsi_utils.mod.o
  fftnew_utils.mod.o
  forcedr_driver.mod.o
  hfx_utils.mod.o
  initclust_utils.mod.o
  k_odiis_utils.mod.o
  k_pcgrad_utils.mod.o
  localize_utils.mod.o
  mixing_g_utils.mod.o
  mixing_r_utils.mod.o
  moverho_utils.mod.o
  nlccset_utils.mod.o
  numpw_utils.mod.o
  phfac_utils.mod.o
  pw_hfx.mod.o
  qvan2_utils.mod.o
  recpnew_utils.mod.o
  rhodiis_utils.mod.o
  rnlsmd_utils.mod.o
  rpiiint_utils.mod.o
  rwswap_utils.mod.o
  setbasis_utils.mod.o
  stress_utils.mod.o
  symtrz_utils.mod.o
  tauofr_utils.mod.o
  testex_utils.mod.o
  updrho_utils.mod.o
  vdw_utils.mod.o
  vpsi_utils.mod.o
  embed_teardown.mod.o
  ovlap_utils.mod.o
  k290_2_utils.mod.o
)
"$make_program" \
  -C "$cpmd_root/obj" \
  -f "$cpmd_root/Makefile" \
  -j1 \
  "${objects[@]}"
# The generated Makefile sets AR to the archiver with no operation
# letter, so its libcpmd.a rule does not replace members.
ar_program=${AR:-ar}
"$ar_program" r "$cpmd_root/lib/libcpmd.a" \
  "${objects[@]/#/$cpmd_root/obj/}"
ranlib "$cpmd_root/lib/libcpmd.a"
