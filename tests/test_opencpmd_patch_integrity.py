#!/usr/bin/env python3
"""Validate the vendored OpenCPMD patches as portable unified diffs."""

from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path


PATCHES = {
    "opencpmd_embed_rinitwf.patch": "src/rinitwf_driver.mod.F90",
    "opencpmd_embed_geometry.patch": (
        "src/SOURCES",
        "src/embed_ctrl.mod.F90",
        "src/initrun_driver.mod.F90",
    ),
    "opencpmd_embed_rwfopt.patch": "src/rwfopt_utils.mod.F90",
    "opencpmd_converged_state.patch": "src/updwf_utils.mod.F90",
    "opencpmd_kpoints_inputfile.patch": "src/rkpnt_utils.mod.F90",
    "opencpmd_stopgm_return.patch": "src/error_handling.mod.F90",
    "opencpmd_tistopgm.patch": "src/timer.mod.F90",
    "opencpmd_c_mem_addrs.patch": "src/c_mem_utils.c",
    "opencpmd_embed_teardown.patch": (
        "src/SOURCES",
        "src/broyden_utils.mod.F90",
        "src/calc_alm_utils.mod.F90",
        "src/chksym_utils.mod.F90",
        "src/detdof_utils.mod.F90",
        "src/drhov_utils.mod.F90",
        "src/ehpsi_utils.mod.F90",
        "src/embed_ctrl.mod.F90",
        "src/embed_teardown.mod.F90",
        "src/fftnew_utils.mod.F90",
        "src/forcedr_driver.mod.F90",
        "src/hfx_utils.mod.F90",
        "src/initclust_utils.mod.F90",
        "src/k_odiis_utils.mod.F90",
        "src/k_pcgrad_utils.mod.F90",
        "src/localize_utils.mod.F90",
        "src/mixing_g_utils.mod.F90",
        "src/mixing_r_utils.mod.F90",
        "src/moverho_utils.mod.F90",
        "src/nlccset_utils.mod.F90",
        "src/numpw_utils.mod.F90",
        "src/phfac_utils.mod.F90",
        "src/pw_hfx.mod.F90",
        "src/qvan2_utils.mod.F90",
        "src/recpnew_utils.mod.F90",
        "src/rhodiis_utils.mod.F90",
        "src/rnlsmd_utils.mod.F90",
        "src/rpiiint_utils.mod.F90",
        "src/rwswap_utils.mod.F90",
        "src/setbasis_utils.mod.F90",
        "src/stress_utils.mod.F90",
        "src/symtrz_utils.mod.F90",
        "src/tauofr_utils.mod.F90",
        "src/testex_utils.mod.F90",
        "src/updrho_utils.mod.F90",
        "src/vdw_utils.mod.F90",
        "src/vpsi_utils.mod.F90",
    ),
    "opencpmd_embed_extrapolate.patch": (
        "src/control_test_utils.mod.F90",
        "src/embed_ctrl.mod.F90",
        "src/rwfopt_utils.mod.F90",
    ),
    "opencpmd_embed_dipole.patch": (
        "src/ddipo_utils.mod.F90",
        "src/wfopts_utils.mod.F90",
    ),
    "opencpmd_embed_charges.patch": (
        "src/atomc_utils.mod.F90",
        "src/wfopts_utils.mod.F90",
    ),
    "opencpmd_constant_cutoff_precon.patch": "src/hesele_utils.mod.F90",
    "opencpmd_atomwf_kpts_ortho.patch": (
        "src/atomwf_utils.mod.F90",
        "src/gsortho_utils.mod.F90",
    ),
    "opencpmd_ovlap_lsd.patch": ("src/ovlap_utils.mod.F90",),
    "opencpmd_bzdefi_planes.patch": ("src/k290_2_utils.mod.F90",),
    "opencpmd_external_charges.patch": (
        "src/efld.mod.F90",
        "src/eextern_utils.mod.F90",
        "src/pcgrad_driver.mod.F90",
    ),
    "opencpmd_response_isolated.patch": (
        "src/d_mat_p_utils.mod.F90",
        "src/do_perturbation_p_utils.mod.F90",
        "src/phonons_p_utils.mod.F90",
        "src/raman_p_utils.mod.F90",
        "src/v1ofrho_p_utils.mod.F90",
    ),
    "opencpmd_embed_response.patch": (
        "src/SOURCES",
        "src/embed_ctrl.mod.F90",
        "src/embed_response.mod.F90",
        "src/embed_teardown.mod.F90",
        "src/pcgrad_p_utils.mod.F90",
        "src/perturbation_p_utils.mod.F90",
        "src/phonons_p_utils.mod.F90",
        "src/raman_p_utils.mod.F90",
        "src/respin_p_utils.mod.F90",
        "src/rwfopt_p_utils.mod.F90",
        "src/wfopts_utils.mod.F90",
    ),
    "opencpmd_free_energy.patch": (
        "src/adjmu_utils.mod.F90",
        "src/calc_alm_utils.mod.F90",
        "src/k_forces_driver.mod.F90",
    ),
    "opencpmd_lanczos_gzero.patch": "src/friesner_utils.mod.F90",
    "opencpmd_cdft_forces.patch": (
        "src/cdft_utils.mod.F90",
        "src/embed_teardown.mod.F90",
        "src/pcgrad_driver.mod.F90",
        "src/rscpot_utils.mod.F90",
        "src/rwfopt_utils.mod.F90",
        "src/ehpsi_utils.mod.F90",
        "src/updrho_utils.mod.F90",
        "src/vpsi_utils.mod.F90",
    ),
}

# The stopgm patch only inserts cpmd_stopgm_hook. It deletes no upstream line.
INSERT_ONLY = {"opencpmd_stopgm_return.patch"}


def patch_numstat(repo: Path, patch: Path) -> list[tuple[int, int, str]]:
    result = subprocess.run(
        ["git", "apply", "--numstat", str(patch)],
        cwd=repo,
        check=True,
        capture_output=True,
        text=True,
    )
    rows = [line.split("\t", 2) for line in result.stdout.splitlines() if line]
    parsed: list[tuple[int, int, str]] = []
    for row in rows:
        if len(row) != 3:
            raise AssertionError(f"{patch.name}: bad numstat row {row!r}")
        added, removed, target = row
        parsed.append((int(added), int(removed), target))
    if not parsed:
        raise AssertionError(f"{patch.name}: empty numstat")
    return parsed


def assert_embed_rinitwf(patch: Path) -> None:
    text = patch.read_text(encoding="utf-8")
    for needle in (
        "LOGICAL, SAVE, PUBLIC :: embed_have_orbitals = .FALSE.",
        "CALL phfac(tau0)",
        "IF (corel%tinlc) CALL copot(rhoe,psi,.FALSE.)",
        "CALL tihalt(procedureN,isub)",
        "RETURN",
    ):
        if needle not in text:
            raise AssertionError(f"{patch.name}: missing {needle}")
    if "cntl%embed_warm_orbitals" in text:
        raise AssertionError(
            f"{patch.name}: must not use cntl%embed_warm_orbitals"
        )


def assert_embed_rwfopt(patch: Path) -> None:
    text = patch.read_text(encoding="utf-8")
    for needle in (
        "PUBLIC :: embed_set_warm_orbitals",
        "PUBLIC :: embed_set_need_forces",
        "PUBLIC :: embed_reset_warm_orbitals",
        "PUBLIC :: embed_set_write_files",
        "PUBLIC :: embed_abort_orbital_slot",
        "CALL embed_reset_warm_orbitals",
        "IF (embed_warm_orbitals .AND. ropt_mod%convwf) THEN",
        "embed_have_partial = .TRUE.",
        "(cntl%pcgmin .OR. tkpts%tkpnt) .AND. .NOT. cntl%diis",
        "CALL rhoofr_c(c0,rhoe,psi(:,1),crge%n)",
        "IF (.NOT.embed_need_forces) THEN",
        "IF (ALLOCATED(fion)) DEALLOCATE(fion)",
        "CALL stopgm('embed_save_orbitals', 'allocation problem'",
        "CALL stopgm('embed_restore_orbitals'",
        "saved orbitals do not match c0; call embed_reset_warm_orbitals",
        "USE rinitwf_driver,                  ONLY: embed_have_orbitals",
        "PUBLIC :: embed_set_orbital_slot_limit",
        "CPMDC_ORBITAL_SLOT_LIMIT",
        "PUBLIC :: embed_copy_orbital_slot",
        "PUBLIC :: embed_park_partial_orbital_slot",
        "SUBROUTINE embed_replace_key_store(c0, geo, key)",
        "LOGICAL, SAVE :: embed_store_converged = .FALSE.",
        "IF (.NOT. embed_slots(src)%converged) RETURN",
        "embed_slots(i)%converged = embed_store_converged",
        "embed_store_converged = embed_slots(i)%converged",
        "embed_store_converged = embed_slots(best)%converged",
        "ELSE IF (embed_warm_orbitals .AND. embed_have_orbitals) THEN",
    ):
        if needle not in text:
            raise AssertionError(f"{patch.name}: missing {needle}")
    abort_begin = text.index("+  SUBROUTINE embed_abort_orbital_slot()")
    abort_end = text.index("+  END SUBROUTINE embed_abort_orbital_slot")
    abort = text[abort_begin:abort_end]
    for needle in (
        "DEALLOCATE(embed_pending_slots)",
        "DEALLOCATE(embed_pending_c0)",
        "DEALLOCATE(embed_pending_geo)",
        "embed_pending_action = .FALSE.",
        "embed_pending_index = 0",
        "embed_pending_grow = .FALSE.",
    ):
        if needle not in abort:
            raise AssertionError(f"{patch.name}: orbital abort missing {needle}")
    if "LOGICAL, SAVE :: embed_have_orbitals" in text:
        raise AssertionError(
            f"{patch.name}: embed_have_orbitals must live in rinitwf_driver"
        )
    lines = text.splitlines()
    init_at = [
        i
        for i, line in enumerate(lines)
        if line.startswith(" ")
        and "CALL initrun(irec,c0,c2,sc0,rhoe,psi,eigv)" in line
    ]
    restore_at = [
        i
        for i, line in enumerate(lines)
        if line.startswith("+") and "CALL embed_restore_orbitals(c0)" in line
    ]
    if len(init_at) != 1 or len(restore_at) != 2 or not (
        restore_at[0] < init_at[0] < restore_at[1]
    ):
        raise AssertionError(
            f"{patch.name}: stored c0 must be restored before and after initrun"
        )
    for symbol in (
        "cpmdc_set_warm_orbitals",
        "cpmdc_set_need_forces",
        "cpmdc_reset_warm_orbitals",
    ):
        if symbol in text:
            raise AssertionError(f"{patch.name}: still names {symbol}")


def assert_converged_state(patch: Path) -> None:
    lines = patch.read_text(encoding="utf-8").splitlines()
    gemax = [
        i
        for i, line in enumerate(lines)
        if line.startswith("+") and "gemax=2.0_real_8*cntr%tolog" in line
    ]
    check = [
        i
        for i, line in enumerate(lines)
        if line.startswith(" ") and "CALL tol_chk_cnvgrad" in line
    ]
    if len(gemax) != 1 or len(check) != 1 or gemax[0] > check[0]:
        raise AssertionError(
            f"{patch.name}: steepest-descent gemax reset must precede the convergence check"
        )
    if not any(
        line.startswith("+")
        and "Steepest descent with iproj <= 1 never converges on gemax." in line
        for line in lines
    ):
        raise AssertionError(f"{patch.name}: missing the steepest-descent gemax note")


def assert_tistopgm(patch: Path) -> None:
    text = patch.read_text(encoding="utf-8")
    if "trace_depth is HUGE(0) until tistart" not in text:
        raise AssertionError(f"{patch.name}: missing the pre-tistart note")
    needle = (
        "tname%trace_depth.GT.0 .AND. "
        "tname%trace_depth.LE.SIZE(tname%trace_names)"
    )
    if needle not in text:
        raise AssertionError(f"{patch.name}: missing the pre-tistart stack guard")


def assert_stopgm_hook(patch: Path) -> None:
    text = patch.read_text(encoding="utf-8")
    if "NAME='cpmd_stopgm_hook'" not in text:
        raise AssertionError(f"{patch.name}: must publish cpmd_stopgm_hook")
    if "INTEGER(c_int), VALUE :: code" not in text:
        raise AssertionError(f"{patch.name}: hook must take the stop code by value")
    if "its results and set CPMD up again" not in text:
        raise AssertionError(f"{patch.name}: missing the invalid-result contract")
    if "or abort the others itself" not in text:
        raise AssertionError(f"{patch.name}: missing the multi-rank contract")
    for symbol in ("cpmdc_embed_catch", "cpmdc_note_stop"):
        if symbol in text:
            raise AssertionError(
                f"{patch.name}: references {symbol}, so a standalone cpmd.x cannot link"
            )


def assert_embed_teardown(patch: Path) -> None:
    text = patch.read_text(encoding="utf-8")
    for needle in (
        "INTEGER, PUBLIC, SAVE :: embed_teardowns = 0",
        "PUBLIC :: embed_teardown_state",
        "CALL embed_reset_warm_orbitals()",
        "CALL free_cp_groups()",
        "embed_teardowns = embed_teardowns + 1",
        "embed_teardown.mod.F90",
        "IF (ALLOCATED(crge%f)) DEALLOCATE(crge%f)",
        "IF (ALLOCATED(eigr)) DEALLOCATE(eigr)",
    ):
        if needle not in text:
            raise AssertionError(f"{patch.name}: missing {needle}")
    # Each guarded routine resets its first-call state once per teardown.
    guards = text.count("+    IF (embed_seen /= embed_teardowns) THEN") + text.count(
        "+  IF (embed_seen /= embed_teardowns) THEN"
    )
    if guards < 30:
        raise AssertionError(f"{patch.name}: {guards} first-call guards, expected 30 or more")
    # localize2 keeps SAVE maps sized by the first basis; a second basis
    # overruns them in opeigr, so it resets like ddipo does.
    block = text.split("diff --git a/src/localize_utils.mod.F90", 1)
    if len(block) != 2:
        raise AssertionError(f"{patch.name}: localize_utils.mod.F90 is not patched")
    block = block[1].split("\ndiff --git ", 1)[0]
    for needle in (
        "+  USE embed_ctrl,                      ONLY: embed_teardowns",
        "+       IF (ALLOCATED(mapcol)) DEALLOCATE(mapcol)",
        "+       IF (ALLOCATED(mapful)) DEALLOCATE(mapful)",
        "+       IF (ALLOCATED(rotlsd)) DEALLOCATE(rotlsd)",
        "+       IF (ALLOCATED(rotmat)) DEALLOCATE(rotmat)",
        "+       IF (ALLOCATED(xyzmat)) DEALLOCATE(xyzmat)",
        "+       i_comp = 0",
        "+       ifirst = 0",
        "+       embed_seen = embed_teardowns",
    ):
        if needle not in block:
            raise AssertionError(f"{patch.name}: localize2 reset missing {needle}")
    # tistart executes STOP on a second call; the teardown keeps its state.
    if "USE timer" in text.split("+MODULE embed_teardown", 1)[1].split("END MODULE", 1)[0]:
        raise AssertionError(f"{patch.name}: embed_teardown must not touch the timers")


def assert_embed_extrapolate(patch: Path) -> None:
    text = patch.read_text(encoding="utf-8")
    for needle in (
        "LOGICAL, PUBLIC, SAVE :: embed_extrap_wfn = .FALSE.",
        "+    embed_extrap_wfn = cntl%textrap",
        "PUBLIC :: embed_extrapolation_used",
        "PUBLIC :: embed_clear_orbital_key",
        "SUBROUTINE embed_clear_orbital_key(drop_history)",
        "PUBLIC :: embed_extrapolation_count",
        "embed_have_key = .FALSE.",
        "embed_current_key = 0",
        "CALL extrapwf(0, cx, gam, embed_xhist, embed_xnow, embed_xcount, n, m)",
        "+    CALL embed_extrapolate_orbitals(c0, cx)",
    ):
        if needle not in text:
            raise AssertionError(f"{patch.name}: missing {needle}")
    clear = text.split("+  SUBROUTINE embed_clear_orbital_key(drop_history)", 1)
    if len(clear) != 2 or (
        "+    IF (embed_have_key .OR. drop_history) CALL embed_break_history()"
    ) not in (
        clear[1].split("END SUBROUTINE embed_clear_orbital_key", 1)[0]
    ):
        raise AssertionError(
            f"{patch.name}: clearing a selected key must empty its "
            "extrapolation history"
        )
    stale = text.split(
        "ELSE IF (embed_warm_orbitals .AND. embed_have_orbitals) THEN", 1
    )
    if len(stale) != 2 or "CALL embed_break_history()" not in stale[1].split(
        "ELSE IF", 1
    )[0]:
        raise AssertionError(
            f"{patch.name}: an unconverged pass that already holds orbitals "
            "must break the extrapolation history"
        )
    # control_test still turns cntl%textrap off, so cpmd.x keeps its jobs.
    if "-       cntl%textrap=.FALSE." in text:
        raise AssertionError(f"{patch.name}: must not change cpmd.x's textrap")


def assert_embed_dipole(patch: Path) -> None:
    text = patch.read_text(encoding="utf-8")
    for needle in (
        "PUBLIC :: embed_get_dipole",
        "PUBLIC :: embed_set_dipole_snapshot",
        "embed_dipole_valid = .FALSE.",
        "CALL ddipo_embed(tau0,c0(:,:,1),dip_cm,c2,sc0(:,:,1),crge%n,center)",
        "PUBLIC :: ddipo_embed",
        "SUBROUTINE ddipo_embed(tau0,c0,cm,c2,sc0,nstate,center)",
        "embed_dipole = moment%dmom",
        ".NOT.isos1%tclust",
        "(cntl%tdipd .OR. prop1%dberry)",
        "USE embed_ctrl,                      ONLY: embed_teardowns",
        "IF (ALLOCATED(mapful)) DEALLOCATE(mapful)",
        "embed_seen = embed_teardowns",
        "wannier_recomput = wannier_recomput .OR. embed_force_recompute",
    ):
        if needle not in text:
            raise AssertionError(f"{patch.name}: missing {needle}")
    # ddipo keeps the argument list that its other callers were compiled with.
    for needle in ("force_recompute)", "PRESENT(force_recompute)", "OPTIONAL"):
        if any(
            line.startswith("+") and needle in line and "embed_force_recompute" not in line
            for line in text.splitlines()
        ):
            raise AssertionError(f"{patch.name}: ddipo must not gain an argument ({needle})")


def assert_embed_charges(patch: Path) -> None:
    text = patch.read_text(encoding="utf-8")
    for needle in (
        "PUBLIC :: embed_get_charges",
        "SUBROUTINE embed_get_charges(charges, n, valid, capacity)",
        "IF (capacity.LT.n) THEN",
        "PUBLIC :: embed_set_charges_snapshot",
        "embed_charges_valid = .FALSE.",
        "CALL atomc(rhoe(:,1), rbuff, tau0, achrg)",
        "chrg = saved_chrg",
        "ener_com%ekin = saved_ekin",
        "IF (tkpts%tkpnt) RETURN",
        "IF (cntl%bsymm) RETURN",
        "atwf_mod%nshell",
        "ONLY: embed_teardowns",
        "embed_seen=embed_teardowns",
        "CALL embed_collect_charges(c0)",
    ):
        if needle not in text:
            raise AssertionError(f"{patch.name}: missing {needle}")


def assert_constant_cutoff_precon(patch: Path) -> None:
    text = patch.read_text(encoding="utf-8")
    for needle in (
        "USE prcp,                            ONLY: prcp_com",
        "IF (prcp_com%akin.GT.1.e-10_real_8) xskin=1._real_8/prcp_com%gskin",
        "(1._real_8+cp_erf((hg(j)-prcp_com%gckin)*xskin))",
        "-          vpp(j)=ftpi*hg(j)+vpp(j)",
    ):
        if needle not in text:
            raise AssertionError(f"{patch.name}: missing {needle}")


def assert_atomwf_kpts_ortho(patch: Path) -> None:
    text = patch.read_text(encoding="utf-8")
    for needle in (
        "ALLOCATE(smat_c(nleft,MAX(atwp%nattot,nleft)),STAT=ierr)",
        "c0(:,atwp%nattot+1:,ikind),nleft,smat_c)",
        "-       CALL mp_sum(smat,2*np*n0,parai%allgrp)",
        "+       CALL mp_sum(smat,np*n0,parai%allgrp)",
    ):
        if needle not in text:
            raise AssertionError(f"{patch.name}: missing {needle}")


def assert_free_energy(patch: Path) -> None:
    text = patch.read_text(encoding="utf-8")
    for needle in (
        "-       ALLOCATE(afnl(imagp,nlm,nni/(imagp*nlm)),STAT=ierr)",
        "+       ALLOCATE(afnl(imagp,nlm,MAX(1,crge%n)),STAT=ierr)",
        "+       ALLOCATE(biln(imagp,nlm,MAX(1,crge%n)),STAT=ierr)",
        "+    myprecision=precpar*LOG(MAX(nel,1._real_8)+1._real_8)",
        "-    lwork   = MAX(1,2*nstate-1)",
        "+    lwork   = MAX(1,3*nstate-1)",
    ):
        if needle not in text:
            raise AssertionError(f"{patch.name}: missing {needle}")


def assert_lanczos_gzero(patch: Path) -> None:
    text = patch.read_text(encoding="utf-8")
    clear = text.find("+             IF (geq0) CALL zclean(cscr(1,ibn0),1,ncpw%ngw)")
    norm = text.find("beta(nkry,ib)=dotp(")
    if clear < 0 or norm < clear:
        raise AssertionError(f"{patch.name}: clear G=0 before the norm is taken")


def assert_cdft_forces(patch: Path) -> None:
    cdft = patched_file(patch, "src/cdft_utils.mod.F90")
    for needle in (
        "+  PUBLIC :: cdft_forces_rhoe",
        "+    IF (embed_seen /= embed_teardowns) THEN",
        "+       IF (cdftpi%naccr.EQ.0) THEN",
        "+       IF (cdftpi%ndon.EQ.0)THEN",
        "+    IF (cntl%md.OR.cntl%geopt.OR.cprint%iprint(iprint_force).EQ.1)CALL deriv_init()",
        "+    IF (.NOT.embed_write_files) RETURN",
        "+    IF (ALLOCATED(wder)) DEALLOCATE(wder)",
        "+       CALL atdens_new2(is,datom,mmax,rcut,arho,work)",
        "+    IF (.NOT.ALLOCATED(wder)) CALL deriv_init()",
        "+  SUBROUTINE cdft_forces_rhoe(fion,tau0,rhoe)",
        "+          eff_rho(ir)=c1*rhoe(ir,1)+c2*rhoe(ir,2)",
        "+          eff_rho(ir)=c1*(rhoe(ir,1)-2.0_real_8*rhoe(ir,2))",
        "+          eff_rho(ir)=c1*rhoe(ir,1)",
        "+    IF (r.LE.0.0_real_8.OR.ABS(denom).LE.1.0e-12_real_8*r**3) THEN",
    ):
        if needle not in cdft:
            raise AssertionError(f"{patch.name}: cdft_utils missing {needle}")
    teardown = patched_file(patch, "src/embed_teardown.mod.F90")
    for needle in (
        "+      cntl%cdft = .FALSE.",
        "+      cdftocl%ocset = .FALSE.",
        "+      wgaussl%twgauss = .FALSE.",
        "+      cdftcom%cdft_v = 0.0_real_8",
    ):
        if needle not in teardown:
            raise AssertionError(f"{patch.name}: embed_teardown missing {needle}")
    pcgrad = patched_file(patch, "src/pcgrad_driver.mod.F90")
    if "+         .OR.textfld.OR.cntl%cdft) THEN" not in pcgrad:
        raise AssertionError(
            f"{patch.name}: pcgrad_driver must use force-based line search under CDFT"
        )
    rscpot = patched_file(patch, "src/rscpot_utils.mod.F90")
    if "+    IF (cntl%cdft.AND.tfor) CALL cdft_forces_rhoe(fion,tau0,rhoe)" not in rscpot:
        raise AssertionError(f"{patch.name}: rscpot_utils must call cdft_forces_rhoe")
    rwfopt = patched_file(patch, "src/rwfopt_utils.mod.F90")
    for needle in (
        "+       IF (cntl%cdft_weight.AND.embed_write_files)THEN",
        "+                inner_conv=ropt_mod%convwf",
        "+                IF (convtest.AND.inner_conv) THEN",
    ):
        if needle not in rwfopt:
            raise AssertionError(f"{patch.name}: rwfopt_utils missing {needle}")
    ehpsi = patched_file(patch, "src/ehpsi_utils.mod.F90")
    for needle in (
        "+       IF (.NOT.cdftlog%tcall) THEN",
        "+          vpot(ir,1)=EXP(-fint1%betap*(vpot(ir,1)+csmult1*wdiff(ir)))",
        "+             vpot(ir,2)=EXP(-fint1%betap*(vpot(ir,2)+csmult2*wdiff(ir)))",
    ):
        if needle not in ehpsi:
            raise AssertionError(f"{patch.name}: ehpsi_utils missing {needle}")
    updrho = patched_file(patch, "src/updrho_utils.mod.F90")
    if "+    IF (cntl%cdft.AND.tfor) CALL cdft_forces_rhoe(fion,tau0,rhoe)" not in updrho:
        raise AssertionError(f"{patch.name}: updrho_utils must call cdft_forces_rhoe")
    vpsi = patched_file(patch, "src/vpsi_utils.mod.F90")
    for needle in (
        "+             vpotdg(ir,2)=vpotdg(ir,2)+csmult2*wdiff(ir)",
        "+    IF (cntl%cdft.AND..NOT.tdgcomm%tdg) THEN",
        "+          vpotdg(ir,1)=vpotdg(ir,1)-csmult*wdiff(ir)",
        "+             vpotdg(ir,2)=vpotdg(ir,2)-csmult2*wdiff(ir)",
    ):
        if needle not in vpsi:
            raise AssertionError(f"{patch.name}: vpsi_utils missing {needle}")


def patched_file(patch: Path, source: str) -> str:
    """Return the part of a patch that changes one source file."""
    parts = patch.read_text(encoding="utf-8").split(f"diff --git a/{source} ", 1)
    if len(parts) != 2:
        raise AssertionError(f"{patch.name}: {source} is not patched")
    return parts[1].split("\ndiff --git ", 1)[0]


def assert_external_charges(patch: Path) -> None:
    text = patch.read_text(encoding="utf-8")
    if "set_cpmdc_external_force_hook" not in text:
        raise AssertionError(f"{patch.name}: missing the external force hook")
    # ETOT lacks the energy of the external potential, so the line search has
    # to use the orbital forces while one acts.
    search = patched_file(patch, "src/pcgrad_driver.mod.F90")
    for needle in (
        "+  USE efld,                            ONLY: textfld",
        "+         .OR.textfld) THEN",
    ):
        if needle not in search:
            raise AssertionError(f"{patch.name}: missing {needle}")


def assert_response_isolated(patch: Path) -> None:
    kernel = patched_file(patch, "src/v1ofrho_p_utils.mod.F90")
    for needle in (
        "+  PUBLIC :: hartree_p",
        "+    CALL hip(work,qphi)",
        "+       vg(ig)=hipz(ig)*rhog(ig)+work(nzh(ig))",
        "-          vg(ig) = psi(ig) * scg(ig)",
        "-          eirop1gg = eirop1(ig) * scg(ig)",
    ):
        if needle not in kernel:
            raise AssertionError(f"{patch.name}: missing {needle}")
    # The other response types still read the kernel Hockney does not have.
    driver = patched_file(patch, "src/do_perturbation_p_utils.mod.F90")
    if (
        "+    IF (isos3%ps_type.EQ.1.AND..NOT."
        "(response1%traman.OR.response1%phonon))&"
    ) not in driver:
        raise AssertionError(
            f"{patch.name}: Hockney must still stop the other response types"
        )
    # Only a cell without any periodic direction has a position operator.
    dipole = patched_file(patch, "src/raman_p_utils.mod.F90")
    if (
        "+    IF (isos1%tclust .AND. .NOT.(isos1%toned.OR.isos1%ttwod))&\n"
        "+         CALL isolated_dipole_p(c0,f_raman,gmetr,x0,nstate)"
    ) not in dipole:
        raise AssertionError(
            f"{patch.name}: the real-space dipole must not reach a periodic cell"
        )


def assert_embed_response(patch: Path) -> None:
    ctrl = patched_file(patch, "src/embed_ctrl.mod.F90")
    for needle in (
        "embed_want_polarizability = .FALSE.",
        "embed_want_hessian = .FALSE.",
        "embed_responses = 0",
    ):
        if needle not in ctrl:
            raise AssertionError(f"{patch.name}: missing {needle}")
    module = patched_file(patch, "src/embed_response.mod.F90")
    for needle in (
        "+  PUBLIC :: embed_read_response",
        "+  PUBLIC :: embed_response_refusal",
        "+  PUBLIC :: embed_run_response",
        "+       CALL respin_p(defaults_only=.TRUE.)",
        "+    IF (.NOT.(embed_want_polarizability.OR.embed_want_hessian)) RETURN",
        "+         embed_response_error='the orbitals did not converge'",
        "+    CALL MOVE_ALLOC(saved_fion,fion)",
    ):
        if needle not in module:
            raise AssertionError(f"{patch.name}: missing {needle}")
    # do_perturbation overwrites these; a request must not change the
    # ground state that the caller reads.
    for state in (
        "chrg",
        "cnorm",
        "cotc0",
        "ener_c",
        "ener_com",
        "ener_d",
        "gemax",
        "iteropt",
        "lenbk",
        "ropt_mod",
        "soft_com",
    ):
        saved = module.find(f"+    saved_{state}={state}\n")
        restored = module.find(f"+    {state}=saved_{state}\n")
        run = module.find("+       CALL do_perturbation(c0,c1,nstate)")
        if not 0 <= saved < run < restored:
            raise AssertionError(f"{patch.name}: {state} is not put back")
    # First-call state of the response routines follows embed_responses.
    guards = sum(
        line.startswith("+") and "embed_seen" in line and "embed_responses) THEN" in line
        for line in patch.read_text(encoding="utf-8").splitlines()
    )
    if guards != 4:
        raise AssertionError(f"{patch.name}: {guards} first-call guards, expected 4")
    if "+    IF (ALLOCATED(embed_hessian)) DEALLOCATE(embed_hessian)" not in patched_file(
        patch, "src/embed_teardown.mod.F90"
    ):
        raise AssertionError(f"{patch.name}: the teardown must free embed_hessian")
    # cpmd.x calls respin_p without an argument.
    if "+    LOGICAL, INTENT(IN), OPTIONAL            :: defaults_only" not in patched_file(
        patch, "src/respin_p_utils.mod.F90"
    ):
        raise AssertionError(f"{patch.name}: defaults_only must be optional")


def assert_patch_application_order(repo: Path) -> None:
    script = (repo / "scripts" / "ci" / "build_opencpmd.sh").read_text(encoding="utf-8")
    match = re.search(r"for p in(.*?); do", script, flags=re.S)
    if not match:
        raise AssertionError("build_opencpmd.sh: missing patch application loop")
    tokens = [tok for tok in match.group(1).replace("\\", " ").split() if tok]
    try:
        rwfopt_at = tokens.index("embed_rwfopt")
        extrap_at = tokens.index("embed_extrapolate")
        teardown_at = tokens.index("embed_teardown")
        external_at = tokens.index("external_charges")
        cdft_at = tokens.index("cdft_forces")
    except ValueError as exc:
        raise AssertionError(
            "build_opencpmd.sh: missing required patch token in patch loop"
        ) from exc
    if rwfopt_at >= extrap_at:
        raise AssertionError(
            "build_opencpmd.sh: embed_rwfopt must apply before embed_extrapolate"
        )
    if cdft_at <= max(teardown_at, extrap_at, external_at):
        raise AssertionError(
            "build_opencpmd.sh: cdft_forces must apply after embed_teardown, "
            "embed_extrapolate, and external_charges"
        )
    if tokens[-2:] != ["response_isolated", "embed_response"]:
        raise AssertionError(
            "build_opencpmd.sh: response_isolated and then embed_response apply last"
        )
    extrap = (repo / "tools" / "opencpmd_embed_extrapolate.patch").read_text(
        encoding="utf-8"
    )
    if "diff --git a/src/rwfopt_utils.mod.F90 b/src/rwfopt_utils.mod.F90" not in extrap:
        raise AssertionError(
            "opencpmd_embed_extrapolate.patch: must patch rwfopt_utils.mod.F90"
        )


def main() -> int:
    repo = Path(sys.argv[1]).resolve()
    assert_patch_application_order(repo)
    for name, expected_target in PATCHES.items():
        patch = repo / "tools" / name
        rows = patch_numstat(repo, patch)
        added = sum(row[0] for row in rows)
        removed = sum(row[1] for row in rows)
        targets = tuple(row[2] for row in rows)
        if added <= 0:
            raise AssertionError(f"{name}: patch must add embed integration code")
        if name in INSERT_ONLY:
            if removed != 0:
                raise AssertionError(
                    f"{name}: hook patch must only add lines, removed {removed}"
                )
            assert_stopgm_hook(patch)
        elif name == "opencpmd_embed_rinitwf.patch":
            if removed != 0:
                raise AssertionError(
                    f"{name}: guess skip must only add lines, removed {removed}"
                )
            assert_embed_rinitwf(patch)
        elif name == "opencpmd_embed_rwfopt.patch":
            if removed <= 0:
                raise AssertionError(f"{name}: patch must replace upstream code")
            assert_embed_rwfopt(patch)
        elif name == "opencpmd_embed_geometry.patch":
            if "embed_write_files" not in patch.read_text(encoding="utf-8"):
                raise AssertionError(f"{name}: missing embed_write_files")
        elif name == "opencpmd_converged_state.patch":
            if removed <= 0:
                raise AssertionError(f"{name}: patch must replace upstream code")
            assert_converged_state(patch)
        elif name == "opencpmd_tistopgm.patch":
            if removed <= 0:
                raise AssertionError(f"{name}: patch must replace upstream code")
            assert_tistopgm(patch)
        elif name == "opencpmd_embed_teardown.patch":
            assert_embed_teardown(patch)
        elif name == "opencpmd_embed_extrapolate.patch":
            assert_embed_extrapolate(patch)
        elif name == "opencpmd_embed_dipole.patch":
            assert_embed_dipole(patch)
        elif name == "opencpmd_embed_charges.patch":
            assert_embed_charges(patch)
        elif name == "opencpmd_external_charges.patch":
            assert_external_charges(patch)
        elif name == "opencpmd_response_isolated.patch":
            assert_response_isolated(patch)
        elif name == "opencpmd_embed_response.patch":
            assert_embed_response(patch)
        elif name == "opencpmd_free_energy.patch":
            assert_free_energy(patch)
        elif name == "opencpmd_lanczos_gzero.patch":
            assert_lanczos_gzero(patch)
        elif name == "opencpmd_cdft_forces.patch":
            assert_cdft_forces(patch)
        elif name == "opencpmd_constant_cutoff_precon.patch":
            if removed <= 0:
                raise AssertionError(f"{name}: patch must replace upstream code")
            assert_constant_cutoff_precon(patch)
        elif name == "opencpmd_atomwf_kpts_ortho.patch":
            if removed <= 0:
                raise AssertionError(f"{name}: patch must replace upstream code")
            assert_atomwf_kpts_ortho(patch)
        elif name == "opencpmd_c_mem_addrs.patch":
            text = patch.read_text(encoding="utf-8")
            if "return (size_t) pp;" not in text:
                raise AssertionError(f"{name}: missing the address cast")
            if "return pp;" not in text:
                raise AssertionError(f"{name}: missing the stock return")
            if removed <= 0:
                raise AssertionError(f"{name}: patch must replace upstream code")
        elif removed <= 0:
            raise AssertionError(f"{name}: patch must replace upstream code")
        expected = expected_target if isinstance(expected_target, tuple) else (expected_target,)
        if targets != expected:
            raise AssertionError(
                f"{name}: targets {targets!r}, expected {expected!r}"
            )
    print(f"OK: {len(PATCHES)} portable OpenCPMD patches")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
