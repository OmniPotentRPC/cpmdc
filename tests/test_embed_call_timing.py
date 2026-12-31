#!/usr/bin/env python3
"""Guard: CPMDC_SCF_STEPS=1 reports setup, initrun, SCF, and export seconds per call."""
from __future__ import annotations

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EMBED = ROOT / "src" / "cpmd_embed_c_api.F90"


def routine(text: str, name: str) -> str:
    m = re.search(
        rf"^([ \t]*)(?:REAL\([^\)]+\)\s+FUNCTION|SUBROUTINE)\s+{name}\(.*?^\1END\s+(?:SUBROUTINE|FUNCTION)",
        text,
        re.S | re.M,
    )
    assert m, f"{name} not found"
    return m.group(0)


def test_call_timing_measures_all_four_phases() -> None:
    text = EMBED.read_text(encoding="utf-8", errors="replace")

    initrun = routine(text, "embed_initrun_wtime_ms")
    assert "USE time, ONLY: incl_wtime, ntimer, ntimx, tname" in initrun
    assert "IF (.NOT. timer_started) RETURN" in initrun
    assert "TRIM(ADJUSTL(tname%tnam(i))) == 'initrun'" in initrun

    note = routine(text, "note_call_timing")
    assert "CPMDC_SCF_STEPS" in note
    assert "IF (.NOT. paral%io_parent) RETURN" in note
    for key in ("cpmdc_call_timing setup=", "initrun=", "scf=", "export="):
        assert key in note, f"missing {key!r} in note_call_timing"
    assert "FLUSH(error_unit)" in note

    run = routine(text, "run_embed_scf")
    assert "USE machine, ONLY: m_walltime" in run
    warm_at = run.find("IF (warm) THEN")
    warm_eval = run.find("CALL embed_eval_energy_grad(", warm_at)
    warm_ret = run.find("RETURN", warm_eval)
    drop_at = run.find("IF (embed_basis_latched) CALL drop_stale_basis(image)")
    cold_t0 = run.find("setup_t0 = m_walltime()", warm_ret)
    set_up = run.find("cpmd_set_up = .TRUE.")
    cold_s = run.find("setup_s = MAX(0.0_real64, (m_walltime() - setup_t0)", set_up)
    cold_eval = run.find("CALL embed_eval_energy_grad(", cold_s)
    assert -1 < warm_at < warm_eval < warm_ret < cold_t0 < drop_at < set_up < cold_s < cold_eval
    warm_block = run[warm_at:warm_ret]
    assert "setup_s = 0.0_real64" in warm_block

    ev = routine(text, "embed_eval_energy_grad")
    assert "USE machine, ONLY: m_walltime" in ev
    assert "REAL(real64), INTENT(IN) :: setup_s" in ev
    i0 = ev.find("initrun_ms0 = embed_initrun_wtime_ms()")
    t0 = ev.find("wfopts_t0 = m_walltime()")
    wf1 = ev.find("CALL wfopts")
    wf2 = ev.find("CALL wfopts", wf1 + 1)
    t1 = ev.find("wfopts_t1 = m_walltime()")
    i1 = ev.find("initrun_ms1 = embed_initrun_wtime_ms()")
    exp0 = ev.find("export_t0 = wfopts_t1")
    exp1 = ev.find("export_s = MAX(0.0_real64, (m_walltime() - export_t0)")
    emit = ev.find("CALL note_call_timing(setup_s, initrun_s, scf_s, export_s)")
    assert -1 < i0 < t0 < wf1 < wf2 < t1 < i1 < exp0 < exp1 < emit


if __name__ == "__main__":
    test_call_timing_measures_all_four_phases()
    print("ok")
