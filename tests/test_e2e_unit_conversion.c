/**
 * End-to-end Cap'n Proto unit-conversion verification for ForceInput.energyUnit
 * = "eV" and ForceInput.lengthUnit = "angstrom".
 *
 * Runs against both the default reference evaluator and a linked OpenCPMD
 * archive without skipping.
 */
#define _POSIX_C_SOURCE 200809L
#include "cpmdc.h"
#include "cpmdc_params.h"

#include <errno.h>
#include <math.h>
#include <setjmp.h>
#include <stdarg.h>
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <cmocka.h>

#include "setup_child.h"

#if defined(CPMDC_HAS_CPMD)
#define CPMDC_AVAILABLE_WHEN_LINKED 1
#else
#define CPMDC_AVAILABLE_WHEN_LINKED 0
#endif

/* Documented Hartree-to-eV factor (CPMDC_HARTREE_EV in src/cpmdc.c and
 * cpmdc.HARTREE_TO_EV in python/cpmdc/__init__.py). */
static const double k_hartree_to_ev = 27.211386245988;
static const double k_unit_tol = 1e-9;

static const char *g_params = NULL;
static const char *g_step_ev = NULL;

static unsigned char *read_file(const char *path, size_t *size) {
  FILE *fp = fopen(path, "rb");
  if (!fp)
    return NULL;
  if (fseek(fp, 0, SEEK_END) != 0) {
    fclose(fp);
    return NULL;
  }
  long n = ftell(fp);
  if (n <= 0) {
    fclose(fp);
    return NULL;
  }
  rewind(fp);
  unsigned char *buf = (unsigned char *)malloc((size_t)n);
  if (!buf) {
    fclose(fp);
    return NULL;
  }
  if (fread(buf, 1, (size_t)n, fp) != (size_t)n) {
    free(buf);
    fclose(fp);
    return NULL;
  }
  fclose(fp);
  *size = (size_t)n;
  return buf;
}

struct ev_ctx {
  const unsigned char *params;
  size_t params_size;
  const unsigned char *step_ev;
  size_t step_ev_size;
  size_t need;
  CPMDCSession *session;
};

struct ev_out {
  CPMDCResult oneshot;
  size_t out_oneshot_size;
  unsigned char out_oneshot[4096];
  CPMDCResult session;
  size_t out_session_size;
  unsigned char out_session[4096];
  CPMDCResult forces_res;
  double forces_h_bohr[6];
};

static void ev_child(void *vctx, void *vout) {
  struct ev_ctx *ctx = (struct ev_ctx *)vctx;
  struct ev_out *o = (struct ev_out *)vout;
  o->oneshot = cpmdc_calculate_result(
      ctx->params, ctx->params_size, ctx->step_ev, ctx->step_ev_size,
      o->out_oneshot, ctx->need, &o->out_oneshot_size);
  o->session = cpmdc_session_calculate_result(
      ctx->session, ctx->step_ev, ctx->step_ev_size, o->out_session, ctx->need,
      &o->out_session_size);
  o->forces_res = cpmdc_session_calculate_forces(
      ctx->session, ctx->step_ev, ctx->step_ev_size, o->forces_h_bohr, 6);
}

static void assert_potential_result_ev(const unsigned char *buf,
                                       size_t buf_size, double energy_h,
                                       const double forces_h_bohr[6]) {
  struct capn arena;
  memset(&arena, 0, sizeof(arena));
  assert_int_equal(capn_init_mem(&arena, buf, buf_size, 0), 0);
  PotentialResult_ptr pr;
  pr.p = capn_getp(capn_root(&arena), 0, 1);
  assert_int_equal(pr.p.type, CAPN_STRUCT);

  struct PotentialResult view;
  read_PotentialResult(&view, pr);
  assert_true(isfinite(view.energy));
  double expected_ev = energy_h * k_hartree_to_ev;
  assert_float_equal(view.energy, expected_ev, k_unit_tol);
  assert_true(fabs(view.energy - energy_h) > 1e-6);

  assert_int_equal(view.forces.p.type == CAPN_FAR_POINTER ||
                       view.forces.p.type == CAPN_LIST,
                   1);
  capn_resolve(&view.forces.p);
  assert_int_equal(view.forces.p.len, 6);

  double force_scale = k_hartree_to_ev / CPMDC_BOHR_TO_ANGSTROM;
  for (int i = 0; i < 6; ++i) {
    double f_ev_ang = capn_to_f64(capn_get64(view.forces, i));
    assert_true(isfinite(f_ev_ang));
    assert_true(isfinite(forces_h_bohr[i]));
    assert_float_equal(f_ev_ang, forces_h_bohr[i] * force_scale, k_unit_tol);
  }

  cpmdc_params_release(&arena);
}

static void test_ev_unit_conversion_e2e(void **state) {
  (void)state;
  assert_int_equal(cpmdc_available(), CPMDC_AVAILABLE_WHEN_LINKED);

  size_t params_size = 0, step_size = 0;
  unsigned char *params = read_file(g_params, &params_size);
  unsigned char *step_ev = read_file(g_step_ev, &step_size);
  assert_non_null(params);
  assert_non_null(step_ev);

  /* Confirm the fixture requests eV and angstrom. */
  struct capn fi_arena;
  ForceInput_ptr fi_ptr;
  assert_int_equal(cpmdc_force_input_root(step_ev, step_size, &fi_arena, &fi_ptr),
                   0);
  struct ForceInput fi_view;
  read_ForceInput(&fi_view, fi_ptr);
  assert_int_equal(fi_view.energyUnit.len, 2);
  assert_memory_equal(fi_view.energyUnit.str, "eV", 2);
  assert_int_equal(fi_view.lengthUnit.len, 8);
  assert_memory_equal(fi_view.lengthUnit.str, "angstrom", 8);
  cpmdc_params_release(&fi_arena);

  size_t need = cpmdc_potential_result_size_for_force_input(step_ev, step_size);
  assert_true(need >= 32u + 6u * 8u);

  static struct ev_out out;
  memset(&out, 0, sizeof(out));
  assert_true(need <= sizeof(out.out_oneshot));

  CPMDCSession *session = cpmdc_session_create(params, params_size);
  assert_non_null(session);

  struct ev_ctx ctx = {params, params_size, step_ev, step_size, need, session};
  RUN_SETUP_CHILD(ev_child, &ctx, &out);

  assert_int_equal(out.oneshot.ok, 1);
  assert_int_equal(out.session.ok, 1);
  assert_int_equal(out.forces_res.ok, 1);
  assert_true(out.out_oneshot_size > 0 && out.out_oneshot_size <= need);
  assert_true(out.out_session_size > 0 && out.out_session_size <= need);

  assert_true(isfinite(out.oneshot.energy_h));
  assert_true(fabs(out.oneshot.energy_h) > 1e-8);
  assert_float_equal(out.session.energy_h, out.oneshot.energy_h, k_unit_tol);
  assert_float_equal(out.forces_res.energy_h, out.oneshot.energy_h, k_unit_tol);

  assert_potential_result_ev(out.out_oneshot, out.out_oneshot_size,
                             out.oneshot.energy_h, out.forces_h_bohr);
  assert_potential_result_ev(out.out_session, out.out_session_size,
                             out.session.energy_h, out.forces_h_bohr);

  cpmdc_session_destroy(session);
  free(params);
  free(step_ev);
  cpmdc_finalize();
}

int main(int argc, char **argv) {
  if (argc < 3) {
    fprintf(stderr, "usage: %s params.bin force_input_ev.bin\n", argv[0]);
    return 2;
  }
  g_params = argv[1];
  g_step_ev = argv[2];
  const struct CMUnitTest tests[] = {
      cmocka_unit_test(test_ev_unit_conversion_e2e),
  };
  return cmocka_run_group_tests(tests, NULL, NULL);
}
