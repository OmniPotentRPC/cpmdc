/**
 * SCF recovery ladder and restart hygiene on live OpenCPMD:
 *  - Rung 0: large geometry jump beyond CPMDC_WARM_RMSD proactively rejects
 *    stored orbitals (warm_source == -1, recovery_rung == 0) and starts from
 *    the deck's fresh guess.
 *  - Rung 2: a poisoned warm start (forced across an 8.66 Angstrom shift via
 *    CPMDC_WARM_RMSD=-1 and CPMDC_RECENTER=off) exhausts both Pass 1 (DIIS)
 *    and Rung 1 (warm PCG MINIMIZE), then recovers cleanly from a fresh guess
 *    with PCG MINIMIZE (recovery_rung == 2) without disturbing parked keys.
 *  - Cold-start failure (MAXITER 2) stops after Rung 1 (recovery_rung == 1)
 *    and never enters Rung 2.
 *  - A poisoned warm start that also fails at Rung 2 preserves the prior
 *    stored orbitals (marked stale until a converged step refreshes them) so a
 *    nearby geometry still warm-starts from the preserved store.
 */
#define _POSIX_C_SOURCE 200809L
#include "cpmdc.h"

#include <math.h>
#include <setjmp.h>
#include <stdarg.h>
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <cmocka.h>

#include "setup_child.h"

int cpmdc_embed_last_warm_source(void);
int cpmdc_embed_last_recovery_rung(void);

enum { kAtoms = 3 };

static const char *g_recovery_params = NULL;
static const char *g_maxiter2_params = NULL;

static const int kZ[kAtoms] = {8, 1, 1};

/* Equilibrium water in opposite octants of a 10 Angstrom Hockney box
 * (both keep >= 1.74 Angstrom clearance from every box face; 8.66 Angstrom
 * RMSD apart). */
static const double kWaterA[3 * kAtoms] = {
    2.5, 2.5, 2.5,
    2.5, 3.2572, 1.9135,
    2.5, 1.7428, 1.9135,
};

static const double kWaterANear[3 * kAtoms] = {
    2.5, 2.5, 2.51,
    2.5, 3.2572, 1.9235,
    2.5, 1.7428, 1.9235,
};

static const double kWaterB[3 * kAtoms] = {
    7.5, 7.5, 7.5,
    7.5, 8.2572, 6.9135,
    7.5, 6.7428, 6.9135,
};

/* Strongly dissociated closed-shell water (O-H = 2.8 Angstrom): cannot reach
 * 1e-5 in 18 iterations from either warm orbitals or a fresh atomic guess,
 * without triggering stopgm. */
static const double kWaterStretched[3 * kAtoms] = {
    2.5, 2.5, 2.5,
    2.5, 5.3, 2.5,
    2.5, 2.5, 5.3,
};

static const double kEnergyBound = 1.0e-5;

struct step_out {
  int ok;
  int source;
  int rung;
  double energy_h;
  char optimiser[32];
  char message[256];
};

struct child_ctx {
  const unsigned char *params;
  size_t params_size;
};

struct rung0_out {
  int created;
  char message[256];
  struct step_out cold;
  struct step_out jump;
};

struct rung2_out {
  int created;
  int select_ok;
  char message[256];
  struct step_out key1_a;
  struct step_out key2_a;
  struct step_out key2_jump;
  struct step_out key1_after;
};

struct cold_fail_out {
  int created;
  char message[256];
  struct step_out fail;
};

struct double_fail_out {
  int created;
  int stale_copy_rc;
  char message[256];
  struct step_out seed;
  struct step_out fail;
  struct step_out resume;
};

static void run_step(CPMDCSession *session, const double *pos,
                     struct step_out *o) {
  CPMDCWavefunctionOptimiser optimiser;
  double grad[3 * kAtoms];
  CPMDCResult r = cpmdc_session_energy_gradient(session, kAtoms, pos, kZ, grad);
  o->ok = r.ok;
  o->energy_h = r.energy_h;
  o->source = cpmdc_embed_last_warm_source();
  o->rung = cpmdc_embed_last_recovery_rung();
  snprintf(o->message, sizeof(o->message), "%s", r.message);
  memset(&optimiser, 0, sizeof(optimiser));
  if (cpmdc_session_last_wavefunction_optimiser(session, &optimiser) == 0)
    snprintf(o->optimiser, sizeof(o->optimiser), "%s", optimiser.name);
}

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
  if (buf && fread(buf, 1, (size_t)n, fp) != (size_t)n) {
    free(buf);
    buf = NULL;
  }
  fclose(fp);
  *size = (size_t)n;
  return buf;
}

static void rung0_child(void *vctx, void *vout) {
  const struct child_ctx *ctx = (const struct child_ctx *)vctx;
  struct rung0_out *o = (struct rung0_out *)vout;
  setenv("CPMDC_RECENTER", "off", 1);
  unsetenv("CPMDC_WARM_RMSD");
  CPMDCSession *session = cpmdc_session_create(ctx->params, ctx->params_size);
  if (!session) {
    snprintf(o->message, sizeof(o->message), "%s", cpmdc_last_error());
    return;
  }
  o->created = 1;
  run_step(session, kWaterA, &o->cold);
  run_step(session, kWaterB, &o->jump);
  cpmdc_session_destroy(session);
}

static void rung2_child(void *vctx, void *vout) {
  const struct child_ctx *ctx = (const struct child_ctx *)vctx;
  struct rung2_out *o = (struct rung2_out *)vout;
  setenv("CPMDC_RECENTER", "off", 1);
  unsetenv("CPMDC_WARM_RMSD");
  CPMDCSession *session = cpmdc_session_create(ctx->params, ctx->params_size);
  if (!session) {
    snprintf(o->message, sizeof(o->message), "%s", cpmdc_last_error());
    return;
  }
  o->created = 1;
  o->select_ok = 1;
  if (cpmdc_session_select_orbitals(session, 1) != 0)
    o->select_ok = 0;
  run_step(session, kWaterA, &o->key1_a);
  if (cpmdc_session_select_orbitals(session, 2) != 0)
    o->select_ok = 0;
  run_step(session, kWaterANear, &o->key2_a);
  /* Force a poisoned warm start across the 8.66 Angstrom shift on key 2. */
  setenv("CPMDC_WARM_RMSD", "-1", 1);
  run_step(session, kWaterB, &o->key2_jump);
  /* Restore default gate and verify key 1's parked converged slot survived. */
  unsetenv("CPMDC_WARM_RMSD");
  if (cpmdc_session_select_orbitals(session, 1) != 0)
    o->select_ok = 0;
  run_step(session, kWaterA, &o->key1_after);
  cpmdc_session_destroy(session);
}

static void cold_fail_child(void *vctx, void *vout) {
  const struct child_ctx *ctx = (const struct child_ctx *)vctx;
  struct cold_fail_out *o = (struct cold_fail_out *)vout;
  setenv("CPMDC_RECENTER", "off", 1);
  unsetenv("CPMDC_WARM_RMSD");
  CPMDCSession *session = cpmdc_session_create(ctx->params, ctx->params_size);
  if (!session) {
    snprintf(o->message, sizeof(o->message), "%s", cpmdc_last_error());
    return;
  }
  o->created = 1;
  run_step(session, kWaterA, &o->fail);
  cpmdc_session_destroy(session);
}

static void double_fail_child(void *vctx, void *vout) {
  const struct child_ctx *ctx = (const struct child_ctx *)vctx;
  struct double_fail_out *o = (struct double_fail_out *)vout;
  setenv("CPMDC_RECENTER", "off", 1);
  unsetenv("CPMDC_WARM_RMSD");
  CPMDCSession *session = cpmdc_session_create(ctx->params, ctx->params_size);
  if (!session) {
    snprintf(o->message, sizeof(o->message), "%s", cpmdc_last_error());
    return;
  }
  o->created = 1;
  cpmdc_session_select_orbitals(session, 10);
  run_step(session, kWaterA, &o->seed);
  setenv("CPMDC_WARM_RMSD", "-1", 1);
  run_step(session, kWaterStretched, &o->fail);
  o->stale_copy_rc = cpmdc_session_copy_orbitals(session, 10, 11);
  unsetenv("CPMDC_WARM_RMSD");
  run_step(session, kWaterANear, &o->resume);
  cpmdc_session_destroy(session);
}

static void test_rung0_distance_rejection(void **state) {
  (void)state;
  if (!cpmdc_available())
    skip();
  struct child_ctx ctx;
  struct rung0_out out;
  char why[256];
  unsigned char *params = read_file(g_recovery_params, &ctx.params_size);
  assert_non_null(params);
  ctx.params = params;
  int rc = run_setup_child(rung0_child, &ctx, &out, sizeof(out), why,
                           sizeof(why));
  free(params);
  if (rc != 0)
    fail_msg("child: %s", why);
  assert_int_equal(out.created, 1);
  assert_int_equal(out.cold.ok, 1);
  assert_int_equal(out.cold.source, -2);
  assert_int_equal(out.cold.rung, 0);
  assert_int_equal(out.jump.ok, 1);
  assert_int_equal(out.jump.source, -1);
  assert_int_equal(out.jump.rung, 0);
  assert_true(fabs(out.jump.energy_h - out.cold.energy_h) <= kEnergyBound);
}

static void test_rung2_poisoned_warm_start_and_parked_slot(void **state) {
  (void)state;
  if (!cpmdc_available())
    skip();
  struct child_ctx ctx;
  struct rung2_out out;
  char why[256];
  unsigned char *params = read_file(g_recovery_params, &ctx.params_size);
  assert_non_null(params);
  ctx.params = params;
  int rc = run_setup_child(rung2_child, &ctx, &out, sizeof(out), why,
                           sizeof(why));
  free(params);
  if (rc != 0)
    fail_msg("child: %s", why);
  assert_int_equal(out.created, 1);
  assert_int_equal(out.select_ok, 1);
  assert_int_equal(out.key1_a.ok, 1);
  assert_int_equal(out.key1_a.source, -2);
  assert_int_equal(out.key1_a.rung, 0);
  assert_int_equal(out.key2_a.ok, 1);
  assert_int_equal(out.key2_a.source, 0);
  assert_int_equal(out.key2_a.rung, 0);
  printf("rung2 jump: ok=%d source=%d rung=%d opt=%s E=%.10f msg=%s\n",
         out.key2_jump.ok, out.key2_jump.source, out.key2_jump.rung,
         out.key2_jump.optimiser, out.key2_jump.energy_h,
         out.key2_jump.message);
  assert_int_equal(out.key2_jump.ok, 1);
  assert_int_equal(out.key2_jump.source, 0);
  assert_int_equal(out.key2_jump.rung, 2);
  assert_string_equal(out.key2_jump.optimiser, "PCG MINIMIZE");
  assert_true(fabs(out.key2_jump.energy_h - out.key1_a.energy_h) <=
              kEnergyBound);
  /* Key 1's parked converged orbitals survived Rung 2 on key 2. */
  assert_int_equal(out.key1_after.ok, 1);
  assert_int_equal(out.key1_after.source, 0);
  assert_int_equal(out.key1_after.rung, 0);
  assert_true(fabs(out.key1_after.energy_h - out.key1_a.energy_h) <=
              kEnergyBound);
}

static void test_cold_start_failure_skips_rung2(void **state) {
  (void)state;
  if (!cpmdc_available())
    skip();
  struct child_ctx ctx;
  struct cold_fail_out out;
  char why[256];
  unsigned char *params = read_file(g_maxiter2_params, &ctx.params_size);
  assert_non_null(params);
  ctx.params = params;
  int rc = run_setup_child(cold_fail_child, &ctx, &out, sizeof(out), why,
                           sizeof(why));
  free(params);
  if (rc != 0)
    fail_msg("child: %s", why);
  assert_int_equal(out.created, 1);
  assert_int_equal(out.fail.ok, 0);
  assert_int_equal(out.fail.source, -2);
  assert_int_equal(out.fail.rung, 1);
}

static void test_rung2_failure_preserves_prior_store(void **state) {
  (void)state;
  if (!cpmdc_available())
    skip();
  struct child_ctx ctx;
  struct double_fail_out out;
  char why[256];
  unsigned char *params = read_file(g_recovery_params, &ctx.params_size);
  assert_non_null(params);
  ctx.params = params;
  int rc = run_setup_child(double_fail_child, &ctx, &out, sizeof(out), why,
                           sizeof(why));
  free(params);
  if (rc != 0)
    fail_msg("child: %s", why);
  assert_int_equal(out.created, 1);
  assert_int_equal(out.seed.ok, 1);
  assert_int_equal(out.seed.source, -2);
  assert_int_equal(out.seed.rung, 0);
  printf("double fail: ok=%d source=%d rung=%d stale_copy=%d msg=%s\n",
         out.fail.ok, out.fail.source, out.fail.rung, out.stale_copy_rc,
         out.fail.message);
  assert_int_equal(out.fail.ok, 0);
  assert_int_equal(out.fail.source, 0);
  assert_int_equal(out.fail.rung, 2);
  assert_int_equal(out.stale_copy_rc, 0);
  assert_int_equal(out.resume.ok, 1);
  assert_int_equal(out.resume.source, 0);
  assert_int_equal(out.resume.rung, 0);
  assert_true(fabs(out.resume.energy_h - out.seed.energy_h) <= kEnergyBound);
}

int main(int argc, char **argv) {
  if (argc != 3) {
    fprintf(stderr, "usage: %s RECOVERY_PARAMS_BIN MAXITER2_PARAMS_BIN\n",
            argv[0]);
    return 2;
  }
  g_recovery_params = argv[1];
  g_maxiter2_params = argv[2];
  const struct CMUnitTest tests[] = {
      cmocka_unit_test(test_rung0_distance_rejection),
      cmocka_unit_test(test_rung2_poisoned_warm_start_and_parked_slot),
      cmocka_unit_test(test_cold_start_failure_skips_rung2),
      cmocka_unit_test(test_rung2_failure_preserves_prior_store),
  };
  return cmocka_run_group_tests(tests, NULL, NULL);
}
