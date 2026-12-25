/**
 * The deck chooses the wavefunction optimiser, for the first pass of a
 * session too.
 *
 * Water without an optimiser keyword runs OpenCPMD's default DIIS from the
 * guess and from stored orbitals. A deck with ODIIS and PCG MINIMIZE runs
 * PCG MINIMIZE from the guess and ODIIS from stored orbitals. The guess is
 * the start of the first call, and of a call whose geometry is beyond
 * CPMDC_WARM_RMSD of the stored one. Both decks reach the same energies.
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

/* Where the last SCF started: 0 the stored orbitals, -1 the guess because
 * they lie beyond CPMDC_WARM_RMSD, -2 the guess because nothing is stored. */
int cpmdc_embed_last_warm_source(void);

enum { kAtoms = 3, kCalls = 4 };

static const char *g_default_params = NULL;
static const char *g_both_params = NULL;

static const int kZ[kAtoms] = {8, 1, 1};
static const double kWater[3 * kAtoms] = {0.0, 0.0,    0.1173, 0.0, 0.7572,
                                          -0.4692, 0.0, -0.7572, -0.4692};
/* The oxygen moves by this much along z between two calls, in Angstrom. */
static const double kStep = 0.01;

/* Every SCF stops when the largest component of the orbital gradient is
 * below 1e-5. The error of the energy is of second order in that gradient:
 * 2e-8 Hartree for this water, against the same SCF taken to 1e-7. */
static const double kEnergyBound = 1.0e-6;

struct call_out {
  int ok;
  int source;
  double energy_h;
  char optimiser[32];
  char message[256];
};

struct run_out {
  int created;
  char message[256];
  struct call_out call[kCalls];
};

struct run_ctx {
  const unsigned char *params;
  size_t params_size;
};

static void evaluate(CPMDCSession *session, int step, struct call_out *o) {
  CPMDCWavefunctionOptimiser optimiser;
  double pos[3 * kAtoms];
  double grad[3 * kAtoms];
  memcpy(pos, kWater, sizeof(pos));
  pos[2] += kStep * (double)step;
  CPMDCResult r = cpmdc_session_energy_gradient(session, kAtoms, pos, kZ, grad);
  o->ok = r.ok;
  o->energy_h = r.energy_h;
  o->source = cpmdc_embed_last_warm_source();
  snprintf(o->message, sizeof(o->message), "%s", r.message);
  memset(&optimiser, 0, sizeof(optimiser));
  if (cpmdc_session_last_wavefunction_optimiser(session, &optimiser) == 0)
    snprintf(o->optimiser, sizeof(o->optimiser), "%s", optimiser.name);
}

/* First call, a near one, one kept from the stored orbitals, and a near one
 * of a second session. */
static void run_calls(void *vctx, void *vout) {
  const struct run_ctx *ctx = (const struct run_ctx *)vctx;
  struct run_out *o = (struct run_out *)vout;
  CPMDCSession *first = cpmdc_session_create(ctx->params, ctx->params_size);
  if (!first) {
    snprintf(o->message, sizeof(o->message), "%s", cpmdc_last_error());
    return;
  }
  evaluate(first, 0, &o->call[0]);
  evaluate(first, 1, &o->call[1]);
  setenv("CPMDC_WARM_RMSD", "0", 1);
  evaluate(first, 2, &o->call[2]);
  unsetenv("CPMDC_WARM_RMSD");
  CPMDCSession *second = cpmdc_session_create(ctx->params, ctx->params_size);
  if (!second) {
    snprintf(o->message, sizeof(o->message), "%s", cpmdc_last_error());
    cpmdc_session_destroy(first);
    return;
  }
  o->created = 1;
  evaluate(second, 3, &o->call[3]);
  cpmdc_session_destroy(second);
  cpmdc_session_destroy(first);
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

static struct run_out run_deck(const char *path) {
  struct run_ctx ctx;
  struct run_out out;
  char why[256];
  unsigned char *params = read_file(path, &ctx.params_size);
  assert_non_null(params);
  ctx.params = params;
  int rc = run_setup_child(run_calls, &ctx, &out, sizeof(out), why, sizeof(why));
  free(params);
  if (rc != 0)
    fail_msg("child: %s", why);
  if (!out.created)
    fail_msg("session: %s", out.message);
  for (int i = 0; i < kCalls; ++i) {
    printf("call %d: %.10f Hartree, %s, source %d\n", i, out.call[i].energy_h,
           out.call[i].optimiser, out.call[i].source);
    if (!out.call[i].ok)
      fail_msg("call %d: %s", i, out.call[i].message);
  }
  assert_int_equal(out.call[0].source, -2);
  assert_int_equal(out.call[1].source, 0);
  assert_int_equal(out.call[2].source, -1);
  assert_int_equal(out.call[3].source, 0);
  return out;
}

static void test_optimiser_of_every_pass(void **state) {
  (void)state;
  struct run_out plain = run_deck(g_default_params);
  struct run_out both = run_deck(g_both_params);
  for (int i = 0; i < kCalls; ++i)
    assert_string_equal(plain.call[i].optimiser, "DIIS");
  assert_string_equal(both.call[0].optimiser, "PCG MINIMIZE");
  assert_string_equal(both.call[1].optimiser, "ODIIS");
  assert_string_equal(both.call[2].optimiser, "PCG MINIMIZE");
  assert_string_equal(both.call[3].optimiser, "ODIIS");
  for (int i = 0; i < kCalls; ++i)
    assert_true(fabs(plain.call[i].energy_h - both.call[i].energy_h) <=
                kEnergyBound);
}

int main(int argc, char **argv) {
  if (argc != 3) {
    fprintf(stderr, "usage: %s DEFAULT_PARAMS_BIN BOTH_PARAMS_BIN\n", argv[0]);
    return 2;
  }
  g_default_params = argv[1];
  g_both_params = argv[2];
  const struct CMUnitTest tests[] = {
      cmocka_unit_test(test_optimiser_of_every_pass),
  };
  return cmocka_run_group_tests(tests, NULL, NULL);
}
