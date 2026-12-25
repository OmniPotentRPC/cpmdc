/**
 * K points: a second setup in one process, and an ODIIS pass that runs out.
 *
 * A hydrogen molecule on a 2x2x2 mesh of k points, in cells of 4.0 and 4.4
 * Angstrom. The second setup of a process returns the energy and the forces
 * of a fresh process. An ODIIS pass that stops at MAXITER continues with PCG,
 * because OpenCPMD has no line search for k points, and reaches the energy of
 * the pass that converges.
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

enum { kAtoms = 2, kDecks = 2 };

static const int kZ[kAtoms] = {1, 1};
static const double kPos[3 * kAtoms] = {1.6, 2.0, 2.0, 2.4, 2.0, 2.0};

/* Both processes run the same SCF from the same guess. The bound is that of
 * the setups at the Gamma point in test_embed_teardown.c. */
static const double kSetupBound = 1.0e-8;

struct deck {
  unsigned char *data;
  size_t size;
};

struct call_out {
  int ok;
  double energy_h;
  double grad[3 * kAtoms];
  char optimiser[32];
  char message[256];
};

struct run_out {
  struct call_out call[kDecks];
};

struct run_ctx {
  int count;
  const struct deck *deck[kDecks];
};

static struct deck g_small, g_wide, g_short;

/* One session for each deck, one after the other. */
static void run_decks(void *vctx, void *vout) {
  const struct run_ctx *ctx = (const struct run_ctx *)vctx;
  struct run_out *out = (struct run_out *)vout;
  for (int i = 0; i < ctx->count; ++i) {
    struct call_out *o = &out->call[i];
    CPMDCWavefunctionOptimiser optimiser;
    CPMDCSession *session =
        cpmdc_session_create(ctx->deck[i]->data, ctx->deck[i]->size);
    if (!session) {
      snprintf(o->message, sizeof(o->message), "%s", cpmdc_last_error());
      return;
    }
    CPMDCResult r =
        cpmdc_session_energy_gradient(session, kAtoms, kPos, kZ, o->grad);
    o->ok = r.ok;
    o->energy_h = r.energy_h;
    snprintf(o->message, sizeof(o->message), "%s", r.message);
    memset(&optimiser, 0, sizeof(optimiser));
    if (cpmdc_session_last_wavefunction_optimiser(session, &optimiser) == 0)
      snprintf(o->optimiser, sizeof(o->optimiser), "%s", optimiser.name);
    cpmdc_session_destroy(session);
  }
}

static struct run_out run(int count, const struct deck *a,
                          const struct deck *b) {
  struct run_ctx ctx = {count, {a, b}};
  struct run_out out;
  RUN_SETUP_CHILD(run_decks, &ctx, &out);
  for (int i = 0; i < count; ++i) {
    printf("setup %d of %d: %.10f Hartree, %s\n", i + 1, count,
           out.call[i].energy_h, out.call[i].optimiser);
    if (!out.call[i].ok)
      fail_msg("setup %d of %d: %s", i + 1, count, out.call[i].message);
  }
  return out;
}

static void test_second_setup_matches_a_fresh_process(void **state) {
  (void)state;
  struct run_out fresh = run(1, &g_wide, NULL);
  struct run_out both = run(2, &g_small, &g_wide);
  /* The two cells differ by far more than the bound, so a second setup that
   * hands back the first result does not pass. */
  assert_true(fabs(both.call[0].energy_h - fresh.call[0].energy_h) >
              100.0 * kSetupBound);
  assert_true(fabs(both.call[1].energy_h - fresh.call[0].energy_h) <=
              kSetupBound);
  for (int i = 0; i < 3 * kAtoms; ++i)
    assert_true(fabs(both.call[1].grad[i] - fresh.call[0].grad[i]) <=
                kSetupBound);
}

static void test_unconverged_odiis_continues_with_pcg(void **state) {
  (void)state;
  struct run_out converged = run(1, &g_small, NULL);
  struct run_out continued = run(1, &g_short, NULL);
  assert_string_equal(converged.call[0].optimiser, "DIIS");
  assert_string_equal(continued.call[0].optimiser, "PCG");
  assert_true(fabs(continued.call[0].energy_h - converged.call[0].energy_h) <=
              kSetupBound);
}

static struct deck read_deck(const char *path) {
  struct deck d = {NULL, 0};
  FILE *fp = fopen(path, "rb");
  if (!fp)
    return d;
  if (fseek(fp, 0, SEEK_END) == 0) {
    long n = ftell(fp);
    rewind(fp);
    d.data = n > 0 ? (unsigned char *)malloc((size_t)n) : NULL;
    d.size = d.data ? (size_t)n : 0;
    if (d.data && fread(d.data, 1, d.size, fp) != d.size) {
      free(d.data);
      d.data = NULL;
    }
  }
  fclose(fp);
  return d;
}

int main(int argc, char **argv) {
  if (argc != 4) {
    fprintf(stderr,
            "usage: %s SMALL_PARAMS_BIN WIDE_PARAMS_BIN SHORT_PARAMS_BIN\n",
            argv[0]);
    return 2;
  }
  g_small = read_deck(argv[1]);
  g_wide = read_deck(argv[2]);
  g_short = read_deck(argv[3]);
  if (!g_small.data || !g_wide.data || !g_short.data) {
    fprintf(stderr, "cannot read %s, %s or %s\n", argv[1], argv[2], argv[3]);
    return 2;
  }
  const struct CMUnitTest tests[] = {
      cmocka_unit_test(test_second_setup_matches_a_fresh_process),
      cmocka_unit_test(test_unconverged_odiis_continues_with_pcg),
  };
  int rc = cmocka_run_group_tests(tests, NULL, NULL);
  free(g_small.data);
  free(g_wide.data);
  free(g_short.data);
  return rc;
}
