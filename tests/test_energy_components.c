/**
 * In-process ener_com snapshot via cpmdc_last_energy_components().
 * Reference PEF (default build): valid + etot == energy_h.
 * Live OpenCPMD (CPMDC_HAS_CPMD): also requires a non-total DFT/PP term non-zero.
 */
#include "cpmdc.h"
#include "cpmdc_embed_image.h"

#include <math.h>
#include <setjmp.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <setjmp.h>
#include <stdarg.h>
#include <cmocka.h>

static const char *g_params = NULL;
static const char *g_step = NULL;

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

static void test_last_energy_components_after_eval(void **state) {
  (void)state;
  size_t params_size = 0;
  size_t step_size = 0;
  unsigned char *params = read_file(g_params, &params_size);
  unsigned char *step = read_file(g_step, &step_size);
  assert_non_null(params);
  assert_non_null(step);

  CPMDCEnergyComponents before;
  memset(&before, 0, sizeof(before));
  /* May be -1 before any successful eval in a fresh process. */
  (void)cpmdc_last_energy_components(&before);

  CPMDCSession *session = cpmdc_session_create(params, params_size);
  assert_non_null(session);

  size_t need = cpmdc_potential_result_size_for_force_input(step, step_size);
  assert_true(need > 0);
  unsigned char *result_buf = (unsigned char *)malloc(need);
  assert_non_null(result_buf);
  size_t wrote = 0;
  CPMDCResult r = cpmdc_session_calculate_result(session, step, step_size,
                                                 result_buf, need, &wrote);
  assert_int_equal(r.ok, 1);
  assert_true(isfinite(r.energy_h));

  CPMDCEnergyComponents c;
  memset(&c, 0, sizeof(c));
  assert_int_equal(cpmdc_last_energy_components(&c), 0);
  assert_int_equal(c.valid, 1);
  assert_true(isfinite(c.etot));
  assert_true(fabs(c.etot - r.energy_h) < 1e-12);

  /* At least one non-total field is finite (always); live embed also non-zero PP/XC. */
  assert_true(isfinite(c.ekin) && isfinite(c.exc) && isfinite(c.eht) &&
              isfinite(c.epseu) && isfinite(c.enl));
#if defined(CPMDC_HAS_CPMD)
  double non_total = fabs(c.ekin) + fabs(c.exc) + fabs(c.eht) + fabs(c.epseu) +
                     fabs(c.enl) + fabs(c.ehii) + fabs(c.esr);
  assert_true(non_total > 1e-8);
  printf("live_ener_com etot=%.12f ekin=%.12f exc=%.12f eht=%.12f epseu=%.12f "
         "enl=%.12f\n",
         c.etot, c.ekin, c.exc, c.eht, c.epseu, c.enl);
#else
  printf("ref_pef_ener_com etot=%.12f (components zero except etot)\n", c.etot);
#endif

  /* Second eval is consistent (same geometry). */
  CPMDCResult r2 = cpmdc_session_calculate_result(session, step, step_size,
                                                  result_buf, need, &wrote);
  assert_int_equal(r2.ok, 1);
  CPMDCEnergyComponents c2;
  assert_int_equal(cpmdc_last_energy_components(&c2), 0);
  assert_true(fabs(c2.etot - c.etot) < 1e-10);

  free(result_buf);
  cpmdc_session_destroy(session);
  free(params);
  free(step);
  cpmdc_finalize();
}

#ifndef CPMDC_HAS_CPMD
int cpmdc_embed_init(void);
int cpmdc_embed_set_config(const char *functional, int functional_len,
                           double cutoff_ry, int charge, int multiplicity,
                           const char *input_deck, int input_deck_len,
                           const char *cpmd_root, int cpmd_root_len,
                           CPMDCEmbedImage *image);
int cpmdc_embed_energy_grad(int n_atoms, const double *positions_ang,
                            const int *atomic_numbers, const double *cell_ang,
                            int has_cell, double *energy_h, double *grad_h_bohr,
                            int n_external,
                            const double *external_positions_ang,
                            const double *external_charges_e,
                            const double *external_widths_ang,
                            double *external_forces_h_bohr,
                            CPMDCEmbedImage *image);

static void test_two_images_keep_distinct_energies(void **state) {
  (void)state;
  CPMDCEmbedImage first;
  CPMDCEmbedImage second;
  double pos_first[3] = {0.2, 0.0, 0.0};
  double pos_second[3] = {1.5, 0.3, -0.4};
  int z[1] = {14};
  double cell[9] = {0};
  double energy_first = 0.0;
  double energy_second = 0.0;
  double grad_first[3] = {0};
  double grad_second[3] = {0};
  memset(&first, 0, sizeof(first));
  memset(&second, 0, sizeof(second));
  assert_int_not_equal(cpmdc_embed_init(), 0);
  assert_int_not_equal(
      cpmdc_embed_energy_grad(1, pos_first, z, cell, 0, &energy_first,
                              grad_first, 0, NULL, NULL, NULL, NULL, &first),
      0);
  assert_int_not_equal(
      cpmdc_embed_energy_grad(1, pos_second, z, cell, 0, &energy_second,
                              grad_second, 0, NULL, NULL, NULL, NULL, &second),
      0);
  assert_int_equal(first.energy.valid, 1);
  assert_int_equal(second.energy.valid, 1);
  assert_true(fabs(first.energy.etot - energy_first) < 1e-12);
  assert_true(fabs(second.energy.etot - energy_second) < 1e-12);
  assert_true(fabs(first.energy.etot - second.energy.etot) > 1e-8);
}

static void test_two_images_keep_distinct_cutoffs(void **state) {
  (void)state;
  CPMDCEmbedImage low;
  CPMDCEmbedImage high;
  double pos[3] = {0.4, 0.1, 0.0};
  int z[1] = {14};
  double cell[9] = {0};
  double energy_low = 0.0;
  double energy_high = 0.0;
  double grad[3] = {0};
  memset(&low, 0, sizeof(low));
  memset(&high, 0, sizeof(high));
  assert_int_not_equal(cpmdc_embed_init(), 0);
  assert_int_not_equal(
      cpmdc_embed_set_config("BLYP", 4, 70.0, 0, 1, "", 0, "", 0, &low), 0);
  assert_int_not_equal(
      cpmdc_embed_set_config("BLYP", 4, 140.0, 0, 1, "", 0, "", 0, &high), 0);
  assert_int_not_equal(
      cpmdc_embed_energy_grad(1, pos, z, cell, 0, &energy_low, grad, 0, NULL,
                              NULL, NULL, NULL, &low),
      0);
  assert_int_not_equal(
      cpmdc_embed_energy_grad(1, pos, z, cell, 0, &energy_high, grad, 0, NULL,
                              NULL, NULL, NULL, &high),
      0);
  assert_true(fabs(low.energy.etot - energy_low) < 1e-12);
  assert_true(fabs(high.energy.etot - energy_high) < 1e-12);
  assert_true(fabs(energy_low - energy_high) > 1e-8);
}
#endif

int main(int argc, char **argv) {
  if (argc < 3) {
    fprintf(stderr, "usage: %s params.bin force_input.bin\n", argv[0]);
    return 1;
  }
  g_params = argv[1];
  g_step = argv[2];
  const struct CMUnitTest tests[] = {
      cmocka_unit_test(test_last_energy_components_after_eval),
#ifndef CPMDC_HAS_CPMD
      cmocka_unit_test(test_two_images_keep_distinct_energies),
      cmocka_unit_test(test_two_images_keep_distinct_cutoffs),
#endif
  };
  return cmocka_run_group_tests(tests, NULL, NULL);
}
