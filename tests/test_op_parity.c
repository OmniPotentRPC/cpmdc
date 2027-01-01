/**
 * Parity checks for the per-operation C ABI entry points:
 * one-shot wrappers (hessian, dipole, polarizability, stress),
 * session dipole and stress array calls, session topology reset,
 * ForceInput energy/gradient array calls, per-operation PotentialResult
 * writers, and per-operation result sizers.
 */
#define _POSIX_C_SOURCE 200809L
#include "cpmdc.h"
#include "schema/Potentials.capnp.h"
#include <capn.h>

#include <float.h>
#include <math.h>
#include <setjmp.h>
#include <stdarg.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <cmocka.h>

#define BOHR_TO_ANG 0.529177210903
#define CUTOFF_RY 50.0

enum { ATOMS = 3, N3 = 3 * ATOMS };

static const char *g_periodic = NULL;

static const double k_pos[N3] = {
    0.0, 0.7572, -0.4692, 0.05, -0.02, 0.1173, 0.0, -0.7572, -0.4692,
};
static const int k_z[ATOMS] = {1, 8, 1};

static const double k_h2_pos[6] = {0.0, 0.0, -0.37, 0.0, 0.0, 0.37};
static const int k_h2_z[2] = {1, 1};

static const double k_cell[9] = {12.0, 0.0, 0.0, 0.0, 12.0,
                                 0.0,  0.0, 0.0, 12.0};

static capn_text capn_str(const char *s) {
  capn_text t;
  t.str = s;
  t.len = s ? (int)strlen(s) : 0;
  t.seg = NULL;
  return t;
}

static size_t encode_isolated_params(double cutoff_ry, unsigned char *buf,
                                     size_t cap) {
  struct capn arena;
  capn_init_malloc(&arena);
  capn_ptr root = capn_root(&arena);
  CPMDParams_ptr ptr = new_CPMDParams(root.seg);
  struct CPMDParams view;
  memset(&view, 0, sizeof(view));
  view.functional = capn_str("BLYP");
  view.cutOffRy = cutoff_ry;
  view.multiplicity = 1;
  view.task = capn_str("gradient");
  write_CPMDParams(&view, ptr);
  assert_int_equal(capn_setp(capn_root(&arena), 0, ptr.p), 0);
  int64_t len = capn_write_mem(&arena, buf, cap, 0);
  capn_free(&arena);
  assert_true(len > 0);
  return (size_t)len;
}

static unsigned char *read_file(const char *path, size_t *size) {
  FILE *fp = fopen(path, "rb");
  long n;
  unsigned char *buf;
  assert_non_null(fp);
  assert_int_equal(fseek(fp, 0, SEEK_END), 0);
  n = ftell(fp);
  assert_true(n > 0);
  rewind(fp);
  buf = malloc((size_t)n);
  assert_non_null(buf);
  assert_int_equal(fread(buf, 1, (size_t)n, fp), (size_t)n);
  fclose(fp);
  *size = (size_t)n;
  return buf;
}

static size_t encode_step(const char *length_unit, const char *energy_unit,
                          const double *cell_ang, unsigned char *out,
                          size_t cap) {
  struct capn c;
  double scale = strcmp(length_unit, "bohr") == 0 ? 1.0 / BOHR_TO_ANG : 1.0;
  capn_init_malloc(&c);
  capn_ptr root = capn_root(&c);
  ForceInput_ptr fp = new_ForceInput(root.seg);
  struct ForceInput v;
  memset(&v, 0, sizeof(v));
  v.pos = capn_new_list64(root.seg, N3);
  v.atmnrs = capn_new_list32(root.seg, ATOMS);
  v.box = capn_new_list64(root.seg, cell_ang ? 9 : 0);
  for (int i = 0; i < N3; ++i)
    capn_set64(v.pos, i, capn_from_f64(k_pos[i] * scale));
  for (int i = 0; i < ATOMS; ++i)
    capn_set32(v.atmnrs, i, (uint32_t)k_z[i]);
  if (cell_ang) {
    for (int i = 0; i < 9; ++i)
      capn_set64(v.box, i, capn_from_f64(cell_ang[i] * scale));
  }
  v.lengthUnit = capn_str(length_unit);
  v.energyUnit = capn_str(energy_unit);
  write_ForceInput(&v, fp);
  assert_int_equal(capn_setp(root, 0, fp.p), 0);
  int len = capn_write_mem(&c, out, cap, 0);
  capn_free(&c);
  assert_true(len > 0);
  return (size_t)len;
}

static void open_result(struct capn *arena, const void *raw, size_t size,
                        struct PotentialResult *view) {
  PotentialResult_ptr pr;
  assert_int_equal(capn_init_mem(arena, raw, size, 0), 0);
  pr.p = capn_getp(capn_root(arena), 0, 1);
  read_PotentialResult(view, pr);
}

static void expect_failure(CPMDCResult r, const char *text,
                           CPMDCErrorCode code) {
  assert_int_equal(r.ok, 0);
  assert_true(r.energy_h == 0.0);
  assert_non_null(strstr(r.message, text));
  assert_string_equal(cpmdc_last_error(), r.message);
  assert_int_equal(cpmdc_last_error_code(), code);
}

static void test_reset_topology(void **state) {
  unsigned char p1[4096], p2[4096];
  size_t s1 = encode_isolated_params(CUTOFF_RY, p1, sizeof(p1));
  size_t s2 = encode_isolated_params(60.0, p2, sizeof(p2));
  CPMDCSession *session = cpmdc_session_create(p1, s1);
  (void)state;
  assert_non_null(session);

  assert_int_equal(cpmdc_session_reset_topology(NULL), -1);
  assert_non_null(strstr(cpmdc_last_error(), "null session"));
  assert_int_equal(cpmdc_last_error_code(), CPMDC_ERROR_INVALID_ARGUMENT);

  assert_int_equal(cpmdc_session_energy(session, ATOMS, k_pos, k_z).ok, 1);
  assert_int_equal(cpmdc_session_set_params(session, p2, s2), -1);
  assert_non_null(strstr(cpmdc_last_error(), "topology"));
  expect_failure(cpmdc_session_energy(session, 2, k_h2_pos, k_h2_z),
                 "topology change requires a new session",
                 CPMDC_ERROR_INVALID_ARGUMENT);

  assert_int_equal(cpmdc_session_reset_topology(session), 0);
  assert_string_equal(cpmdc_last_error(), "");
  assert_int_equal(cpmdc_session_set_params(session, p2, s2), 0);

  CPMDCResult h2 = cpmdc_session_energy(session, 2, k_h2_pos, k_h2_z);
  assert_int_equal(h2.ok, 1);
  assert_true(h2.energy_h > 0.0);

  expect_failure(cpmdc_session_energy(session, ATOMS, k_pos, k_z),
                 "topology change requires a new session",
                 CPMDC_ERROR_INVALID_ARGUMENT);

  assert_int_equal(cpmdc_session_reset_topology(session), 0);
  assert_int_equal(cpmdc_session_energy(session, ATOMS, k_pos, k_z).ok, 1);

  cpmdc_session_destroy(session);
}

static void test_session_dipole_and_stress(void **state) {
  unsigned char iso_params[4096];
  size_t iso_size = encode_isolated_params(CUTOFF_RY, iso_params,
                                           sizeof(iso_params));
  size_t per_size = 0;
  unsigned char *per_params = read_file(g_periodic, &per_size);
  CPMDCSession *iso = cpmdc_session_create(iso_params, iso_size);
  CPMDCSession *per = cpmdc_session_create(per_params, per_size);
  double dipole[3], dipole_ref[3];
  double stress[9], stress_ref[9];
  CPMDCStressTensor snap_stress;
  CPMDCDipole snap_dipole;
  (void)state;
  free(per_params);
  assert_non_null(iso);
  assert_non_null(per);

  unsetenv("CPMDC_TEST_FAULT");
  memset(dipole, 0xab, sizeof(dipole));
  memset(dipole_ref, 0xab, sizeof(dipole_ref));
  expect_failure(cpmdc_session_dipole(iso, ATOMS, k_pos, k_z, NULL, dipole),
                 "molecular dipole was not computed for this step",
                 CPMDC_ERROR_EVALUATION_FAILED);
  assert_memory_equal(dipole, dipole_ref, sizeof(dipole));

  memset(stress, 0xab, sizeof(stress));
  memset(stress_ref, 0xab, sizeof(stress_ref));
  expect_failure(cpmdc_session_stress(iso, ATOMS, k_pos, k_z, NULL, stress),
                 "stress tensor was not computed for this step",
                 CPMDC_ERROR_EVALUATION_FAILED);
  assert_memory_equal(stress, stress_ref, sizeof(stress));

  assert_int_equal(setenv("CPMDC_TEST_FAULT", "charge-snapshot", 1), 0);
  CPMDCResult rd = cpmdc_session_dipole(iso, ATOMS, k_pos, k_z, NULL, dipole);
  assert_int_equal(unsetenv("CPMDC_TEST_FAULT"), 0);
  assert_int_equal(rd.ok, 1);
  assert_int_equal(cpmdc_session_last_dipole(iso, &snap_dipole), 0);
  assert_int_equal(snap_dipole.valid, 1);
  for (int i = 0; i < 3; ++i)
    assert_true(dipole[i] == snap_dipole.values[i]);
  assert_true(fabs(dipole[0] - 0.11) <= 1e-12);
  assert_true(fabs(dipole[1] + 0.22) <= 1e-12);
  assert_true(fabs(dipole[2] - 0.33) <= 1e-12);

  CPMDCResult rs = cpmdc_session_stress(per, ATOMS, k_pos, k_z, k_cell, stress);
  assert_int_equal(rs.ok, 1);
  assert_int_equal(cpmdc_session_last_stress(per, &snap_stress), 0);
  assert_int_equal(snap_stress.valid, 1);
  for (int i = 0; i < 9; ++i) {
    assert_true(isfinite(stress[i]));
    assert_true(stress[i] == snap_stress.values[i]);
  }

  expect_failure(cpmdc_session_dipole(NULL, ATOMS, k_pos, k_z, NULL, dipole),
                 "null session", CPMDC_ERROR_INVALID_ARGUMENT);
  expect_failure(cpmdc_session_dipole(iso, ATOMS, k_pos, k_z, NULL, NULL),
                 "invalid arguments", CPMDC_ERROR_INVALID_ARGUMENT);
  expect_failure(cpmdc_session_stress(NULL, ATOMS, k_pos, k_z, k_cell, stress),
                 "null session", CPMDC_ERROR_INVALID_ARGUMENT);
  expect_failure(cpmdc_session_stress(per, 0, k_pos, k_z, k_cell, stress),
                 "invalid arguments", CPMDC_ERROR_INVALID_ARGUMENT);

  cpmdc_session_destroy(iso);
  cpmdc_session_destroy(per);
}

static void test_oneshot_property_wrappers(void **state) {
  unsigned char iso_params[4096];
  size_t iso_size = encode_isolated_params(CUTOFF_RY, iso_params,
                                           sizeof(iso_params));
  size_t per_size = 0;
  unsigned char *per_params = read_file(g_periodic, &per_size);
  CPMDCSession *iso = cpmdc_session_create(iso_params, iso_size);
  CPMDCSession *per = cpmdc_session_create(per_params, per_size);
  double h_one[N3 * N3], h_ses[N3 * N3];
  double a_one[9], a_ses[9];
  double d_one[3], d_ses[3];
  double s_one[9], s_ses[9];
  (void)state;
  assert_non_null(iso);
  assert_non_null(per);

  CPMDCResult rh_ses =
      cpmdc_session_hessian(iso, ATOMS, k_pos, k_z, NULL, h_ses);
  CPMDCResult rh_one =
      cpmdc_hessian(ATOMS, k_pos, k_z, NULL, iso_params, iso_size, h_one);
  assert_int_equal(rh_ses.ok, 1);
  assert_int_equal(rh_one.ok, 1);
  assert_true(rh_one.energy_h == rh_ses.energy_h);
  for (int i = 0; i < N3 * N3; ++i)
    assert_true(h_one[i] == h_ses[i]);

  CPMDCResult ra_ses =
      cpmdc_session_polarizability(iso, ATOMS, k_pos, k_z, NULL, a_ses);
  CPMDCResult ra_one = cpmdc_polarizability(ATOMS, k_pos, k_z, NULL, iso_params,
                                            iso_size, a_one);
  assert_int_equal(ra_ses.ok, 1);
  assert_int_equal(ra_one.ok, 1);
  assert_true(ra_one.energy_h == ra_ses.energy_h);
  for (int i = 0; i < 9; ++i)
    assert_true(a_one[i] == a_ses[i]);

  CPMDCResult rs_ses =
      cpmdc_session_stress(per, ATOMS, k_pos, k_z, k_cell, s_ses);
  CPMDCResult rs_one =
      cpmdc_stress(ATOMS, k_pos, k_z, k_cell, per_params, per_size, s_one);
  assert_int_equal(rs_ses.ok, 1);
  assert_int_equal(rs_one.ok, 1);
  assert_true(rs_one.energy_h == rs_ses.energy_h);
  for (int i = 0; i < 9; ++i)
    assert_true(s_one[i] == s_ses[i]);

  unsetenv("CPMDC_TEST_FAULT");
  expect_failure(
      cpmdc_dipole(ATOMS, k_pos, k_z, NULL, iso_params, iso_size, d_one),
      "molecular dipole was not computed for this step",
      CPMDC_ERROR_EVALUATION_FAILED);

  assert_int_equal(cpmdc_session_clear_result_cache(iso), 0);
  assert_int_equal(setenv("CPMDC_TEST_FAULT", "charge-snapshot", 1), 0);
  CPMDCResult rd_ses = cpmdc_session_dipole(iso, ATOMS, k_pos, k_z, NULL, d_ses);
  CPMDCResult rd_one =
      cpmdc_dipole(ATOMS, k_pos, k_z, NULL, iso_params, iso_size, d_one);
  assert_int_equal(unsetenv("CPMDC_TEST_FAULT"), 0);
  assert_int_equal(rd_ses.ok, 1);
  assert_int_equal(rd_one.ok, 1);
  assert_true(rd_one.energy_h == rd_ses.energy_h);
  for (int i = 0; i < 3; ++i)
    assert_true(d_one[i] == d_ses[i]);

  expect_failure(cpmdc_hessian(0, k_pos, k_z, NULL, iso_params, iso_size, h_one),
                 "invalid arguments", CPMDC_ERROR_INVALID_ARGUMENT);
  expect_failure(cpmdc_dipole(ATOMS, k_pos, k_z, NULL, NULL, 0, d_one),
                 "invalid arguments", CPMDC_ERROR_INVALID_ARGUMENT);
  expect_failure(
      cpmdc_polarizability(ATOMS, k_pos, k_z, NULL, iso_params, iso_size, NULL),
      "invalid arguments", CPMDC_ERROR_INVALID_ARGUMENT);
  expect_failure(cpmdc_stress(ATOMS, NULL, k_z, k_cell, per_params, per_size,
                              s_one),
                 "invalid arguments", CPMDC_ERROR_INVALID_ARGUMENT);

  free(per_params);
  cpmdc_session_destroy(iso);
  cpmdc_session_destroy(per);
}

static void test_session_calculate_energy_and_gradient(void **state) {
  unsigned char iso_params[4096];
  size_t iso_size = encode_isolated_params(CUTOFF_RY, iso_params,
                                           sizeof(iso_params));
  CPMDCSession *session = cpmdc_session_create(iso_params, iso_size);
  unsigned char step[4096];
  size_t step_size = encode_step("bohr", "hartree", NULL, step, sizeof(step));
  double forces[N3], gradient[N3];
  (void)state;
  assert_non_null(session);

  CPMDCResult re = cpmdc_session_calculate_energy(session, step, step_size);
  CPMDCResult rf =
      cpmdc_session_calculate_forces(session, step, step_size, forces, N3);
  CPMDCResult rg =
      cpmdc_session_calculate_gradient(session, step, step_size, gradient, N3);
  assert_int_equal(re.ok, 1);
  assert_int_equal(rf.ok, 1);
  assert_int_equal(rg.ok, 1);
  assert_true(re.energy_h == rf.energy_h);
  assert_true(rg.energy_h == rf.energy_h);
  for (int i = 0; i < N3; ++i)
    assert_true(gradient[i] == -forces[i]);

  expect_failure(cpmdc_session_calculate_energy(NULL, step, step_size),
                 "invalid arguments", CPMDC_ERROR_INVALID_ARGUMENT);
  expect_failure(
      cpmdc_session_calculate_gradient(session, step, step_size, NULL, N3),
      "invalid arguments", CPMDC_ERROR_INVALID_ARGUMENT);
  expect_failure(
      cpmdc_session_calculate_gradient(session, step, step_size, gradient,
                                       N3 - 1),
      "invalid ForceInput geometry", CPMDC_ERROR_EVALUATION_FAILED);

  cpmdc_session_destroy(session);
}

static void test_per_op_calculate_results_and_sizers(void **state) {
  unsigned char iso_params[4096];
  size_t iso_size = encode_isolated_params(CUTOFF_RY, iso_params,
                                           sizeof(iso_params));
  size_t per_size = 0;
  unsigned char *per_params = read_file(g_periodic, &per_size);
  CPMDCSession *iso = cpmdc_session_create(iso_params, iso_size);
  CPMDCSession *per = cpmdc_session_create(per_params, per_size);
  unsigned char step_iso[4096], step_per[4096];
  size_t step_iso_size =
      encode_step("angstrom", "ev", NULL, step_iso, sizeof(step_iso));
  size_t step_per_size =
      encode_step("angstrom", "ev", k_cell, step_per, sizeof(step_per));
  (void)state;
  free(per_params);
  assert_non_null(iso);
  assert_non_null(per);

  size_t base =
      cpmdc_potential_result_size_for_force_input(step_iso, step_iso_size);
  assert_true(base > 0);
  assert_int_equal(
      cpmdc_energy_result_size_for_force_input(step_iso, step_iso_size), base);
  assert_int_equal(
      cpmdc_forces_result_size_for_force_input(step_iso, step_iso_size), base);
  assert_int_equal(
      cpmdc_gradient_result_size_for_force_input(step_iso, step_iso_size),
      base);
  assert_int_equal(
      cpmdc_dipole_result_size_for_force_input(step_iso, step_iso_size), base);
  assert_int_equal(
      cpmdc_polarizability_result_size_for_force_input(step_iso, step_iso_size),
      base);
  assert_int_equal(
      cpmdc_stress_result_size_for_force_input(step_iso, step_iso_size), base);

  assert_int_equal(cpmdc_energy_result_size_for_force_input(NULL, 0), 0);
  assert_int_equal(cpmdc_forces_result_size_for_force_input(NULL, 0), 0);
  assert_int_equal(cpmdc_gradient_result_size_for_force_input(NULL, 0), 0);
  assert_int_equal(cpmdc_dipole_result_size_for_force_input(NULL, 0), 0);
  assert_int_equal(cpmdc_polarizability_result_size_for_force_input(NULL, 0),
                   0);
  assert_int_equal(cpmdc_stress_result_size_for_force_input(NULL, 0), 0);

  unsigned char *out = malloc(base);
  assert_non_null(out);
  size_t wrote = 0;
  struct capn arena;
  struct PotentialResult view;

  /* Too-small capacity writes required size and refuses without evaluating. */
  expect_failure(cpmdc_session_calculate_energy_result(iso, step_iso,
                                                       step_iso_size, NULL, 0,
                                                       &wrote),
                 "PotentialResult buffer too small",
                 CPMDC_ERROR_EVALUATION_FAILED);
  assert_int_equal(wrote, base);

  CPMDCResult re = cpmdc_session_calculate_energy_result(
      iso, step_iso, step_iso_size, out, base, &wrote);
  assert_int_equal(re.ok, 1);
  assert_true(wrote > 0 && wrote <= base);
  open_result(&arena, out, wrote, &view);
  double energy_ev = view.energy;
  assert_int_equal(capn_len(view.forces), N3);
  capn_free(&arena);

  CPMDCResult rf = cpmdc_session_calculate_forces_result(
      iso, step_iso, step_iso_size, out, base, &wrote);
  assert_int_equal(rf.ok, 1);
  open_result(&arena, out, wrote, &view);
  assert_true(view.energy == energy_ev);
  double f0 = capn_to_f64(capn_get64(view.forces, 0));
  capn_free(&arena);

  CPMDCResult rg = cpmdc_session_calculate_gradient_result(
      iso, step_iso, step_iso_size, out, base, &wrote);
  assert_int_equal(rg.ok, 1);
  open_result(&arena, out, wrote, &view);
  assert_true(view.energy == energy_ev);
  assert_int_equal(capn_len(view.gradient), N3);
  assert_true(capn_to_f64(capn_get64(view.gradient, 0)) == -f0);
  capn_free(&arena);

  unsetenv("CPMDC_TEST_FAULT");
  expect_failure(cpmdc_session_calculate_dipole_result(
                     iso, step_iso, step_iso_size, out, base, &wrote),
                 "molecular dipole was not computed for this step",
                 CPMDC_ERROR_EVALUATION_FAILED);
  expect_failure(cpmdc_session_calculate_stress_result(
                     iso, step_iso, step_iso_size, out, base, &wrote),
                 "stress tensor was not computed for this step",
                 CPMDC_ERROR_EVALUATION_FAILED);

  assert_int_equal(setenv("CPMDC_TEST_FAULT", "charge-snapshot", 1), 0);
  assert_int_equal(cpmdc_session_clear_result_cache(iso), 0);
  CPMDCResult rd = cpmdc_session_calculate_dipole_result(
      iso, step_iso, step_iso_size, out, base, &wrote);
  assert_int_equal(unsetenv("CPMDC_TEST_FAULT"), 0);
  assert_int_equal(rd.ok, 1);
  open_result(&arena, out, wrote, &view);
  assert_int_equal(capn_len(view.dipole), 3);
  assert_true(fabs(capn_to_f64(capn_get64(view.dipole, 0)) - 0.11) <= 1e-12);
  assert_true(fabs(capn_to_f64(capn_get64(view.dipole, 1)) + 0.22) <= 1e-12);
  assert_true(fabs(capn_to_f64(capn_get64(view.dipole, 2)) - 0.33) <= 1e-12);
  capn_free(&arena);

  size_t per_need =
      cpmdc_stress_result_size_for_force_input(step_per, step_per_size);
  unsigned char *per_out = malloc(per_need);
  assert_non_null(per_out);
  CPMDCResult rs = cpmdc_session_calculate_stress_result(
      per, step_per, step_per_size, per_out, per_need, &wrote);
  assert_int_equal(rs.ok, 1);
  open_result(&arena, per_out, wrote, &view);
  assert_int_equal(capn_len(view.stress), 9);
  for (int i = 0; i < 9; ++i)
    assert_true(isfinite(capn_to_f64(capn_get64(view.stress, i))));
  capn_free(&arena);

  free(out);
  free(per_out);
  cpmdc_session_destroy(iso);
  cpmdc_session_destroy(per);
}

int main(int argc, char **argv) {
  if (argc != 2) {
    fprintf(stderr, "usage: %s periodic_params.bin\n", argv[0]);
    return 2;
  }
  g_periodic = argv[1];
  const struct CMUnitTest tests[] = {
      cmocka_unit_test(test_reset_topology),
      cmocka_unit_test(test_session_dipole_and_stress),
      cmocka_unit_test(test_oneshot_property_wrappers),
      cmocka_unit_test(test_session_calculate_energy_and_gradient),
      cmocka_unit_test(test_per_op_calculate_results_and_sizers),
  };
  return cmocka_run_group_tests(tests, NULL, NULL);
}
