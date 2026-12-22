/**
 * Hessian and polarizability of the reference evaluator, through the array
 * calls and through PotentialResult.
 *
 * The reference energy is a harmonic well about the origin,
 * E = 1/2 k sum_i Z_i |r_i|^2 with k = 1e-3 * cutoff / 70 Hartree/Bohr^2,
 * and each atom carries an isotropic polarizability of 0.20 Z_i Bohr^3, whose
 * induction energy in the field of the external charges is
 * -1/2 alpha |E|^2. Both derivatives of the bare well are closed forms. With
 * external charges the Hessian is compared with central differences of the
 * gradient, and the polarizability with the energy in a uniform field.
 */
#define _POSIX_C_SOURCE 200809L
#include "cpmdc.h"
#include "schema/Potentials.capnp.h"
#include <capn.h>

#include <float.h>
#include <limits.h>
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
#define HARTREE_TO_EV 27.211386245988
#define CUTOFF_RY 50.0

enum { ATOMS = 3, N3 = 3 * ATOMS };

static const char *g_periodic = NULL;

/* The species are interleaved, so an evaluator that sorts atoms by species
 * has to put the blocks back into the caller's order. */
static const double k_pos[N3] = {
    0.0, 0.7572, -0.4692, 0.05, -0.02, 0.1173, 0.0, -0.7572, -0.4692,
};
static const int k_z[ATOMS] = {1, 8, 1};

static const double k_charge_pos[6] = {3.0, 0.2, -0.1, 0.1, 0.9, -0.5};
static const double k_charge[2] = {0.7, -0.4};
static const double k_charge_width[2] = {0.30, 0.50};

static double well(void) { return 1.0e-3 * CUTOFF_RY / 70.0; }

static double alpha_total(void) {
  double sum = 0.0;
  for (int i = 0; i < ATOMS; ++i)
    sum += 0.20 * k_z[i];
  return sum;
}

static capn_text capn_str(const char *s) {
  capn_text t;
  t.str = s;
  t.len = s ? (int)strlen(s) : 0;
  t.seg = NULL;
  return t;
}

/* A BLYP deck without a cell, which the evaluator treats as isolated. */
static CPMDCSession *open_session(int prop_polarizability) {
  struct capn arena;
  uint8_t buf[8192];
  capn_init_malloc(&arena);
  capn_ptr root = capn_root(&arena);
  CPMDParams_ptr ptr = new_CPMDParams(root.seg);
  struct CPMDParams view;
  memset(&view, 0, sizeof(view));
  view.functional = capn_str("BLYP");
  view.cutOffRy = CUTOFF_RY;
  view.multiplicity = 1;
  view.task = capn_str("gradient");
  if (prop_polarizability) {
    CPMDInputSection_list secs = new_CPMDInputSection_list(root.seg, 1);
    CPMDPropSection_ptr pp = new_CPMDPropSection(root.seg);
    struct CPMDPropSection prop;
    struct CPMDInputSection sec;
    memset(&prop, 0, sizeof(prop));
    prop.polarizability = 1;
    write_CPMDPropSection(&prop, pp);
    memset(&sec, 0, sizeof(sec));
    sec.which = CPMDInputSection_propParams;
    sec.propParams = pp;
    set_CPMDInputSection(&sec, secs, 0);
    view.inputSections = secs;
  }
  write_CPMDParams(&view, ptr);
  assert_int_equal(capn_setp(capn_root(&arena), 0, ptr.p), 0);
  int64_t len = capn_write_mem(&arena, buf, sizeof(buf), 0);
  capn_free(&arena);
  assert_true(len > 0);
  CPMDCSession *session = cpmdc_session_create(buf, (size_t)len);
  if (!session)
    print_error("%s\n", cpmdc_last_error());
  assert_non_null(session);
  return session;
}

static size_t encode_step(const char *length_unit, const char *energy_unit,
                          unsigned char *out, size_t cap) {
  struct capn c;
  double scale = strcmp(length_unit, "bohr") == 0 ? 1.0 / BOHR_TO_ANG : 1.0;
  capn_init_malloc(&c);
  capn_ptr root = capn_root(&c);
  ForceInput_ptr fp = new_ForceInput(root.seg);
  struct ForceInput v;
  memset(&v, 0, sizeof(v));
  v.pos = capn_new_list64(root.seg, N3);
  v.atmnrs = capn_new_list32(root.seg, ATOMS);
  v.box = capn_new_list64(root.seg, 0);
  for (int i = 0; i < N3; ++i)
    capn_set64(v.pos, i, capn_from_f64(k_pos[i] * scale));
  for (int i = 0; i < ATOMS; ++i)
    capn_set32(v.atmnrs, i, (uint32_t)k_z[i]);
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

static void test_hessian_of_the_well(void **state) {
  CPMDCSession *session = open_session(0);
  double h[N3 * N3];
  double cell[9] = {12.0, 0.0, 0.0, 0.0, 13.0, 0.0, 0.0, 0.0, 14.0};
  (void)state;
  for (int with_cell = 0; with_cell < 2; ++with_cell) {
    CPMDCResult plain;
    double grad[N3];
    for (int i = 0; i < N3 * N3; ++i)
      h[i] = NAN;
    CPMDCResult r = cpmdc_session_hessian(session, ATOMS, k_pos, k_z,
                                          with_cell ? cell : NULL, h);
    assert_int_equal(r.ok, 1);
    assert_int_equal(cpmdc_last_error_code(), CPMDC_ERROR_NONE);
    for (int i = 0; i < N3; ++i) {
      for (int j = 0; j < N3; ++j) {
        double want = i == j ? well() * k_z[i / 3] : 0.0;
        assert_true(fabs(h[i * N3 + j] - want) <= 2.0 * DBL_EPSILON * want);
      }
    }
    if (!with_cell) {
      /* The same step without the request gives the same energy. */
      assert_int_equal(cpmdc_session_clear_result_cache(session), 0);
      plain = cpmdc_session_energy_gradient(session, ATOMS, k_pos, k_z, grad);
      assert_int_equal(plain.ok, 1);
      assert_true(plain.energy_h == r.energy_h);
    }
  }
  cpmdc_session_destroy(session);
}

/* Largest |component| of the gradient and the central difference of every
 * component against coordinate `c`, in Hartree/Bohr^2. */
static double difference_column(CPMDCSession *session, int c, double step_ang,
                                double column[N3]) {
  double pos[N3];
  double plus[N3];
  double minus[N3];
  double largest = 0.0;
  memcpy(pos, k_pos, sizeof(pos));
  pos[c] = k_pos[c] + step_ang;
  assert_int_equal(
      cpmdc_session_energy_gradient(session, ATOMS, pos, k_z, plus).ok, 1);
  pos[c] = k_pos[c] - step_ang;
  assert_int_equal(
      cpmdc_session_energy_gradient(session, ATOMS, pos, k_z, minus).ok, 1);
  for (int i = 0; i < N3; ++i) {
    column[i] = (plus[i] - minus[i]) / (2.0 * step_ang / BOHR_TO_ANG);
    largest = fmax(largest, fmax(fabs(plus[i]), fabs(minus[i])));
  }
  return largest;
}

static void compare_with_differences(CPMDCSession *session) {
  const double step = 2.0e-3;
  double h[N3 * N3];
  double coupling = 0.0;
  double loosest = 0.0;
  for (int i = 0; i < N3 * N3; ++i)
    h[i] = NAN;
  assert_int_equal(
      cpmdc_session_hessian(session, ATOMS, k_pos, k_z, NULL, h).ok, 1);
  for (int j = 0; j < N3; ++j) {
    double coarse[N3];
    double fine[N3];
    double largest = difference_column(session, j, step, coarse);
    (void)difference_column(session, j, 0.5 * step, fine);
    for (int i = 0; i < N3; ++i) {
      double got = h[i * N3 + j];
      /* A central difference is off by c h^2 + O(h^4), so the finer one is
       * off by a third of the change from the coarser one. The factor 2
       * holds the h^4 term. The rest is the rounding of a gradient, a sum
       * of a few terms no larger than 32 times the result. */
      double truncation = 2.0 / 3.0 * fabs(coarse[i] - fine[i]);
      double rounding =
          32.0 * DBL_EPSILON * largest / (0.5 * step / BOHR_TO_ANG);
      if (fabs(got - fine[i]) > truncation + rounding)
        print_error("H(%d,%d) = %.12e, differences %.12e, allowed %.3e\n", i, j,
                    got, fine[i], truncation + rounding);
      assert_true(fabs(got - fine[i]) <= truncation + rounding);
      assert_true(got == h[j * N3 + i]);
      loosest = fmax(loosest, truncation + rounding);
      if (i != j)
        coupling = fmax(coupling, fabs(got));
    }
  }
  printf("coupling %.3e, loosest bound %.3e\n", coupling, loosest);
  /* Without the charges no element off the diagonal is left, so the bounds
   * above have to resolve the largest one. */
  assert_true(coupling > 100.0 * loosest);
}

static void test_hessian_in_external_charges(void **state) {
  CPMDCSession *session = open_session(0);
  (void)state;
  assert_int_equal(cpmdc_session_set_external_charges(session, 2, k_charge_pos,
                                                      k_charge, k_charge_width),
                   0);
  compare_with_differences(session);
  /* A charge on an atom: the kernel has a series there. */
  double on_atom[6];
  memcpy(on_atom, k_charge_pos, sizeof(on_atom));
  memcpy(on_atom + 3, k_pos + 3, 3 * sizeof(double));
  assert_int_equal(cpmdc_session_set_external_charges(session, 2, on_atom,
                                                      k_charge, k_charge_width),
                   0);
  compare_with_differences(session);
  cpmdc_session_destroy(session);
}

static void test_polarizability_closed_form(void **state) {
  CPMDCSession *session = open_session(0);
  double alpha[9];
  CPMDCPropertySnapshot prop;
  (void)state;
  for (int i = 0; i < 9; ++i)
    alpha[i] = NAN;
  CPMDCResult r = cpmdc_session_polarizability(session, ATOMS, k_pos, k_z, NULL,
                                               alpha);
  assert_int_equal(r.ok, 1);
  assert_int_equal(cpmdc_session_last_property_snapshot(session, &prop), 0);
  assert_int_equal(prop.polarizability_count, 9);
  for (int i = 0; i < 9; ++i) {
    double want = i % 4 == 0 ? alpha_total() : 0.0;
    assert_true(fabs(alpha[i] - want) <= 4.0 * DBL_EPSILON * want);
    assert_true(prop.polarizability[i] == alpha[i]);
  }
  cpmdc_session_destroy(session);
}

/* Two opposite charges far away on one axis make a uniform field F. The
 * reference evaluator has no permanent dipole, so E(F) - E(0) is
 * -1/2 F alpha F. */
static void test_polarizability_is_the_energy_curvature_in_a_field(
    void **state) {
  CPMDCSession *session = open_session(0);
  const double distance = 1.0e4;
  const double field = 0.01;
  double alpha[9];
  (void)state;
  double bare = cpmdc_session_energy(session, ATOMS, k_pos, k_z).energy_h;
  assert_int_equal(cpmdc_session_polarizability(session, ATOMS, k_pos, k_z,
                                                NULL, alpha)
                       .ok,
                   1);
  for (int axis = 0; axis < 3; ++axis) {
    double pos[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double r = distance / BOHR_TO_ANG;
    double q[2] = {0.5 * field * r * r, -0.5 * field * r * r};
    double width[2] = {0.30, 0.30};
    pos[axis] = -distance;
    pos[3 + axis] = distance;
    assert_int_equal(
        cpmdc_session_set_external_charges(session, 2, pos, q, width), 0);
    CPMDCResult step = cpmdc_session_energy(session, ATOMS, k_pos, k_z);
    assert_int_equal(step.ok, 1);
    double got = -2.0 * (step.energy_h - bare) / (field * field);
    /* The field of the pair at distance s from the centre is F to
     * 3 (s / R)^2, its square to twice that. */
    double off_centre = 6.0 / (distance * distance);
    double rounding = 8.0 * DBL_EPSILON * fabs(bare) / (field * field);
    assert_true(fabs(got - alpha[4 * axis]) <=
                (off_centre + 16.0 * DBL_EPSILON) * got + rounding);
  }
  cpmdc_session_destroy(session);
}

static void test_counts_say_what_was_computed(void **state) {
  CPMDCSession *session = open_session(0);
  CPMDCPropertySnapshot prop;
  double alpha[9];
  double moved[N3];
  (void)state;
  assert_int_equal(cpmdc_session_energy(session, ATOMS, k_pos, k_z).ok, 1);
  assert_int_equal(cpmdc_session_last_property_snapshot(session, &prop), 0);
  assert_int_equal(prop.polarizability_count, 0);
  /* The stored step has no polarizability, so this one evaluates. */
  assert_int_equal(cpmdc_session_polarizability(session, ATOMS, k_pos, k_z,
                                                NULL, alpha)
                       .ok,
                   1);
  assert_int_equal(cpmdc_session_last_result_reused(session), 0);
  assert_true(alpha[0] > 0.0);
  /* A repeat of that step keeps it. */
  alpha[0] = 0.0;
  assert_int_equal(cpmdc_session_polarizability(session, ATOMS, k_pos, k_z,
                                                NULL, alpha)
                       .ok,
                   1);
  assert_int_equal(cpmdc_session_last_result_reused(session), 1);
  assert_true(alpha[0] > 0.0);
  memcpy(moved, k_pos, sizeof(moved));
  moved[0] += 0.1;
  assert_int_equal(cpmdc_session_energy(session, ATOMS, moved, k_z).ok, 1);
  assert_int_equal(cpmdc_session_last_property_snapshot(session, &prop), 0);
  assert_int_equal(prop.polarizability_count, 0);
  for (int i = 0; i < 9; ++i)
    assert_true(prop.polarizability[i] == 0.0);
  cpmdc_session_destroy(session);
}

static void test_prop_section_asks_for_every_step(void **state) {
  CPMDCSession *session = open_session(1);
  CPMDCPropertySnapshot prop;
  double moved[N3];
  (void)state;
  memcpy(moved, k_pos, sizeof(moved));
  for (int step = 0; step < 2; ++step) {
    moved[2] += 0.05 * step;
    assert_int_equal(cpmdc_session_energy(session, ATOMS, moved, k_z).ok, 1);
    assert_int_equal(cpmdc_session_last_property_snapshot(session, &prop), 0);
    assert_int_equal(prop.polarizability_count, 9);
    assert_true(fabs(prop.polarizability[0] - alpha_total()) <=
                4.0 * DBL_EPSILON * alpha_total());
  }
  cpmdc_session_destroy(session);
}

static void test_results_carry_the_requested_units(void **state) {
  static const struct {
    const char *length;
    const char *energy;
    double ang;
    double hartree;
  } units[] = {
      {"angstrom", "ev", 1.0, HARTREE_TO_EV},
      {"bohr", "hartree", BOHR_TO_ANG, 1.0},
  };
  CPMDCSession *session = open_session(0);
  (void)state;
  for (size_t u = 0; u < sizeof(units) / sizeof(units[0]); ++u) {
    unsigned char step[4096];
    size_t step_size =
        encode_step(units[u].length, units[u].energy, step, sizeof(step));
    /* energyUnit / lengthUnit^2 per Hartree/Bohr^2. */
    double factor = units[u].hartree * (units[u].ang / BOHR_TO_ANG) *
                    (units[u].ang / BOHR_TO_ANG);
    double slope = units[u].hartree * units[u].ang / BOHR_TO_ANG;
    size_t need =
        cpmdc_hessian_result_size_for_force_input(step, step_size);
    size_t need_plain =
        cpmdc_potential_result_size_for_force_input(step, step_size);
    assert_true(need >= need_plain + N3 * N3 * sizeof(double));
    unsigned char *out = malloc(need);
    assert_non_null(out);
    size_t wrote = 0;
    struct capn arena;
    struct PotentialResult view;

    CPMDCResult r = cpmdc_session_calculate_hessian_result(
        session, step, step_size, out, need, &wrote);
    assert_int_equal(r.ok, 1);
    assert_true(wrote > 0 && wrote <= need);
    open_result(&arena, out, wrote, &view);
    assert_int_equal(capn_len(view.hessian), N3 * N3);
    assert_int_equal(capn_len(view.forces), N3);
    assert_int_equal(capn_len(view.gradient), N3);
    assert_int_equal(capn_len(view.polarizability), 0);
    for (int i = 0; i < N3; ++i) {
      double force = capn_to_f64(capn_get64(view.forces, i));
      double want = -well() * k_z[i / 3] * k_pos[i] / BOHR_TO_ANG * slope;
      assert_true(fabs(force - want) <= 16.0 * DBL_EPSILON * fabs(want));
      assert_true(capn_to_f64(capn_get64(view.gradient, i)) == -force);
      for (int j = 0; j < N3; ++j) {
        double got = capn_to_f64(capn_get64(view.hessian, i * N3 + j));
        double h = i == j ? well() * k_z[i / 3] * factor : 0.0;
        assert_true(fabs(got - h) <= 16.0 * DBL_EPSILON * h);
      }
    }
    capn_free(&arena);

    r = cpmdc_session_calculate_polarizability_result(
        session, step, step_size, out, need_plain, &wrote);
    assert_int_equal(r.ok, 1);
    open_result(&arena, out, wrote, &view);
    assert_int_equal(capn_len(view.hessian), 0);
    assert_int_equal(capn_len(view.polarizability), 9);
    for (int i = 0; i < 9; ++i) {
      double want = i % 4 == 0 ? alpha_total() : 0.0;
      double got = capn_to_f64(capn_get64(view.polarizability, i));
      assert_true(fabs(got - want) <= 4.0 * DBL_EPSILON * want);
    }
    capn_free(&arena);

    /* Neither list exists on a step that did not ask for it. */
    assert_int_equal(cpmdc_session_clear_result_cache(session), 0);
    r = cpmdc_session_calculate_result(session, step, step_size, out,
                                       need_plain, &wrote);
    assert_int_equal(r.ok, 1);
    open_result(&arena, out, wrote, &view);
    assert_int_equal(capn_len(view.hessian), 0);
    assert_int_equal(capn_len(view.polarizability), 0);
    capn_free(&arena);
    free(out);
  }
  cpmdc_session_destroy(session);
}

static void test_result_buffer_rules(void **state) {
  CPMDCSession *session = open_session(0);
  unsigned char step[4096];
  size_t step_size = encode_step("angstrom", "ev", step, sizeof(step));
  size_t need = cpmdc_hessian_result_size_for_force_input(step, step_size);
  size_t wrote = 7;
  unsigned char *out = malloc(need);
  (void)state;
  assert_non_null(out);

  expect_failure(cpmdc_session_calculate_hessian_result(
                     session, step, step_size, NULL, 0, &wrote),
                 "PotentialResult buffer too small",
                 CPMDC_ERROR_EVALUATION_FAILED);
  assert_int_equal(wrote, need);
  wrote = 7;
  expect_failure(cpmdc_session_calculate_hessian_result(
                     session, step, step_size, out, need - 1, &wrote),
                 "PotentialResult buffer too small",
                 CPMDC_ERROR_EVALUATION_FAILED);
  assert_int_equal(wrote, need);
  expect_failure(cpmdc_session_calculate_hessian_result(
                     session, step, step_size, out, need, NULL),
                 "invalid arguments", CPMDC_ERROR_INVALID_ARGUMENT);
  expect_failure(cpmdc_session_calculate_polarizability_result(
                     NULL, step, step_size, out, need, &wrote),
                 "invalid arguments", CPMDC_ERROR_INVALID_ARGUMENT);

  assert_int_equal(cpmdc_hessian_result_size_for_force_input(NULL, 0), 0);
  assert_non_null(strstr(cpmdc_last_error(), "invalid ForceInput message"));
  free(out);
  cpmdc_session_destroy(session);
}

static void test_bad_arguments(void **state) {
  CPMDCSession *session = open_session(0);
  double h[N3 * N3];
  double alpha[9];
  double bad[N3];
  double flat_cell[9] = {5.0, 0.0, 0.0, 0.0, 5.0, 0.0, 5.0, 5.0, 0.0};
  int wrong_z[ATOMS] = {1, 119, 1};
  (void)state;
  memcpy(bad, k_pos, sizeof(bad));
  bad[4] = NAN;

  expect_failure(cpmdc_session_hessian(NULL, ATOMS, k_pos, k_z, NULL, h),
                 "null session", CPMDC_ERROR_INVALID_ARGUMENT);
  expect_failure(cpmdc_session_hessian(session, 0, k_pos, k_z, NULL, h),
                 "invalid arguments", CPMDC_ERROR_INVALID_ARGUMENT);
  expect_failure(cpmdc_session_hessian(session, ATOMS, NULL, k_z, NULL, h),
                 "invalid arguments", CPMDC_ERROR_INVALID_ARGUMENT);
  expect_failure(cpmdc_session_hessian(session, ATOMS, k_pos, NULL, NULL, h),
                 "invalid arguments", CPMDC_ERROR_INVALID_ARGUMENT);
  expect_failure(cpmdc_session_hessian(session, ATOMS, k_pos, k_z, NULL, NULL),
                 "invalid arguments", CPMDC_ERROR_INVALID_ARGUMENT);
  expect_failure(cpmdc_session_hessian(session, ATOMS, bad, k_z, NULL, h),
                 "positions contain a non-finite component",
                 CPMDC_ERROR_INVALID_ARGUMENT);
  expect_failure(cpmdc_session_hessian(session, ATOMS, k_pos, wrong_z, NULL, h),
                 "atomic numbers must be in 1..118",
                 CPMDC_ERROR_INVALID_ARGUMENT);
  expect_failure(
      cpmdc_session_hessian(session, ATOMS, k_pos, k_z, flat_cell, h),
      "cell does not have three independent vectors",
      CPMDC_ERROR_INVALID_ARGUMENT);

  expect_failure(
      cpmdc_session_polarizability(NULL, ATOMS, k_pos, k_z, NULL, alpha),
      "null session", CPMDC_ERROR_INVALID_ARGUMENT);
  expect_failure(
      cpmdc_session_polarizability(session, ATOMS, k_pos, k_z, NULL, NULL),
      "invalid arguments", CPMDC_ERROR_INVALID_ARGUMENT);
  expect_failure(
      cpmdc_session_polarizability(session, INT_MAX, k_pos, k_z, NULL, alpha),
      "invalid arguments", CPMDC_ERROR_INVALID_ARGUMENT);

  /* None of those installed a topology or a request. */
  assert_int_equal(cpmdc_session_energy(session, ATOMS, k_pos, k_z).ok, 1);
  CPMDCPropertySnapshot prop;
  assert_int_equal(cpmdc_session_last_property_snapshot(session, &prop), 0);
  assert_int_equal(prop.polarizability_count, 0);
  cpmdc_session_destroy(session);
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

/* The self-consistent Ewald induction couples every atom to every other
 * one. Its response has no implementation, and the call says so. */
static void test_periodic_embedding_is_refused(void **state) {
  size_t size = 0;
  unsigned char *params = read_file(g_periodic, &size);
  CPMDCSession *session = cpmdc_session_create(params, size);
  double cell[9] = {12.0, 0.0, 0.0, 0.0, 12.0, 0.0, 0.0, 0.0, 12.0};
  double pos[3] = {3.0, 0.2, -0.1};
  double q = 0.7;
  double h[N3 * N3];
  double alpha[9];
  (void)state;
  free(params);
  assert_non_null(session);
  assert_int_equal(setenv("CPMDC_PERIODIC_EMBEDDING", "1", 1), 0);
  assert_int_equal(cpmdc_session_hessian(session, ATOMS, k_pos, k_z, cell, h).ok,
                   1);
  assert_int_equal(
      cpmdc_session_set_external_charges(session, 1, pos, &q, NULL), 0);
  expect_failure(cpmdc_session_hessian(session, ATOMS, k_pos, k_z, cell, h),
                 "linear response is not implemented with",
                 CPMDC_ERROR_UNSUPPORTED_RESPONSE);
  expect_failure(
      cpmdc_session_polarizability(session, ATOMS, k_pos, k_z, cell, alpha),
      "linear response is not implemented with",
      CPMDC_ERROR_UNSUPPORTED_RESPONSE);
  assert_int_equal(cpmdc_session_set_external_charges(session, 0, NULL, NULL,
                                                      NULL),
                   0);
  assert_int_equal(cpmdc_session_hessian(session, ATOMS, k_pos, k_z, cell, h).ok,
                   1);
  assert_int_equal(unsetenv("CPMDC_PERIODIC_EMBEDDING"), 0);
  cpmdc_session_destroy(session);
}

int main(int argc, char **argv) {
  if (argc != 2) {
    fprintf(stderr, "usage: %s periodic_params.bin\n", argv[0]);
    return 2;
  }
  g_periodic = argv[1];
  const struct CMUnitTest tests[] = {
      cmocka_unit_test(test_hessian_of_the_well),
      cmocka_unit_test(test_hessian_in_external_charges),
      cmocka_unit_test(test_polarizability_closed_form),
      cmocka_unit_test(test_polarizability_is_the_energy_curvature_in_a_field),
      cmocka_unit_test(test_counts_say_what_was_computed),
      cmocka_unit_test(test_prop_section_asks_for_every_step),
      cmocka_unit_test(test_results_carry_the_requested_units),
      cmocka_unit_test(test_result_buffer_rules),
      cmocka_unit_test(test_bad_arguments),
      cmocka_unit_test(test_periodic_embedding_is_refused),
  };
  return cmocka_run_group_tests(tests, NULL, NULL);
}
