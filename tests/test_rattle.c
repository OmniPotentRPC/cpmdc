/* SPDX-License-Identifier: MIT */
#include "cpmdc_rattle.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

static int failures = 0;

static void check(int cond, const char *msg) {
  if (!cond) {
    fprintf(stderr, "fail: %s\n", msg);
    failures++;
  }
}

static int near(double got, double ref, double tol) {
  return isfinite(got) && fabs(got - ref) <= tol;
}

static void test_rejects_without_writing(void) {
  double mass[2] = {1.0, 1.0};
  double x_prev[6] = {0.0, 0.0, 0.0, 1.0, 0.0, 0.0};
  double x[6] = {0.0, 0.0, 0.0, 1.2, 0.0, 0.0};
  double v[6] = {0.0, 0.0, 0.0, 0.2, 0.0, 0.0};
  double saved_x[6];
  double saved_v[6];
  int32_t ia = 0;
  int32_t ib = 1;
  int32_t bad = -1;
  int32_t same = 0;
  double distance = 1.0;
  double zero = 0.0;
  int iterations = 7;

  memcpy(saved_x, x, sizeof x);
  memcpy(saved_v, v, sizeof v);
  check(cpmdc_rattle_positions(2, NULL, x_prev, x, v, &ia, &ib, &distance, 1, 1.0,
                               1.0e-12, 20, &iterations) == -1,
        "null mass");
  check(iterations == 7 && memcmp(x, saved_x, sizeof x) == 0 &&
            memcmp(v, saved_v, sizeof v) == 0,
        "null mass writes nothing");
  check(cpmdc_rattle_positions(2, mass, x_prev, x, v, &bad, &ib, &distance, 1, 1.0,
                               1.0e-12, 20, &iterations) == -1,
        "negative index");
  check(cpmdc_rattle_positions(2, mass, x_prev, x, v, &same, &same, &distance, 1,
                               1.0, 1.0e-12, 20, &iterations) == -1,
        "repeated index");
  check(cpmdc_rattle_positions(2, mass, x_prev, x, v, &ia, &ib, &zero, 1, 1.0,
                               1.0e-12, 20, &iterations) == -1,
        "zero distance");
  distance = -1.0;
  check(cpmdc_rattle_positions(2, mass, x_prev, x, v, &ia, &ib, &distance, 1, 1.0,
                               1.0e-12, 20, &iterations) == -1,
        "negative distance");
  distance = 1.0;
  check(cpmdc_rattle_positions(2, mass, x_prev, x, v, &ia, &ib, &distance, 1, 0.0,
                               1.0e-12, 20, &iterations) == -1,
        "zero dt");
  check(cpmdc_rattle_positions(2, mass, x_prev, x, v, &ia, &ib, &distance, 1, -0.1,
                               1.0e-12, 20, &iterations) == -1,
        "negative dt");
  check(cpmdc_rattle_positions(2, mass, x_prev, x, v, &ia, &ib, &distance, 1, 1.0,
                               -1.0e-12, 20, &iterations) == -1,
        "negative tolerance");
  check(cpmdc_rattle_positions(2, mass, x_prev, x, v, &ia, &ib, &distance, 1, 1.0,
                               1.0e-12, 0, &iterations) == -1,
        "zero max_iter");
  check(cpmdc_rattle_positions(1, mass, x_prev, x, v, &ia, &ib, &distance, 1, 1.0,
                               1.0e-12, 20, &iterations) == -1,
        "too few atoms");
  x[3] = NAN;
  check(cpmdc_rattle_positions(2, mass, x_prev, x, v, &ia, &ib, &distance, 1, 1.0,
                               1.0e-12, 20, &iterations) == -1,
        "non-finite position");
  x[3] = 1.2;
  check(iterations == 7 && memcmp(v, saved_v, sizeof v) == 0, "rejects keep velocity");

  check(cpmdc_rattle_positions(2, mass, x_prev, x, v, &ia, &ib, &distance, 1, 1.0,
                               1.0e-14, 1, &iterations) == -1,
        "one pass is not enough");
  check(iterations == 7 && memcmp(x, saved_x, sizeof x) == 0 &&
            memcmp(v, saved_v, sizeof v) == 0,
        "failed iteration writes nothing");

  {
    double perpendicular[6] = {0.0, 0.0, 0.0, 0.0, 2.0, 0.0};
    double perp_v[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double saved_p[6];

    memcpy(saved_p, perpendicular, sizeof perpendicular);
    check(cpmdc_rattle_positions(2, mass, x_prev, perpendicular, perp_v, &ia, &ib,
                                 &distance, 1, 1.0, 1.0e-14, 8, &iterations) == -1,
          "perpendicular bond has no multiplier");
    check(memcmp(perpendicular, saved_p, sizeof perpendicular) == 0 && iterations == 7,
          "perpendicular failure writes nothing");
  }

  check(cpmdc_rattle_velocities(2, NULL, x, v, &ia, &ib, 1, 1.0e-12, 10,
                                &iterations) == -1,
        "null velocity mass");
  check(iterations == 7, "velocity reject keeps iterations");
  check(cpmdc_rattle_velocities(2, mass, x, v, &ia, &ib, 1, 1.0e-12, 0,
                                &iterations) == -1,
        "velocity max_iter");
}

static void test_zero_bonds_is_a_no_op(void) {
  int iterations = 4;

  check(cpmdc_rattle_positions(0, NULL, NULL, NULL, NULL, NULL, NULL, NULL, 0, 0.0,
                               -1.0, 0, &iterations) == 0,
        "zero bonds positions");
  check(iterations == 0, "zero bonds positions iterations");
  iterations = 4;
  check(cpmdc_rattle_velocities(3, NULL, NULL, NULL, NULL, NULL, 0, -5.0, 0,
                                NULL) == 0,
        "zero bonds velocities");
  check(iterations == 4, "null iterations pointer is left alone");
}

static void test_already_satisfied(void) {
  double mass[2] = {1.0, 2.0};
  double x[6] = {0.0, 0.0, 0.0, 1.5, 0.0, 0.0};
  double v[6] = {0.0, 0.2, 0.0, 0.0, 0.2, 0.0};
  double saved_x[6];
  double saved_v[6];
  int32_t ia = 0;
  int32_t ib = 1;
  double distance = 1.5;
  int iterations = 9;

  memcpy(saved_x, x, sizeof x);
  memcpy(saved_v, v, sizeof v);
  check(cpmdc_rattle_positions(2, mass, x, x, v, &ia, &ib, &distance, 1, 0.5,
                               1.0e-12, 5, &iterations) == 0,
        "positions already met");
  check(iterations == 0 && memcmp(x, saved_x, sizeof x) == 0 &&
            memcmp(v, saved_v, sizeof v) == 0,
        "met positions are not rewritten");
  iterations = 9;
  check(cpmdc_rattle_velocities(2, mass, x, v, &ia, &ib, 1, 1.0e-12, 5,
                                &iterations) == 0,
        "velocity already met");
  check(iterations == 0 && memcmp(v, saved_v, sizeof v) == 0,
        "met velocity is not rewritten");
}

static void test_collinear_endpoints(void) {
  double mass[2] = {1.0, 1.0};
  double heavy[2] = {1.0, 3.0};
  double x_prev[6] = {0.0, 0.0, 0.0, 1.0, 0.0, 0.0};
  double x[6] = {0.0, 0.0, 0.0, 1.1, 0.0, 0.0};
  double v[6] = {0.0, 0.0, 0.0, 0.1, 0.0, 0.0};
  int32_t ia = 0;
  int32_t ib = 1;
  double distance = 1.0;
  int iterations = -1;

  check(cpmdc_rattle_positions(2, mass, x_prev, x, v, &ia, &ib, &distance, 1, 1.0,
                               1.0e-14, 20, &iterations) == 0,
        "equal mass collinear");
  check(iterations > 0, "equal mass needed a pass");
  check(near(x[0], 0.05, 1.0e-12) && near(x[3], 1.05, 1.0e-12), "equal mass places");
  check(near(v[0], 0.05, 1.0e-12) && near(v[3], 0.05, 1.0e-12), "equal mass velocities");
  check(x[1] == 0.0 && x[2] == 0.0 && x[4] == 0.0 && x[5] == 0.0, "equal mass yz");

  x[0] = 0.0;
  x[3] = 1.2;
  v[0] = 0.0;
  v[3] = 0.2;
  iterations = -1;
  check(cpmdc_rattle_positions(2, heavy, x_prev, x, v, &ia, &ib, &distance, 1, 1.0,
                               1.0e-14, 20, &iterations) == 0,
        "unequal mass collinear");
  check(near(x[0], 0.15, 1.0e-12) && near(x[3], 1.15, 1.0e-12), "unequal places");
  check(near(v[0], 0.15, 1.0e-12) && near(v[3], 0.15, 1.0e-12), "unequal velocities");
}

static void test_velocity_projection(void) {
  double mass[2] = {1.0, 1.0};
  double x[6] = {0.0, 0.0, 0.0, 1.0, 0.0, 0.0};
  double saved_x[6];
  double v[6] = {0.0, 0.3, 0.0, 0.2, -0.1, 0.0};
  int32_t ia = 0;
  int32_t ib = 1;
  int iterations = -1;

  memcpy(saved_x, x, sizeof x);
  check(cpmdc_rattle_velocities(2, mass, x, v, &ia, &ib, 1, 1.0e-14, 5,
                                &iterations) == 0,
        "project velocity");
  check(iterations == 1, "one bond projects in one pass");
  check(memcmp(x, saved_x, sizeof x) == 0, "projection leaves positions");
  check(near(v[0], 0.1, 1.0e-12) && near(v[1], 0.3, 0.0), "atom 0 velocity");
  check(near(v[3], 0.1, 1.0e-12) && near(v[4], -0.1, 0.0), "atom 1 velocity");
  check(v[2] == 0.0 && v[5] == 0.0, "z velocity stays zero");
}

static double kinetic(const double *mass, const double *v, int n) {
  double sum = 0.0;
  int i;

  for (i = 0; i < n; ++i) {
    const double *a = v + (size_t)i * 3u;
    sum += 0.5 * mass[i] * (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
  }
  return sum;
}

static void momentum(const double *mass, const double *v, int n, double out[3]) {
  int i;

  out[0] = out[1] = out[2] = 0.0;
  for (i = 0; i < n; ++i) {
    const double *a = v + (size_t)i * 3u;
    out[0] += mass[i] * a[0];
    out[1] += mass[i] * a[1];
    out[2] += mass[i] * a[2];
  }
}

static void test_rotor_holds_distance_and_energy(void) {
  double mass[2] = {1.0, 3.0};
  double x[6] = {0.0, 0.0, 0.0, 1.5, 0.0, 0.0};
  double v[6] = {0.0, 0.2, 0.0, 0.0, -0.05, 0.1};
  double x_prev[6];
  int32_t ia = 0;
  int32_t ib = 1;
  double distance = 1.5;
  double dt = 0.01;
  double ke0;
  double p0[3];
  double max_dist = 0.0;
  double max_ke = 0.0;
  double max_p = 0.0;
  int step;
  const int steps = 1000;

  check(cpmdc_rattle_velocities(2, mass, x, v, &ia, &ib, 1, 1.0e-14, 20, NULL) == 0,
        "rotor initial projection");
  ke0 = kinetic(mass, v, 2);
  momentum(mass, v, 2, p0);
  for (step = 0; step < steps; ++step) {
    double dist;
    double p[3];
    double ke;
    int axis;

    memcpy(x_prev, x, sizeof x);
    x[0] += v[0] * dt;
    x[1] += v[1] * dt;
    x[2] += v[2] * dt;
    x[3] += v[3] * dt;
    x[4] += v[4] * dt;
    x[5] += v[5] * dt;
    if (cpmdc_rattle_positions(2, mass, x_prev, x, v, &ia, &ib, &distance, 1, dt,
                               1.0e-14, 50, NULL) != 0 ||
        cpmdc_rattle_velocities(2, mass, x, v, &ia, &ib, 1, 1.0e-14, 20, NULL) !=
            0) {
      check(0, "rotor step");
      return;
    }
    dist = fabs(sqrt((x[0] - x[3]) * (x[0] - x[3]) + (x[1] - x[4]) * (x[1] - x[4]) +
                     (x[2] - x[5]) * (x[2] - x[5])) -
                distance);
    if (dist > max_dist)
      max_dist = dist;
    ke = fabs(kinetic(mass, v, 2) - ke0);
    if (ke > max_ke)
      max_ke = ke;
    momentum(mass, v, 2, p);
    for (axis = 0; axis < 3; ++axis) {
      double dp = fabs(p[axis] - p0[axis]);
      if (dp > max_p)
        max_p = dp;
    }
  }
  printf("rattle_rotor steps %d max_dist_err %.9e ke_drift %.9e momentum %.9e\n",
         steps, max_dist, max_ke, max_p);
  check(max_dist <= 1.0e-9, "rotor distance");
  check(max_ke <= 1.0e-9, "rotor kinetic energy");
  check(max_p <= 1.0e-9, "rotor momentum");
}

static void test_two_distances(void) {
  double mass[3] = {16.0, 1.0, 1.0};
  double x[9] = {0.0, 0.0, 0.0, 1.0, 0.0, 0.0, -0.2, 0.9, 0.1};
  double v[9] = {0.01, -0.02, 0.0, 0.0, 0.15, 0.02, -0.05, 0.0, -0.1};
  double distance[2];
  int32_t ia[2] = {0, 0};
  int32_t ib[2] = {1, 2};
  double dt = 0.005;
  double max_err = 0.0;
  int step;
  const int steps = 400;

  distance[0] = sqrt((x[0] - x[3]) * (x[0] - x[3]) + (x[1] - x[4]) * (x[1] - x[4]) +
                     (x[2] - x[5]) * (x[2] - x[5]));
  distance[1] = sqrt((x[0] - x[6]) * (x[0] - x[6]) + (x[1] - x[7]) * (x[1] - x[7]) +
                     (x[2] - x[8]) * (x[2] - x[8]));
  check(cpmdc_rattle_velocities(3, mass, x, v, ia, ib, 2, 1.0e-14, 30, NULL) == 0,
        "two-bond initial projection");
  for (step = 0; step < steps; ++step) {
    double x_prev[9];
    double err;
    int atom;

    memcpy(x_prev, x, sizeof x);
    for (atom = 0; atom < 9; ++atom)
      x[atom] += v[atom] * dt;
    if (cpmdc_rattle_positions(3, mass, x_prev, x, v, ia, ib, distance, 2, dt,
                               1.0e-12, 80, NULL) != 0 ||
        cpmdc_rattle_velocities(3, mass, x, v, ia, ib, 2, 1.0e-12, 40, NULL) != 0) {
      check(0, "two-bond step");
      return;
    }
    err = fabs(sqrt((x[0] - x[3]) * (x[0] - x[3]) + (x[1] - x[4]) * (x[1] - x[4]) +
                    (x[2] - x[5]) * (x[2] - x[5])) -
               distance[0]);
    if (err > max_err)
      max_err = err;
    err = fabs(sqrt((x[0] - x[6]) * (x[0] - x[6]) + (x[1] - x[7]) * (x[1] - x[7]) +
                    (x[2] - x[8]) * (x[2] - x[8])) -
               distance[1]);
    if (err > max_err)
      max_err = err;
  }
  printf("rattle_two_bonds steps %d max_dist_err %.9e\n", steps, max_err);
  check(max_err <= 1.0e-9, "two distances stay put");
}

static void test_absent_from_libcpmdc(const char *path) {
  FILE *fp;
  char buf[4096];
  size_t n;
  const char *needle = "cpmdc_rattle_positions";
  size_t needle_n = strlen(needle);
  char hold[64];
  size_t hold_n = 0;
  int found = 0;

  check(path != NULL && path[0] != '\0', "library path");
  fp = fopen(path, "rb");
  check(fp != NULL, "open libcpmdc");
  if (fp == NULL)
    return;
  while ((n = fread(buf, 1, sizeof buf, fp)) > 0) {
    size_t i;
    for (i = 0; i < n; ++i) {
      hold[hold_n++] = buf[i];
      if (hold_n == needle_n) {
        if (memcmp(hold, needle, needle_n) == 0)
          found = 1;
        memmove(hold, hold + 1, needle_n - 1);
        hold_n = needle_n - 1;
      }
    }
  }
  fclose(fp);
  check(!found, "libcpmdc does not contain cpmdc_rattle_positions");
}

int main(int argc, char **argv) {
  test_rejects_without_writing();
  test_zero_bonds_is_a_no_op();
  test_already_satisfied();
  test_collinear_endpoints();
  test_velocity_projection();
  test_rotor_holds_distance_and_energy();
  test_two_distances();
  test_absent_from_libcpmdc(argc > 1 ? argv[1] : "");
  if (failures != 0) {
    fprintf(stderr, "%d rattle checks failed\n", failures);
    return 1;
  }
  return 0;
}
