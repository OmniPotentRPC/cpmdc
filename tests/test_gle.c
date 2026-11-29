/* SPDX-License-Identifier: MIT */
#include "cpmdc_gle.h"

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

static double max_abs_diff(int n, const double *got, const double *ref) {
  double worst = 0.0;
  int i;

  for (i = 0; i < n; ++i) {
    double diff = fabs(got[i] - ref[i]);
    if (diff > worst)
      worst = diff;
  }
  return worst;
}

static void test_rejects_propagator(void) {
  double a = 1.0;
  double c = 1.0;
  double drift = 7.0;
  double diffuse = 7.0;
  double neg = -1.0;
  double unstable = -1.0;
  double row[4] = {1.0, 0.0, 0.0, -1.0};

  check(cpmdc_gle_propagator(0, &a, &c, 1.0, &drift, &diffuse) == -1, "n 0");
  check(drift == 7.0 && diffuse == 7.0, "n 0 writes nothing");
  check(cpmdc_gle_propagator(CPMDC_GLE_MAX + 1, &a, &c, 1.0, &drift, &diffuse) ==
            -1,
        "n above the maximum");
  check(drift == 7.0 && diffuse == 7.0, "n above the maximum writes nothing");
  check(cpmdc_gle_propagator(1, NULL, &c, 1.0, &drift, &diffuse) == -1,
        "null drift matrix");
  check(cpmdc_gle_propagator(1, &a, &c, -0.1, &drift, &diffuse) == -1,
        "negative time step");
  check(drift == 7.0 && diffuse == 7.0, "negative time step writes nothing");
  a = NAN;
  check(cpmdc_gle_propagator(1, &a, &c, 1.0, &drift, &diffuse) == -1,
        "non-finite drift matrix");
  check(drift == 7.0 && diffuse == 7.0, "non-finite drift matrix writes nothing");
  a = 1.0;
  check(cpmdc_gle_propagator(1, &a, &neg, 1.0, &drift, &diffuse) == -1,
        "negative covariance");
  check(drift == 7.0 && diffuse == 7.0, "negative covariance writes nothing");
  check(cpmdc_gle_propagator(1, &unstable, &a, 1.0, &drift, &diffuse) == -1,
        "indefinite integrated covariance");
  check(drift == 7.0 && diffuse == 7.0,
        "indefinite integrated covariance writes nothing");
  check(cpmdc_gle_propagator(2, row, row, 0.2, &drift, &diffuse) == -1,
        "covariance with a negative eigenvalue");
}

static void test_one_dimensional(void) {
  double a = 1.0;
  double c = 1.0;
  double drift = 0.0;
  double diffuse = 0.0;
  double t_ref = exp(-1.0);
  double s_ref = sqrt(1.0 - exp(-2.0));
  double momentum = 0.4;
  double noise = -0.3;
  double saved = momentum;
  double expected;
  double work = 7.0;

  check(cpmdc_gle_propagator(1, &a, &c, 1.0, &drift, &diffuse) == 0,
        "one-dimensional propagator");
  check(near(drift, t_ref, 1e-9), "one-dimensional drift factor");
  check(near(diffuse, s_ref, 1e-9), "one-dimensional noise factor");
  expected = drift * momentum + diffuse * noise;
  check(cpmdc_gle_apply(1, &drift, &diffuse, 1, &momentum, &noise, &work) == 0,
        "one-dimensional apply");
  check(near(momentum, expected, 1e-9), "one-dimensional updated momentum");
  check(near(work, 0.5 * (saved * saved - expected * expected), 1e-9),
        "one-dimensional work");
  fprintf(stdout, "one_d_t_abs %.6e one_d_s_abs %.6e\n", fabs(drift - t_ref),
          fabs(diffuse - s_ref));

  momentum = 0.2;
  noise = 0.7;
  work = 7.0;
  a = 4.0;
  c = 1.0;
  check(cpmdc_gle_propagator(1, &a, &c, 0.0, &drift, &diffuse) == 0,
        "zero time step");
  check(drift == 1.0 && diffuse == 0.0, "zero time step is the identity");
  check(cpmdc_gle_apply(1, &drift, &diffuse, 1, &momentum, &noise, &work) == 0,
        "zero time step apply");
  check(momentum == 0.2 && work == 0.0, "zero time step leaves the momentum");
}

static void test_two_dimensional(void) {
  /* Independent of this library: scipy.linalg.expm and sqrtm for
   * a = [[1, 0.3], [-0.2, 1.4]], covariance = I, dt = 0.25,
   * p = [0.3, -0.4], noise = [0.5, -0.2].
   */
  double a[4] = {1.0, 0.3, -0.2, 1.4};
  double c[4] = {1.0, 0.0, 0.0, 1.0};
  double drift[4];
  double diffuse[4];
  double t_ref[4] = {7.7738845218204478e-01, -5.5549791989864442e-02,
                     3.7033194659909639e-02, 7.0332206286222554e-01};
  double s_ref[4] = {6.2651595286425399e-01, 7.6925828226666456e-03,
                     7.6925828226666543e-03, 7.0986438321275247e-01};
  double momentum[2] = {0.3, -0.4};
  double noise[2] = {0.5, -0.2};
  double p_ref = 5.6715591231815288e-01;
  double aux_ref = -4.0834545197813449e-01;
  double work_ref = -1.1583291443871817e-01;
  double work = 7.0;
  double eye[4] = {1.0, 0.0, 0.0, 1.0};
  double zero[4] = {0.0, 0.0, 0.0, 0.0};
  double pair[4] = {1.0, 2.0, 3.0, 4.0};
  double pair_noise[4] = {9.0, 8.0, 7.0, 6.0};

  check(cpmdc_gle_propagator(2, a, c, 0.25, drift, diffuse) == 0,
        "two-dimensional propagator");
  fprintf(stdout, "two_d_t_abs %.6e two_d_s_abs %.6e\n",
          max_abs_diff(4, drift, t_ref), max_abs_diff(4, diffuse, s_ref));
  check(max_abs_diff(4, drift, t_ref) <= 1e-9, "two-dimensional drift");
  check(max_abs_diff(4, diffuse, s_ref) <= 1e-9, "two-dimensional noise factor");
  check(cpmdc_gle_apply(2, drift, diffuse, 1, momentum, noise, &work) == 0,
        "two-dimensional apply");
  fprintf(stdout, "two_d_p_abs %.6e two_d_work_abs %.6e\n",
          fabs(momentum[0] - p_ref), fabs(work - work_ref));
  check(near(momentum[0], p_ref, 1e-9), "physical momentum");
  check(near(momentum[1], aux_ref, 1e-9), "auxiliary momentum");
  check(near(work, work_ref, 1e-9), "thermostat work");

  work = 7.0;
  check(cpmdc_gle_apply(2, eye, zero, 2, pair, pair_noise, &work) == 0,
        "two degrees with a zero noise factor");
  check(pair[0] == 1.0 && pair[1] == 2.0 && pair[2] == 3.0 && pair[3] == 4.0,
        "degrees stay in their own slots");
  check(work == 0.0, "a zero noise factor on the identity removes nothing");
}

static void test_cp2k_sample(void) {
  /* A from the CP2K hybrid tutorial, A_SCALE 1 per ps, dt 0.0005 ps.
   * scipy.linalg.expm gives T_00 and T_04.
   */
  double a[25] = {
      1.859575861256e+2,  2.726385349840e-1,  1.152610045461e+1,
      -3.641457826260e+1, 2.317337581602e+2,  -2.780952471206e-1,
      8.595159180871e-5,  7.218904801765e-1,  -1.984453934386e-1,
      4.240925758342e-1,  -1.482580813121e+1, -7.218904801765e-1,
      1.359090212128e+0,  5.149889628035e+0,  -9.994926845099e+0,
      -1.037218912688e+1, 1.984453934386e-1,  -5.149889628035e+0,
      2.666191089117e+1,  1.150771549531e+1,  2.180134636042e+2,
      -4.240925758342e-1, 9.994926845099e+0,  -1.150771549531e+1,
      3.095839456559e+2};
  double c[25];
  double drift[25];
  double diffuse[25];
  double mixed[25];
  double product[25];
  double drift_t[25];
  double worst = 0.0;
  int i;
  int j;
  int k;

  for (i = 0; i < 25; ++i)
    c[i] = 0.0;
  for (i = 0; i < 5; ++i)
    c[i * 5 + i] = 1.0;
  check(cpmdc_gle_propagator(5, a, c, 5e-4, drift, diffuse) == 0,
        "cp2k sample propagator");
  fprintf(stdout, "cp2k_t00_abs %.6e cp2k_t04_abs %.6e\n",
          fabs(drift[0] - 9.1688295356046989e-01),
          fabs(drift[4] - -1.0265942855841412e-01));
  check(near(drift[0], 9.1688295356046989e-01, 1e-9), "cp2k T00");
  check(near(drift[4], -1.0265942855841412e-01, 1e-9), "cp2k T04");
  for (i = 0; i < 5; ++i) {
    for (j = 0; j < 5; ++j)
      drift_t[i * 5 + j] = drift[j * 5 + i];
  }
  for (i = 0; i < 5; ++i) {
    for (j = 0; j < 5; ++j) {
      double sum = 0.0;
      for (k = 0; k < 5; ++k)
        sum += drift[i * 5 + k] * c[k * 5 + j];
      product[i * 5 + j] = sum;
    }
  }
  for (i = 0; i < 5; ++i) {
    for (j = 0; j < 5; ++j) {
      double sum = 0.0;
      for (k = 0; k < 5; ++k)
        sum += product[i * 5 + k] * drift_t[k * 5 + j];
      mixed[i * 5 + j] = c[i * 5 + j] - sum;
    }
  }
  for (i = 0; i < 25; ++i) {
    double sum = 0.0;
    int row = i / 5;
    int col = i % 5;
    for (k = 0; k < 5; ++k)
      sum += diffuse[row * 5 + k] * diffuse[col * 5 + k];
    if (fabs(sum - mixed[i]) > worst)
      worst = fabs(sum - mixed[i]);
  }
  fprintf(stdout, "cp2k_cov_abs %.6e\n", worst);
  check(worst <= 1e-9, "cp2k noise factor reproduces the covariance");
}

static void test_full_dimension(void) {
  double a[CPMDC_GLE_MAX * CPMDC_GLE_MAX];
  double c[CPMDC_GLE_MAX * CPMDC_GLE_MAX];
  double drift[CPMDC_GLE_MAX * CPMDC_GLE_MAX];
  double diffuse[CPMDC_GLE_MAX * CPMDC_GLE_MAX];
  double t_ref = exp(-0.1);
  double s_ref = sqrt(1.0 - exp(-0.2));
  int i;

  for (i = 0; i < CPMDC_GLE_MAX * CPMDC_GLE_MAX; ++i)
    a[i] = c[i] = 0.0;
  for (i = 0; i < CPMDC_GLE_MAX; ++i) {
    a[i * CPMDC_GLE_MAX + i] = 1.0;
    c[i * CPMDC_GLE_MAX + i] = 1.0;
  }
  check(cpmdc_gle_propagator(CPMDC_GLE_MAX, a, c, 0.1, drift, diffuse) == 0,
        "full dimension");
  fprintf(stdout, "n16_t00_abs %.6e n16_s00_abs %.6e\n", fabs(drift[0] - t_ref),
          fabs(diffuse[0] - s_ref));
  check(near(drift[0], t_ref, 1e-9), "full-dimension drift");
  check(near(diffuse[0], s_ref, 1e-9), "full-dimension noise factor");
  check(fabs(drift[1]) <= 1e-9 && fabs(diffuse[1]) <= 1e-9,
        "full dimension stays diagonal");
}

static void test_apply_rejects(void) {
  double drift = 1.0;
  double diffuse = 0.0;
  double momentum = 7.0;
  double noise = 0.2;
  double work = 7.0;
  double bad = NAN;

  check(cpmdc_gle_apply(0, &drift, &diffuse, 1, &momentum, &noise, &work) == -1,
        "apply n 0");
  check(momentum == 7.0 && work == 7.0, "apply n 0 writes nothing");
  check(cpmdc_gle_apply(1, &drift, &diffuse, 1, &momentum, &bad, &work) == -1,
        "non-finite noise");
  check(momentum == 7.0 && work == 7.0, "non-finite noise writes nothing");
  drift = 0.5;
  check(cpmdc_gle_apply(1, &drift, &diffuse, 1, &momentum, &noise, NULL) == 0,
        "null work pointer");
  check(momentum == 0.5 * 7.0, "null work pointer still updates the momentum");
}

static void test_psd_scale(void) {
  double eye[4] = {1.0, 0.0, 0.0, 1.0};
  double neg[4] = {1e-4, 0.0, 0.0, -5e-13};
  double zero_tail[4] = {1e-4, 0.0, 0.0, 0.0};
  double inside[4] = {1e-4, 0.0, 0.0, -1e-17};
  double zeros[4] = {0.0, 0.0, 0.0, 0.0};
  double skew[4] = {0.0, 1.0, -1.0, 0.0};
  double drift[4];
  double diffuse[4];
  double a = 1.0;
  double c = 1.0;
  double t_ref = exp(-1.0);
  double s_ref = sqrt(1.0 - exp(-2.0));
  double decay = exp(-0.2);
  double noise = sqrt(1e-4 * (1.0 - exp(-0.4)));
  int i;

  for (i = 0; i < 4; ++i) {
    drift[i] = 7.0;
    diffuse[i] = 8.0;
  }
  check(cpmdc_gle_propagator(2, eye, neg, 0.2, drift, diffuse) == -1,
        "small negative eigenvalue is rejected");
  check(drift[0] == 7.0 && drift[3] == 7.0 && diffuse[0] == 8.0 &&
            diffuse[3] == 8.0,
        "small negative eigenvalue writes nothing");
  check(cpmdc_gle_propagator(2, eye, zero_tail, 0.2, drift, diffuse) == 0,
        "small zero eigenvalue is accepted");
  check(near(drift[0], decay, 1e-9) && near(drift[3], decay, 1e-9),
        "small zero eigenvalue drift");
  check(near(diffuse[0], noise, 1e-9) && diffuse[3] == 0.0,
        "small zero eigenvalue noise factor");
  check(cpmdc_gle_propagator(2, eye, inside, 0.2, drift, diffuse) == 0,
        "small negative eigenvalue inside the relative cutoff");
  check(cpmdc_gle_propagator(1, &a, &c, 1.0, &drift[0], &diffuse[0]) == 0,
        "well scaled white noise");
  check(near(drift[0], t_ref, 1e-9) && near(diffuse[0], s_ref, 1e-9),
        "well scaled factors");
  check(cpmdc_gle_propagator(2, eye, zeros, 0.2, drift, diffuse) == 0,
        "all zero covariance");
  check(diffuse[0] == 0.0 && diffuse[1] == 0.0 && diffuse[2] == 0.0 &&
            diffuse[3] == 0.0,
        "all zero covariance has a zero noise factor");
  check(near(drift[0], decay, 1e-9) && near(drift[3], decay, 1e-9),
        "all zero covariance keeps the drift");
  check(cpmdc_gle_propagator(2, eye, skew, 0.2, drift, diffuse) == 0,
        "antisymmetric covariance has a zero symmetric part");
  check(diffuse[0] == 0.0 && diffuse[1] == 0.0 && diffuse[2] == 0.0 &&
            diffuse[3] == 0.0,
        "zero symmetric part has a zero noise factor");
}

static void test_output_alias(void) {
  double a = 1.0;
  double c = 1.0;
  double slot = 7.0;
  double a_and_drift = 1.0;
  double diffuse = 4.0;
  double t_ref = exp(-1.0);
  double s_ref = sqrt(1.0 - exp(-2.0));
  double drift = 0.5;
  double zero = 0.0;
  double momentum[2] = {4.0, 8.0};
  double noise[2] = {0.0, 0.0};
  double buf[7];
  double eye[4] = {1.0, 0.0, 0.0, 1.0};
  int i;

  check(cpmdc_gle_propagator(1, &a, &c, 1.0, &slot, &slot) == -1,
        "overlapping drift and noise outputs");
  check(slot == 7.0, "overlapping outputs write nothing");
  for (i = 0; i < 7; ++i)
    buf[i] = 7.0;
  check(cpmdc_gle_propagator(2, eye, eye, 0.2, buf, buf + 3) == -1,
        "partially overlapping outputs");
  check(buf[0] == 7.0 && buf[3] == 7.0 && buf[6] == 7.0,
        "partially overlapping outputs write nothing");
  check(cpmdc_gle_propagator(1, &a_and_drift, &c, 1.0, &a_and_drift, &diffuse) ==
            0,
        "drift input may alias the drift output");
  check(near(a_and_drift, t_ref, 1e-9), "aliased drift output");
  check(near(diffuse, s_ref, 1e-9), "noise factor beside an aliased input");
  check(cpmdc_gle_apply(1, &drift, &zero, 2, momentum, noise, &momentum[1]) == -1,
        "work overlapping momentum");
  check(momentum[0] == 4.0 && momentum[1] == 8.0,
        "work overlapping momentum writes nothing");
}

static void test_work_overflow(void) {
  double drift = 1.0;
  double diffuse = 0.0;
  double noise = 0.0;
  double momentum = 1e300;
  double work = 7.0;

  check(cpmdc_gle_apply(1, &drift, &diffuse, 1, &momentum, &noise, NULL) == -1,
        "null work with a non-finite kinetic sum");
  check(momentum == 1e300, "null work overflow leaves the momentum");
  momentum = 1e300;
  work = 7.0;
  check(cpmdc_gle_apply(1, &drift, &diffuse, 1, &momentum, &noise, &work) == -1,
        "non-finite kinetic sum");
  check(momentum == 1e300 && work == 7.0,
        "non-finite kinetic sum writes nothing");
}

static void test_absent_from_libcpmdc(const char *path) {
  FILE *fp;
  char buf[4096];
  size_t n;
  const char *needle = "cpmdc_gle_apply";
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
  check(!found, "libcpmdc does not contain cpmdc_gle_apply");
}

int main(int argc, char **argv) {
  test_rejects_propagator();
  test_one_dimensional();
  test_two_dimensional();
  test_cp2k_sample();
  test_full_dimension();
  test_apply_rejects();
  test_psd_scale();
  test_output_alias();
  test_work_overflow();
  test_absent_from_libcpmdc(argc > 1 ? argv[1] : "");
  if (failures != 0) {
    fprintf(stderr, "%d gle checks failed\n", failures);
    return 1;
  }
  return 0;
}
