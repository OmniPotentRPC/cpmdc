/* SPDX-License-Identifier: MIT */
#include "cpmdc_gle.h"

#include <math.h>
#include <rgsafemath.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* T = exp(-dt * A) and S S^T = C - T C T^T, with S the symmetric
 * principal square root. Ceriotti, Bussi, and Parrinello, J. Chem.
 * Theory Comput. 6, 1170 (2010), equation (15). The host integrates
 * the force outside this map. An eigenvalue more negative than 1e-12
 * times the largest absolute entry of the checked matrix is rejected.
 * A checked matrix whose every entry is zero is positive semidefinite.
 */

static int ranges_overlap(const void *left, size_t left_n, const void *right,
                          size_t right_n) {
  uintptr_t a;
  uintptr_t b;

  if (left == NULL || right == NULL || left_n == 0 || right_n == 0)
    return 0;
  a = (uintptr_t)left;
  b = (uintptr_t)right;
  if (a <= b)
    return (b - a) < left_n;
  return (a - b) < right_n;
}

static int entries_finite(int n, const double *m) {
  int i;
  int n2;

  if (m == NULL || n < 1)
    return 0;
  n2 = n * n;
  for (i = 0; i < n2; ++i) {
    if (!isfinite(m[i]))
      return 0;
  }
  return 1;
}

static void eye(int n, double *m) {
  int i;

  memset(m, 0, (size_t)n * (size_t)n * sizeof(double));
  for (i = 0; i < n; ++i)
    m[i * n + i] = 1.0;
}

static void matmul(int n, const double *a, const double *b, double *c) {
  (void)rgsafemath_gemm_dot2(a, b, (size_t)n, (size_t)n, (size_t)n, c);
}

static int mat_exp(int n, const double *m, double *out) {
  double scaled[CPMDC_GLE_MAX * CPMDC_GLE_MAX];
  double term[CPMDC_GLE_MAX * CPMDC_GLE_MAX];
  double next[CPMDC_GLE_MAX * CPMDC_GLE_MAX];
  double acc[CPMDC_GLE_MAX * CPMDC_GLE_MAX];
  double norm = 0.0;
  double scale;
  int n2 = n * n;
  int i;
  int j;
  int k;
  int s = 0;
  int sym = 1;
  size_t bytes = (size_t)n2 * sizeof(double);

  for (i = 0; i < n && sym; ++i) {
    for (j = i + 1; j < n; ++j) {
      if (m[i * n + j] != m[j * n + i]) {
        sym = 0;
        break;
      }
    }
  }
  if (sym &&
      rgsafemath_sym_matrix_exp_certified(m, (size_t)n, out, NULL, NULL,
                                          NULL) == RGSAFEMATH_OK &&
      entries_finite(n, out)) {
    return 0;
  }

  for (i = 0; i < n; ++i) {
    double row = 0.0;
    for (j = 0; j < n; ++j)
      row += fabs(m[i * n + j]);
    if (row > norm)
      norm = row;
  }
  if (!isfinite(norm))
    return -1;
  while (norm > 0.5 && s < 1024) {
    norm *= 0.5;
    s++;
  }
  if (norm > 0.5)
    return -1;
  scale = ldexp(1.0, -s);
  for (i = 0; i < n2; ++i) {
    scaled[i] = m[i] * scale;
    if (!isfinite(scaled[i]))
      return -1;
  }
  eye(n, term);
  eye(n, acc);
  for (k = 1; k <= 20; ++k) {
    matmul(n, term, scaled, next);
    for (i = 0; i < n2; ++i) {
      term[i] = next[i] / (double)k;
      acc[i] += term[i];
      if (!isfinite(acc[i]))
        return -1;
    }
  }
  for (k = 0; k < s; ++k) {
    matmul(n, acc, acc, next);
    memcpy(acc, next, bytes);
    for (i = 0; i < n2; ++i) {
      if (!isfinite(acc[i]))
        return -1;
    }
  }
  memcpy(out, acc, bytes);
  return 0;
}

static int jacobi(int n, double *a, double *v) {
  int sweep;
  int p;
  int q;
  int i;

  eye(n, v);
  for (sweep = 0; sweep < 64; ++sweep) {
    double off = 0.0;
    double scale = 1.0;

    for (i = 0; i < n * n; ++i) {
      double mag = fabs(a[i]);
      if (mag > scale)
        scale = mag;
    }
    for (p = 0; p < n; ++p) {
      for (q = p + 1; q < n; ++q) {
        double mag = fabs(a[p * n + q]);
        if (mag > off)
          off = mag;
      }
    }
    if (off <= 1e-15 * scale)
      return 0;
    for (p = 0; p < n - 1; ++p) {
      for (q = p + 1; q < n; ++q) {
        double ap_col[CPMDC_GLE_MAX];
        double aq_col[CPMDC_GLE_MAX];
        double vp_col[CPMDC_GLE_MAX];
        double vq_col[CPMDC_GLE_MAX];
        double app = a[p * n + p];
        double aqq = a[q * n + q];
        double apq = a[p * n + q];
        double tau;
        double t;
        double c;
        double s;

        if (fabs(apq) <= 1e-15 * (fabs(app) + fabs(aqq) + 1.0)) {
          a[p * n + q] = 0.0;
          a[q * n + p] = 0.0;
          continue;
        }
        tau = (aqq - app) / (2.0 * apq);
        if (tau >= 0.0)
          t = 1.0 / (tau + rgsafemath_hypot_certified(1.0, tau));
        else
          t = -1.0 / (-tau + rgsafemath_hypot_certified(1.0, tau));
        c = 1.0 / rgsafemath_hypot_certified(1.0, t);
        s = t * c;
        if (!isfinite(c) || !isfinite(s))
          return -1;
        for (i = 0; i < n; ++i) {
          ap_col[i] = a[i * n + p];
          aq_col[i] = a[i * n + q];
          vp_col[i] = v[i * n + p];
          vq_col[i] = v[i * n + q];
        }
        for (i = 0; i < n; ++i) {
          if (i != p && i != q) {
            double aip = c * ap_col[i] - s * aq_col[i];
            double aiq = s * ap_col[i] + c * aq_col[i];
            a[i * n + p] = aip;
            a[p * n + i] = aip;
            a[i * n + q] = aiq;
            a[q * n + i] = aiq;
          }
          v[i * n + p] = c * vp_col[i] - s * vq_col[i];
          v[i * n + q] = s * vp_col[i] + c * vq_col[i];
        }
        a[p * n + p] = c * c * app - 2.0 * s * c * apq + s * s * aqq;
        a[q * n + q] = s * s * app + 2.0 * s * c * apq + c * c * aqq;
        a[p * n + q] = 0.0;
        a[q * n + p] = 0.0;
      }
    }
  }
  return -1;
}

static int sym_sqrt(int n, const double *sym, double *out) {
  double a[CPMDC_GLE_MAX * CPMDC_GLE_MAX];
  double vectors[CPMDC_GLE_MAX * CPMDC_GLE_MAX];
  double scale = 0.0;
  int all_zero = 1;
  int i;
  int j;
  int k;

  for (i = 0; i < n; ++i) {
    for (j = 0; j < n; ++j) {
      double value = 0.5 * (sym[i * n + j] + sym[j * n + i]);
      a[i * n + j] = value;
      if (value != 0.0)
        all_zero = 0;
      if (fabs(value) > scale)
        scale = fabs(value);
    }
  }
  if (all_zero) {
    memset(out, 0, (size_t)n * (size_t)n * sizeof(double));
    return 0;
  }
  if (rgsafemath_sym_matrix_sqrt_certified(a, (size_t)n, out, NULL, NULL,
                                           NULL) == RGSAFEMATH_OK &&
      entries_finite(n, out)) {
    for (i = 0; i < n; ++i) {
      for (j = i + 1; j < n; ++j) {
        double mean = 0.5 * (out[i * n + j] + out[j * n + i]);
        out[i * n + j] = mean;
        out[j * n + i] = mean;
      }
    }
    return 0;
  }
  if (jacobi(n, a, vectors) != 0)
    return -1;
  for (k = 0; k < n; ++k) {
    if (a[k * n + k] < -1e-12 * scale)
      return -1;
  }
  for (i = 0; i < n; ++i) {
    for (j = 0; j < n; ++j) {
      double sum = 0.0;
      for (k = 0; k < n; ++k) {
        double ev = a[k * n + k];
        double root = ev > 0.0 ? sqrt(ev) : 0.0;
        sum += vectors[i * n + k] * root * vectors[j * n + k];
      }
      out[i * n + j] = sum;
      if (!isfinite(sum))
        return -1;
    }
  }
  for (i = 0; i < n; ++i) {
    for (j = i + 1; j < n; ++j) {
      double mean = 0.5 * (out[i * n + j] + out[j * n + i]);
      out[i * n + j] = mean;
      out[j * n + i] = mean;
    }
  }
  return 0;
}

int cpmdc_gle_propagator(int n, const double *a, const double *covariance,
                         double dt, double *drift, double *diffuse) {
  double generator[CPMDC_GLE_MAX * CPMDC_GLE_MAX];
  double drift_local[CPMDC_GLE_MAX * CPMDC_GLE_MAX];
  double csym[CPMDC_GLE_MAX * CPMDC_GLE_MAX];
  double drift_t[CPMDC_GLE_MAX * CPMDC_GLE_MAX];
  double product[CPMDC_GLE_MAX * CPMDC_GLE_MAX];
  double mixed[CPMDC_GLE_MAX * CPMDC_GLE_MAX];
  double sst[CPMDC_GLE_MAX * CPMDC_GLE_MAX];
  double diffuse_local[CPMDC_GLE_MAX * CPMDC_GLE_MAX];
  double unused[CPMDC_GLE_MAX * CPMDC_GLE_MAX];
  int i;
  int j;
  size_t bytes;

  if (n < 1 || n > CPMDC_GLE_MAX)
    return -1;
  if (a == NULL || covariance == NULL || drift == NULL || diffuse == NULL)
    return -1;
  if (!isfinite(dt) || dt < 0.0)
    return -1;
  if (!entries_finite(n, a) || !entries_finite(n, covariance))
    return -1;
  bytes = (size_t)n * (size_t)n * sizeof(double);
  if (ranges_overlap(drift, bytes, diffuse, bytes))
    return -1;
  for (i = 0; i < n * n; ++i) {
    generator[i] = -dt * a[i];
    if (!isfinite(generator[i]))
      return -1;
  }
  if (mat_exp(n, generator, drift_local) != 0)
    return -1;
  for (i = 0; i < n; ++i) {
    for (j = 0; j < n; ++j)
      csym[i * n + j] = 0.5 * (covariance[i * n + j] + covariance[j * n + i]);
  }
  if (sym_sqrt(n, csym, unused) != 0)
    return -1;
  for (i = 0; i < n; ++i) {
    for (j = 0; j < n; ++j)
      drift_t[i * n + j] = drift_local[j * n + i];
  }
  matmul(n, drift_local, csym, product);
  matmul(n, product, drift_t, mixed);
  for (i = 0; i < n; ++i) {
    for (j = 0; j < n; ++j) {
      double value = csym[i * n + j] - mixed[i * n + j];
      sst[i * n + j] = value;
      if (!isfinite(value))
        return -1;
    }
  }
  if (sym_sqrt(n, sst, diffuse_local) != 0)
    return -1;
  memcpy(drift, drift_local, bytes);
  memcpy(diffuse, diffuse_local, bytes);
  return 0;
}

int cpmdc_gle_apply(int n, const double *drift, const double *diffuse, int ndof,
                    double *momentum, const double *noise, double *work) {
  double *out;
  double removed = 0.0;
  int dof;
  int i;
  size_t count;
  size_t bytes;

  if (n < 1 || n > CPMDC_GLE_MAX || ndof < 1)
    return -1;
  if (drift == NULL || diffuse == NULL || momentum == NULL || noise == NULL)
    return -1;
  if ((size_t)ndof > SIZE_MAX / ((size_t)n * sizeof(double)))
    return -1;
  if (!entries_finite(n, drift) || !entries_finite(n, diffuse))
    return -1;
  count = (size_t)ndof * (size_t)n;
  for (bytes = 0; bytes < count; ++bytes) {
    if (!isfinite(momentum[bytes]) || !isfinite(noise[bytes]))
      return -1;
  }
  if (work != NULL &&
      ranges_overlap(work, sizeof(*work), momentum, count * sizeof(*momentum)))
    return -1;
  out = malloc(count * sizeof(double));
  if (out == NULL)
    return -1;
  for (dof = 0; dof < ndof; ++dof) {
    size_t base = (size_t)dof * (size_t)n;
    for (i = 0; i < n; ++i) {
      double sum =
          rgsafemath_dot2(drift + (size_t)i * (size_t)n, momentum + base,
                          (size_t)n) +
          rgsafemath_dot2(diffuse + (size_t)i * (size_t)n, noise + base,
                          (size_t)n);
      if (!isfinite(sum)) {
        free(out);
        return -1;
      }
      out[base + (size_t)i] = sum;
    }
    removed += 0.5 * (momentum[base] * momentum[base] - out[base] * out[base]);
  }
  if (!isfinite(removed)) {
    free(out);
    return -1;
  }
  bytes = count * sizeof(double);
  memcpy(momentum, out, bytes);
  free(out);
  if (work != NULL)
    *work = removed;
  return 0;
}
