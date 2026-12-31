/* SPDX-License-Identifier: MIT */
#include "cpmdc_rattle.h"

#include <limits.h>
#include <math.h>
#include <rgsafemath.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* Andersen, J. Comput. Phys. 52, 24 (1983), Appendix C.
 * One distance constraint uses rij at the previous constrained geometry
 * and s at the current trial geometry. The linearized multiplier is
 * g = (|s|^2 - d^2) / (2 * dt * (1/mi + 1/mj) * s · rij).
 * The half-step velocity changes by the same g, because the constrained
 * position is the previous position plus dt times that half-step.
 * The velocity multiplier uses the current separation. Appendix C divides
 * by d^2. Once the distance constraint holds, that d^2 is |rij|^2, and
 * dividing by |rij|^2 makes one isolated bond's radial velocity zero.
 */

static int counts_ok(int n_atoms, int n_bonds) {
  if (n_atoms < 0 || n_bonds < 0)
    return 0;
  if (n_atoms > INT_MAX / 3)
    return 0;
  if (n_atoms > 0 && (size_t)n_atoms > SIZE_MAX / (6u * sizeof(double)))
    return 0;
  return 1;
}

static int finite_positive(int n, const double *v) {
  int i;

  for (i = 0; i < n; ++i) {
    if (!isfinite(v[i]) || !(v[i] > 0.0))
      return 0;
  }
  return 1;
}

static int finite_n(int n, const double *v) {
  int i;

  for (i = 0; i < n; ++i) {
    if (!isfinite(v[i]))
      return 0;
  }
  return 1;
}

static int bond_pair(int n_atoms, int32_t ia, int32_t ib) {
  if (ia < 0 || ib < 0 || ia == ib)
    return 0;
  if (ia >= n_atoms || ib >= n_atoms)
    return 0;
  return 1;
}

static void delta(const double *a, const double *b, double out[3]) {
  out[0] = a[0] - b[0];
  out[1] = a[1] - b[1];
  out[2] = a[2] - b[2];
}

static double dot3(const double a[3], const double b[3]) {
  return rgsafemath_dot2(a, b, 3u);
}

static const double *atom_xyz(const double *xyz, int32_t index) {
  return xyz + (size_t)index * 3u;
}

static int squared_error(const double *x, int32_t ia, int32_t ib, double distance,
                         double *err) {
  double s[3];
  double value;

  delta(atom_xyz(x, ia), atom_xyz(x, ib), s);
  value = dot3(s, s) - distance * distance;
  if (!isfinite(value))
    return -1;
  *err = value;
  return 0;
}

static int positions_met(int n_bonds, const double *x, const int32_t *atom_i,
                         const int32_t *atom_j, const double *distance,
                         double tolerance) {
  int b;

  for (b = 0; b < n_bonds; ++b) {
    double err;

    if (squared_error(x, atom_i[b], atom_j[b], distance[b], &err) != 0)
      return 0;
    if (!(fabs(err) <= tolerance))
      return 0;
  }
  return 1;
}

static int radial_met(int n_bonds, const double *x, const double *v,
                      const int32_t *atom_i, const int32_t *atom_j,
                      double tolerance) {
  int b;

  for (b = 0; b < n_bonds; ++b) {
    double rij[3];
    double dv[3];
    double err;

    delta(atom_xyz(x, atom_i[b]), atom_xyz(x, atom_j[b]), rij);
    delta(atom_xyz(v, atom_i[b]), atom_xyz(v, atom_j[b]), dv);
    err = dot3(rij, dv);
    if (!isfinite(err) || !(fabs(err) <= tolerance))
      return 0;
  }
  return 1;
}

static void add_scaled(double *xyz, int32_t index, double scale, const double rij[3]) {
  double *a = xyz + (size_t)index * 3u;

  a[0] += scale * rij[0];
  a[1] += scale * rij[1];
  a[2] += scale * rij[2];
}

static int triple_finite(const double *xyz, int32_t index) {
  const double *a = atom_xyz(xyz, index);

  return isfinite(a[0]) && isfinite(a[1]) && isfinite(a[2]);
}

static int bonds_valid(int n_atoms, int n_bonds, const int32_t *atom_i,
                       const int32_t *atom_j, const double *distance) {
  int b;

  for (b = 0; b < n_bonds; ++b) {
    if (!bond_pair(n_atoms, atom_i[b], atom_j[b]))
      return 0;
    if (distance != NULL && (!isfinite(distance[b]) || !(distance[b] > 0.0)))
      return 0;
  }
  return 1;
}

static void store_iterations(int *iterations, int value) {
  if (iterations != NULL)
    *iterations = value;
}

int cpmdc_rattle_positions(int n_atoms, const double *mass, const double *x_prev,
                           double *x, double *v, const int32_t *atom_i,
                           const int32_t *atom_j, const double *distance,
                           int n_bonds, double dt, double tolerance, int max_iter,
                           int *iterations) {
  double *work;
  double *wx;
  double *wv;
  int sweep;
  int components;

  if (!counts_ok(n_atoms, n_bonds))
    return -1;
  if (n_bonds == 0) {
    store_iterations(iterations, 0);
    return 0;
  }
  if (n_atoms < 2 || mass == NULL || x_prev == NULL || x == NULL || v == NULL)
    return -1;
  if (atom_i == NULL || atom_j == NULL || distance == NULL)
    return -1;
  if (!isfinite(dt) || !(dt > 0.0))
    return -1;
  if (!isfinite(tolerance) || tolerance < 0.0 || max_iter < 1)
    return -1;
  components = n_atoms * 3;
  if (!finite_positive(n_atoms, mass) || !finite_n(components, x_prev) ||
      !finite_n(components, x) || !finite_n(components, v))
    return -1;
  if (!bonds_valid(n_atoms, n_bonds, atom_i, atom_j, distance))
    return -1;
  if (positions_met(n_bonds, x, atom_i, atom_j, distance, tolerance)) {
    store_iterations(iterations, 0);
    return 0;
  }

  work = malloc((size_t)n_atoms * 6u * sizeof(double));
  if (work == NULL)
    return -1;
  wx = work;
  wv = work + components;
  memcpy(wx, x, (size_t)components * sizeof(double));
  memcpy(wv, v, (size_t)components * sizeof(double));

  for (sweep = 0; sweep < max_iter; ++sweep) {
    int b;
    int ok = 1;
    int pass = sweep + 1;

    for (b = 0; b < n_bonds; ++b) {
      int32_t ia = atom_i[b];
      int32_t ib = atom_j[b];
      double s[3];
      double rij[3];
      double err;
      double mu;
      double denom;
      double g;
      double scale_i;
      double scale_j;

      delta(atom_xyz(wx, ia), atom_xyz(wx, ib), s);
      err = dot3(s, s) - distance[b] * distance[b];
      if (!isfinite(err)) {
        free(work);
        return -1;
      }
      if (fabs(err) <= tolerance)
        continue;
      ok = 0;
      delta(atom_xyz(x_prev, ia), atom_xyz(x_prev, ib), rij);
      mu = 1.0 / mass[ia] + 1.0 / mass[ib];
      denom = (2.0 * dt) * mu * dot3(s, rij);
      if (!isfinite(denom) || denom == 0.0) {
        free(work);
        return -1;
      }
      g = err / denom;
      scale_i = g / mass[ia];
      scale_j = g / mass[ib];
      if (!isfinite(g) || !isfinite(scale_i) || !isfinite(scale_j)) {
        free(work);
        return -1;
      }
      add_scaled(wx, ia, -dt * scale_i, rij);
      add_scaled(wv, ia, -scale_i, rij);
      add_scaled(wx, ib, dt * scale_j, rij);
      add_scaled(wv, ib, scale_j, rij);
      if (!triple_finite(wx, ia) || !triple_finite(wx, ib) ||
          !triple_finite(wv, ia) || !triple_finite(wv, ib)) {
        free(work);
        return -1;
      }
    }
    if (ok || positions_met(n_bonds, wx, atom_i, atom_j, distance, tolerance)) {
      memcpy(x, wx, (size_t)components * sizeof(double));
      memcpy(v, wv, (size_t)components * sizeof(double));
      free(work);
      store_iterations(iterations, pass);
      return 0;
    }
  }

  free(work);
  return -1;
}

int cpmdc_rattle_velocities(int n_atoms, const double *mass, const double *x,
                            double *v, const int32_t *atom_i, const int32_t *atom_j,
                            int n_bonds, double tolerance, int max_iter,
                            int *iterations) {
  double *wv;
  int sweep;
  int components;

  if (!counts_ok(n_atoms, n_bonds))
    return -1;
  if (n_bonds == 0) {
    store_iterations(iterations, 0);
    return 0;
  }
  if (n_atoms < 2 || mass == NULL || x == NULL || v == NULL)
    return -1;
  if (atom_i == NULL || atom_j == NULL)
    return -1;
  if (!isfinite(tolerance) || tolerance < 0.0 || max_iter < 1)
    return -1;
  components = n_atoms * 3;
  if (!finite_positive(n_atoms, mass) || !finite_n(components, x) ||
      !finite_n(components, v))
    return -1;
  if (!bonds_valid(n_atoms, n_bonds, atom_i, atom_j, NULL))
    return -1;
  if (radial_met(n_bonds, x, v, atom_i, atom_j, tolerance)) {
    store_iterations(iterations, 0);
    return 0;
  }

  wv = malloc((size_t)components * sizeof(double));
  if (wv == NULL)
    return -1;
  memcpy(wv, v, (size_t)components * sizeof(double));

  for (sweep = 0; sweep < max_iter; ++sweep) {
    int b;
    int ok = 1;
    int pass = sweep + 1;

    for (b = 0; b < n_bonds; ++b) {
      int32_t ia = atom_i[b];
      int32_t ib = atom_j[b];
      double rij[3];
      double dv[3];
      double err;
      double length2;
      double mu;
      double denom;
      double k;
      double scale_i;
      double scale_j;

      delta(atom_xyz(x, ia), atom_xyz(x, ib), rij);
      delta(atom_xyz(wv, ia), atom_xyz(wv, ib), dv);
      err = dot3(rij, dv);
      if (!isfinite(err)) {
        free(wv);
        return -1;
      }
      if (fabs(err) <= tolerance)
        continue;
      ok = 0;
      length2 = dot3(rij, rij);
      mu = 1.0 / mass[ia] + 1.0 / mass[ib];
      denom = mu * length2;
      if (!isfinite(denom) || denom == 0.0) {
        free(wv);
        return -1;
      }
      k = err / denom;
      scale_i = k / mass[ia];
      scale_j = k / mass[ib];
      if (!isfinite(k) || !isfinite(scale_i) || !isfinite(scale_j)) {
        free(wv);
        return -1;
      }
      add_scaled(wv, ia, -scale_i, rij);
      add_scaled(wv, ib, scale_j, rij);
      if (!triple_finite(wv, ia) || !triple_finite(wv, ib)) {
        free(wv);
        return -1;
      }
    }
    if (ok || radial_met(n_bonds, x, wv, atom_i, atom_j, tolerance)) {
      memcpy(v, wv, (size_t)components * sizeof(double));
      free(wv);
      store_iterations(iterations, pass);
      return 0;
    }
  }

  free(wv);
  return -1;
}
