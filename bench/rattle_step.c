/* SPDX-License-Identifier: MIT */
#define _POSIX_C_SOURCE 200809L
#include "cpmdc_rattle.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static double seconds_of(int n_atoms, int repeats, double *err_out) {
  /* Disjoint pairs. A long chain of coupled bonds needs many passes at
   * this tolerance, which is not one ionic step. */
  int n_bonds = n_atoms / 2;
  double *mass;
  double *x_prev;
  double *x;
  double *v;
  double *distance;
  int32_t *atom_i;
  int32_t *atom_j;
  struct timespec start;
  struct timespec stop;
  int bond;
  int rep;
  int i;
  double err = 0.0;

  mass = calloc((size_t)n_atoms, sizeof(double));
  x_prev = calloc((size_t)n_atoms * 3u, sizeof(double));
  x = calloc((size_t)n_atoms * 3u, sizeof(double));
  v = calloc((size_t)n_atoms * 3u, sizeof(double));
  distance = calloc((size_t)n_bonds, sizeof(double));
  atom_i = calloc((size_t)n_bonds, sizeof(int32_t));
  atom_j = calloc((size_t)n_bonds, sizeof(int32_t));
  if (n_atoms < 2 || (n_atoms % 2) != 0 || mass == NULL || x_prev == NULL ||
      x == NULL || v == NULL || distance == NULL || atom_i == NULL || atom_j == NULL) {
    free(mass);
    free(x_prev);
    free(x);
    free(v);
    free(distance);
    free(atom_i);
    free(atom_j);
    return -1.0;
  }
  for (i = 0; i < n_atoms; ++i) {
    mass[i] = 1.0 + (i % 3);
    x_prev[(size_t)i * 3u] = (double)i;
  }
  for (bond = 0; bond < n_bonds; ++bond) {
    atom_i[bond] = bond * 2;
    atom_j[bond] = bond * 2 + 1;
    distance[bond] = 1.0;
  }

  clock_gettime(CLOCK_MONOTONIC, &start);
  for (rep = 0; rep < repeats; ++rep) {
    memcpy(x, x_prev, (size_t)n_atoms * 3u * sizeof(double));
    memset(v, 0, (size_t)n_atoms * 3u * sizeof(double));
    for (bond = 0; bond < n_bonds; ++bond)
      x[(size_t)atom_j[bond] * 3u] += 1.0e-4;
    if (cpmdc_rattle_positions(n_atoms, mass, x_prev, x, v, atom_i, atom_j, distance,
                               n_bonds, 1.0e-3, 1.0e-12, 20, NULL) != 0 ||
        cpmdc_rattle_velocities(n_atoms, mass, x, v, atom_i, atom_j, n_bonds, 1.0e-12,
                                20, NULL) != 0) {
      err = HUGE_VAL;
      break;
    }
  }
  clock_gettime(CLOCK_MONOTONIC, &stop);
  if (err == 0.0) {
    for (bond = 0; bond < n_bonds; ++bond) {
      double dx = x[(size_t)atom_i[bond] * 3u] - x[(size_t)atom_j[bond] * 3u];
      double dy = x[(size_t)atom_i[bond] * 3u + 1u] - x[(size_t)atom_j[bond] * 3u + 1u];
      double dz = x[(size_t)atom_i[bond] * 3u + 2u] - x[(size_t)atom_j[bond] * 3u + 2u];
      double got = fabs(sqrt(dx * dx + dy * dy + dz * dz) - distance[bond]);
      if (got > err)
        err = got;
    }
  }
  free(mass);
  free(x_prev);
  free(x);
  free(v);
  free(distance);
  free(atom_i);
  free(atom_j);
  *err_out = err;
  return (double)(stop.tv_sec - start.tv_sec) +
         (double)(stop.tv_nsec - start.tv_nsec) * 1.0e-9;
}

int main(void) {
  const int repeats = 200000;
  const int small = 32;
  const int large = 256;
  double err_small = 0.0;
  double err_large = 0.0;
  double seconds_small = seconds_of(small, repeats, &err_small);
  double seconds_large = seconds_of(large, repeats, &err_large);

  printf("rattle_bench atoms %d bonds %d repeats %d seconds %.9f max_dist_err %.9e\n",
         small, small / 2, repeats, seconds_small, err_small);
  printf("rattle_bench atoms %d bonds %d repeats %d seconds %.9f max_dist_err %.9e\n",
         large, large / 2, repeats, seconds_large, err_large);
  if (!(err_small <= 1.0e-9) || !(err_large <= 1.0e-9))
    return 1;
  if (!(seconds_small >= 0.0) || !(seconds_large >= 0.0))
    return 1;
  return 0;
}
