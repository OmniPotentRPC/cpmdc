#include "cpmdc_langevin.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static double seconds_between(const struct timespec *start, const struct timespec *stop) {
    return (double)(stop->tv_sec - start->tv_sec) +
           (double)(stop->tv_nsec - start->tv_nsec) / 1e9;
}

static void free_buffers(double *mass, double *force, double *x, double *v, double *xi,
                         double *eta, double *rnd) {
    free(mass);
    free(force);
    free(x);
    free(v);
    free(xi);
    free(eta);
    free(rnd);
}

static int run(int atoms, int steps, double friction, double *seconds, double *kinetic) {
    const size_t n3 = (size_t)atoms * 3u;
    double *mass = calloc((size_t)atoms, sizeof(double));
    double *force = calloc(n3, sizeof(double));
    double *x = calloc(n3, sizeof(double));
    double *v = calloc(n3, sizeof(double));
    double *xi = calloc(n3, sizeof(double));
    double *eta = calloc(n3, sizeof(double));
    double *rnd = calloc(n3, sizeof(double));
    if (mass == NULL || force == NULL || x == NULL || v == NULL || xi == NULL || eta == NULL ||
        rnd == NULL) {
        free_buffers(mass, force, x, v, xi, eta, rnd);
        return 1;
    }
    for (int atom = 0; atom < atoms; ++atom) {
        mass[atom] = 1.0;
        x[(size_t)atom * 3u] = 0.1;
        v[(size_t)atom * 3u] = 0.2;
    }
    struct timespec start;
    struct timespec stop;
    if (timespec_get(&start, TIME_UTC) != TIME_UTC) {
        free_buffers(mass, force, x, v, xi, eta, rnd);
        return 1;
    }
    const double dt = 0.001;
    const double kT = friction == 0.0 ? 0.0 : 1.0;
    for (int step = 0; step < steps; ++step) {
        for (size_t j = 0; j < n3; ++j) {
            force[j] = -x[j];
            xi[j] = 0.1;
            eta[j] = -0.2;
        }
        if (cpmdc_langevin_advance(atoms, dt, kT, friction, mass, force, x, v, xi, eta, rnd) !=
            0) {
            free_buffers(mass, force, x, v, xi, eta, rnd);
            return 1;
        }
        for (size_t j = 0; j < n3; ++j) {
            force[j] = -x[j];
        }
        if (cpmdc_langevin_complete(atoms, dt, friction, mass, force, v, rnd) != 0) {
            free_buffers(mass, force, x, v, xi, eta, rnd);
            return 1;
        }
    }
    if (timespec_get(&stop, TIME_UTC) != TIME_UTC) {
        free_buffers(mass, force, x, v, xi, eta, rnd);
        return 1;
    }
    double kin = 0.0;
    for (int atom = 0; atom < atoms; ++atom) {
        const size_t base = (size_t)atom * 3u;
        kin += 0.5 * mass[atom] *
               (v[base] * v[base] + v[base + 1] * v[base + 1] + v[base + 2] * v[base + 2]);
    }
    *seconds = seconds_between(&start, &stop);
    *kinetic = kin;
    free_buffers(mass, force, x, v, xi, eta, rnd);
    return 0;
}

int main(void) {
    const int atoms = 256;
    const int steps = 200;
    double off_s = 0.0;
    double on_s = 0.0;
    double off_k = 0.0;
    double on_k = 0.0;
    if (run(atoms, steps, 0.0, &off_s, &off_k) != 0 || run(atoms, steps, 0.5, &on_s, &on_k) != 0) {
        return 1;
    }
    printf("atoms %d steps %d friction_off_seconds %.9f friction_on_seconds %.9f "
           "kinetic_off %.9f kinetic_on %.9f\n",
           atoms, steps, off_s, on_s, off_k, on_k);
    return 0;
}
