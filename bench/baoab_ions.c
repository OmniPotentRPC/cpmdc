#include "cpmdc_baoab.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

enum { k_atoms = 256, k_steps = 200 };

static double kinetic(const double *mass, const double *v) {
    double energy = 0.0;
    for (int atom = 0; atom < k_atoms; ++atom) {
        const double speed2 = v[3 * atom] * v[3 * atom] + v[3 * atom + 1] * v[3 * atom + 1] +
                              v[3 * atom + 2] * v[3 * atom + 2];
        energy += 0.5 * mass[atom] * speed2;
    }
    return energy;
}

static double seconds_between(struct timespec start, struct timespec stop) {
    return (double)(stop.tv_sec - start.tv_sec) + (double)(stop.tv_nsec - start.tv_nsec) * 1e-9;
}

static int run_path(double friction, double *seconds, double *energy) {
    double mass[k_atoms];
    double x[k_atoms * 3];
    double v[k_atoms * 3];
    double force[k_atoms * 3];
    double normal[k_atoms * 3];
    for (int atom = 0; atom < k_atoms; ++atom) {
        mass[atom] = 1.0;
        for (int axis = 0; axis < 3; ++axis) {
            x[3 * atom + axis] = 0.01 * (double)(axis + 1);
            v[3 * atom + axis] = 0.0;
            normal[3 * atom + axis] = 0.0;
        }
    }
    struct timespec start;
    struct timespec stop;
    if (timespec_get(&start, TIME_UTC) == 0) {
        return 1;
    }
    const double dt = 0.001;
    const double kT = 0.01;
    for (int step = 0; step < k_steps; ++step) {
        for (int i = 0; i < k_atoms * 3; ++i) {
            force[i] = -x[i];
        }
        if (cpmdc_baoab_advance(k_atoms, dt, kT, friction, mass, force, x, v, normal) != 0) {
            return 1;
        }
        for (int i = 0; i < k_atoms * 3; ++i) {
            force[i] = -x[i];
        }
        if (cpmdc_baoab_complete(k_atoms, dt, mass, force, v) != 0) {
            return 1;
        }
    }
    if (timespec_get(&stop, TIME_UTC) == 0) {
        return 1;
    }
    *seconds = seconds_between(start, stop);
    *energy = kinetic(mass, v);
    return 0;
}

static int run_default(double *seconds) {
    double x[k_atoms * 3];
    double force[k_atoms * 3];
    volatile double sink = 0.0;
    for (int i = 0; i < k_atoms * 3; ++i) {
        x[i] = 0.01;
    }
    struct timespec start;
    struct timespec stop;
    if (timespec_get(&start, TIME_UTC) == 0) {
        return 1;
    }
    for (int step = 0; step < k_steps; ++step) {
        for (int i = 0; i < k_atoms * 3; ++i) {
            force[i] = -x[i];
            sink += force[i];
        }
    }
    if (timespec_get(&stop, TIME_UTC) == 0) {
        return 1;
    }
    *seconds = seconds_between(start, stop);
    if (sink == 0.0 && force[0] != -x[0]) {
        return 1;
    }
    return 0;
}

int main(void) {
    double off_seconds = 0.0;
    double on_seconds = 0.0;
    double default_seconds = 0.0;
    double off_energy = 0.0;
    double on_energy = 0.0;
    if (run_path(0.0, &off_seconds, &off_energy) != 0 ||
        run_path(0.5, &on_seconds, &on_energy) != 0 || run_default(&default_seconds) != 0) {
        fprintf(stderr, "baoab bench failed\n");
        return 1;
    }
    printf("atoms=%d steps=%d default_seconds=%.9f friction_off_seconds=%.9f "
           "friction_on_seconds=%.9f kinetic_off=%.9f kinetic_on=%.9f\n",
           k_atoms, k_steps, default_seconds, off_seconds, on_seconds, off_energy, on_energy);
    return 0;
}
