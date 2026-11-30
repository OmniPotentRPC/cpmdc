#include "cpmdc_neb.h"

#include <stdio.h>
#include <time.h>

enum { k_atoms = 256, k_steps = 200, k_coord = k_atoms * 3 };

static double seconds_between(struct timespec start, struct timespec stop) {
    return (double)(stop.tv_sec - start.tv_sec) + (double)(stop.tv_nsec - start.tv_nsec) * 1e-9;
}

static int run_neb(double *seconds, double *sink_out) {
    double r_prev[k_coord];
    double r[k_coord];
    double r_next[k_coord];
    double force[k_coord];
    double neb_force[k_coord];
    for (int i = 0; i < k_coord; ++i) {
        r_prev[i] = 0.01 * (double)(i + 1);
        r[i] = r_prev[i] + 0.02;
        r_next[i] = r[i] + 0.02;
        force[i] = -r[i];
    }
    struct timespec start;
    struct timespec stop;
    if (timespec_get(&start, TIME_UTC) == 0) {
        return 1;
    }
    volatile double sink = 0.0;
    for (int step = 0; step < k_steps; ++step) {
        if (cpmdc_neb_force(k_coord, r_prev, r, r_next, 0.0, 1.0, 2.0, force, 2.0, 2.0, 0, neb_force,
                            NULL) != 0) {
            return 1;
        }
        sink += neb_force[0];
    }
    if (timespec_get(&stop, TIME_UTC) == 0) {
        return 1;
    }
    *seconds = seconds_between(start, stop);
    *sink_out = sink;
    return 0;
}

static int run_default(double *seconds, double *sink_out) {
    double r[k_coord];
    double force[k_coord];
    for (int i = 0; i < k_coord; ++i) {
        r[i] = 0.01 * (double)(i + 1) + 0.02;
    }
    struct timespec start;
    struct timespec stop;
    if (timespec_get(&start, TIME_UTC) == 0) {
        return 1;
    }
    volatile double sink = 0.0;
    for (int step = 0; step < k_steps; ++step) {
        for (int i = 0; i < k_coord; ++i) {
            force[i] = -r[i];
        }
        sink += force[0];
    }
    if (timespec_get(&stop, TIME_UTC) == 0) {
        return 1;
    }
    *seconds = seconds_between(start, stop);
    *sink_out = sink;
    return 0;
}

int main(void) {
    double neb_seconds = 0.0;
    double default_seconds = 0.0;
    double neb_sink = 0.0;
    double default_sink = 0.0;
    if (run_neb(&neb_seconds, &neb_sink) != 0 || run_default(&default_seconds, &default_sink) != 0) {
        fprintf(stderr, "neb bench failed\n");
        return 1;
    }
    printf("atoms=%d steps=%d default_seconds=%.9f neb_seconds=%.9f default_sink=%.9f "
           "neb_sink=%.9f\n",
           k_atoms, k_steps, default_seconds, neb_seconds, default_sink, neb_sink);
    return 0;
}
