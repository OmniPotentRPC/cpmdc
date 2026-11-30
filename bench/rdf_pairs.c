#include "cpmdc_rdf.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

enum { k_atoms = 256, k_bins = 80, k_reps = 40 };

static double seconds_between(struct timespec start, struct timespec stop) {
    return (double)(stop.tv_sec - start.tv_sec) + (double)(stop.tv_nsec - start.tv_nsec) * 1e-9;
}

static void place(double *positions, int *index) {
    for (int atom = 0; atom < k_atoms; ++atom) {
        index[atom] = atom;
        positions[3 * atom] = 0.4 * (double)(atom % 8);
        positions[3 * atom + 1] = 0.4 * (double)((atom / 8) % 8);
        positions[3 * atom + 2] = 0.4 * (double)(atom / 64);
    }
}

static int run_default(double *seconds, double *sink_out) {
    double positions[k_atoms * 3];
    int index[k_atoms];
    place(positions, index);
    struct timespec start;
    struct timespec stop;
    if (timespec_get(&start, TIME_UTC) == 0) {
        return 1;
    }
    volatile double sink = 0.0;
    for (int rep = 0; rep < k_reps; ++rep) {
        for (int i = 0; i < k_atoms; ++i) {
            for (int j = i + 1; j < k_atoms; ++j) {
                const double dx = positions[3 * j] - positions[3 * i];
                const double dy = positions[3 * j + 1] - positions[3 * i + 1];
                const double dz = positions[3 * j + 2] - positions[3 * i + 2];
                sink += hypot(dx, hypot(dy, dz));
            }
        }
    }
    if (timespec_get(&stop, TIME_UTC) == 0) {
        return 1;
    }
    *seconds = seconds_between(start, stop);
    *sink_out = sink;
    return 0;
}

static int run_rdf(double *seconds, double *gr_out) {
    double positions[k_atoms * 3];
    int index[k_atoms];
    double radius[k_bins];
    double gr[k_bins];
    double coordination[k_bins];
    const double cell[9] = {8.0, 0.0, 0.0, 0.0, 8.0, 0.0, 0.0, 0.0, 8.0};
    place(positions, index);
    struct timespec start;
    struct timespec stop;
    if (timespec_get(&start, TIME_UTC) == 0) {
        return 1;
    }
    for (int rep = 0; rep < k_reps; ++rep) {
        if (cpmdc_rdf(k_atoms, positions, k_atoms, index, 0, NULL, cell, 0.0, 4.0, k_bins, radius,
                      gr, coordination, NULL) != 0) {
            return 1;
        }
    }
    if (timespec_get(&stop, TIME_UTC) == 0) {
        return 1;
    }
    *seconds = seconds_between(start, stop);
    *gr_out = gr[0];
    return 0;
}

int main(void) {
    double default_seconds = 0.0;
    double rdf_seconds = 0.0;
    double sink = 0.0;
    double gr0 = 0.0;
    if (run_default(&default_seconds, &sink) != 0 || run_rdf(&rdf_seconds, &gr0) != 0) {
        fprintf(stderr, "rdf bench failed\n");
        return 1;
    }
    printf("atoms=%d bins=%d reps=%d default_seconds=%.9f rdf_seconds=%.9f "
           "pair_sum=%.9f gr0=%.9f\n",
           k_atoms, k_bins, k_reps, default_seconds, rdf_seconds, sink, gr0);
    return 0;
}
