#include "cpmdc_d3.h"

#include <stdio.h>
#include <time.h>

enum { k_repeat = 4000 };

static double seconds_between(struct timespec start, struct timespec stop) {
    return (double)(stop.tv_sec - start.tv_sec) + (double)(stop.tv_nsec - start.tv_nsec) * 1e-9;
}

static int time_d3(double *seconds, double *energy) {
    const double xyz[] = {0.0, 0.0, -0.73578586109551, 1.44183152868459, 0.0, 0.36789293054775,
                          -1.44183152868459, 0.0, 0.36789293054775};
    const int z[] = {8, 1, 1};
    cpmdc_d3_bj damp;
    double forces[9];
    double virial[9];
    double value = 0.0;
    if (cpmdc_d3_bj_pbe(&damp) != 0) {
        return 1;
    }
    struct timespec start;
    struct timespec stop;
    if (timespec_get(&start, TIME_UTC) == 0) {
        return 1;
    }
    for (int step = 0; step < k_repeat; ++step) {
        if (cpmdc_d3_evaluate(3, xyz, z, NULL, 95.0, 0.0, &damp, &value, forces, virial) != 0) {
            return 1;
        }
    }
    if (timespec_get(&stop, TIME_UTC) == 0) {
        return 1;
    }
    *seconds = seconds_between(start, stop);
    *energy = value;
    return 0;
}

static int time_default(double *seconds) {
    const double xyz[] = {0.0, 0.0, -0.73578586109551, 1.44183152868459, 0.0, 0.36789293054775,
                          -1.44183152868459, 0.0, 0.36789293054775};
    volatile double sink = 0.0;
    struct timespec start;
    struct timespec stop;
    if (timespec_get(&start, TIME_UTC) == 0) {
        return 1;
    }
    for (int step = 0; step < k_repeat; ++step) {
        for (int i = 0; i < 9; ++i) {
            sink += xyz[i];
        }
    }
    if (timespec_get(&stop, TIME_UTC) == 0) {
        return 1;
    }
    *seconds = seconds_between(start, stop);
    if (sink == 0.0 && xyz[0] != 0.0) {
        return 1;
    }
    return 0;
}

int main(void) {
    for (int sample = 0; sample < 3; ++sample) {
        double d3_seconds = 0.0;
        double default_seconds = 0.0;
        double energy = 0.0;
        if (time_d3(&d3_seconds, &energy) != 0 || time_default(&default_seconds) != 0) {
            fprintf(stderr, "d3 bench failed\n");
            return 1;
        }
        printf("sample=%d atoms=3 repeat=%d cutoff_bohr=95 width_bohr=0 "
               "default_seconds=%.9f d3_seconds=%.9f energy_hartree=%.9e\n",
               sample, k_repeat, default_seconds, d3_seconds, energy);
    }
    return 0;
}
