#include "cpmdc_steep.h"

#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int fail(const char *msg) {
    fprintf(stderr, "steep: %s\n", msg);
    return 1;
}

static int close_to(double got, double want) {
    double scale = fabs(want);
    if (scale < 1.0) {
        scale = 1.0;
    }
    if (fabs(got - want) <= 1e-9 * scale) {
        return 1;
    }
    fprintf(stderr, "steep: got %.17g want %.17g\n", got, want);
    return 0;
}

static int same_doubles(const double *got, const double *want, int count) {
    for (int i = 0; i < count; ++i) {
        if (got[i] != want[i]) {
            return 0;
        }
    }
    return 1;
}

static int library_has_no_symbol(const char *path) {
    FILE *file = fopen(path, "rb");
    if (file == NULL) {
        fprintf(stderr, "steep: cannot read %s\n", path);
        return 1;
    }
    if (fseek(file, 0, SEEK_END) != 0) {
        fclose(file);
        return fail("seek failed");
    }
    const long size = ftell(file);
    if (size < 0) {
        fclose(file);
        return fail("size failed");
    }
    if (fseek(file, 0, SEEK_SET) != 0) {
        fclose(file);
        return fail("rewind failed");
    }
    char *bytes = malloc((size_t)size + 1u);
    if (bytes == NULL) {
        fclose(file);
        return fail("allocation failed");
    }
    const size_t got = fread(bytes, 1, (size_t)size, file);
    fclose(file);
    if (got != (size_t)size) {
        free(bytes);
        return fail("short read");
    }
    bytes[size] = '\0';
    const char *needles[] = {"cpmdc_steep_displace", "cpmdc_steep_resize"};
    for (int n = 0; n < 2; ++n) {
        const char *needle = needles[n];
        const size_t nlen = strlen(needle);
        if (got >= nlen) {
            for (size_t i = 0; i + nlen <= got; ++i) {
                if (memcmp(bytes + i, needle, nlen) == 0) {
                    free(bytes);
                    fprintf(stderr, "steep: libcpmdc exports %s\n", needle);
                    return 1;
                }
            }
        }
        printf("steep_stat absent %s\n", needle);
    }
    free(bytes);
    return 0;
}

static int exact_displace(void) {
    double x[6] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
    double saved[6];
    double force[6] = {0.5, 0.0, 0.0, 0.25, 0.0, 0.0};
    double trial[6];
    memcpy(saved, x, sizeof(saved));
    memset(trial, 0x7f, sizeof(trial));
    if (cpmdc_steep_displace(2, x, force, 0.125, trial) != 0) {
        return fail("exact displace");
    }
    if (!same_doubles(x, saved, 6)) {
        return fail("exact source changed");
    }
    if (trial[0] != 1.125 || trial[1] != 2.0 || trial[2] != 3.0 || trial[3] != 4.0625 ||
        trial[4] != 5.0 || trial[5] != 6.0) {
        return fail("exact trial");
    }
    return 0;
}

static int longest_atom_moves_the_step(void) {
    double x[6] = {0.0, 0.0, 0.0, 1.0, 1.0, 1.0};
    double force[6] = {3.0, 4.0, 0.0, 0.0, 0.0, 6.0};
    double trial[6];
    if (cpmdc_steep_displace(2, x, force, 0.5, trial) != 0) {
        return fail("longest call");
    }
    const double d0 = hypot(hypot(trial[0] - x[0], trial[1] - x[1]), trial[2] - x[2]);
    const double d1 = hypot(hypot(trial[3] - x[3], trial[4] - x[4]), trial[5] - x[5]);
    if (!close_to(d1, 0.5) || !(d0 < d1)) {
        return fail("longest distance");
    }
    return 0;
}

static int resize_accepts_only_a_decrease(void) {
    double step = 0.25;
    int accepted = 7;
    if (cpmdc_steep_resize(&step, 1.0, 0.5, 2.0, 0.5, &accepted) != 0 || accepted != 1 ||
        step != 0.5) {
        return fail("grow");
    }
    accepted = 7;
    if (cpmdc_steep_resize(&step, 1.0, 1.0, 2.0, 0.5, &accepted) != 0 || accepted != 0 ||
        step != 0.25) {
        return fail("equal");
    }
    accepted = 7;
    if (cpmdc_steep_resize(&step, 0.25, 1.0, 2.0, 0.5, &accepted) != 0 || accepted != 0 ||
        step != 0.125) {
        return fail("shrink");
    }
    return 0;
}

static int harmonic(void) {
    double x = 1.0;
    double step = 0.25;
    const double start = 0.5 * x * x;
    for (int i = 0; i < 50; ++i) {
        double force[3] = {-x, 0.0, 0.0};
        double pos[3] = {x, 0.0, 0.0};
        double trial[3];
        if (cpmdc_steep_displace(1, pos, force, step, trial) != 0) {
            return fail("harmonic displace");
        }
        const double energy = 0.5 * x * x;
        const double trial_energy = 0.5 * trial[0] * trial[0];
        int accepted = 0;
        if (cpmdc_steep_resize(&step, energy, trial_energy, 1.2, 0.5, &accepted) != 0) {
            return fail("harmonic resize");
        }
        if (accepted) {
            x = trial[0];
        }
    }
    if (!(fabs(x) < 1e-6) || !(0.5 * x * x < start)) {
        return fail("harmonic end");
    }
    return 0;
}

static int untouched(const double *got, const double *want, int count) {
    return same_doubles(got, want, count);
}

static int rejects(void) {
    double x[3] = {1.0, 2.0, 3.0};
    double force[3] = {0.0, 0.0, 0.0};
    double trial[3];
    const double x0[3] = {1.0, 2.0, 3.0};
    memset(trial, 0x7f, sizeof(trial));
    double trial0[3];
    memcpy(trial0, trial, sizeof(trial0));
    if (cpmdc_steep_displace(1, x, force, 0.25, trial) != -1 || !untouched(x, x0, 3) ||
        !untouched(trial, trial0, 3)) {
        return fail("zero force");
    }
    force[0] = 1.0;
    if (cpmdc_steep_displace(1, x, force, 0.25, x) != -1 || !untouched(x, x0, 3)) {
        return fail("overlap");
    }
    force[0] = NAN;
    if (cpmdc_steep_displace(1, x, force, 0.25, trial) != -1 || !untouched(trial, trial0, 3)) {
        return fail("non finite force");
    }
    force[0] = 1e-300;
    if (cpmdc_steep_displace(1, x, force, 1e300, trial) != -1 || !untouched(trial, trial0, 3)) {
        return fail("overflow scale");
    }
    force[0] = 1.0;
    if (cpmdc_steep_displace(0, x, force, 0.25, trial) != -1 ||
        cpmdc_steep_displace(INT_MAX, x, force, 0.25, trial) != -1 ||
        cpmdc_steep_displace(1, NULL, force, 0.25, trial) != -1 ||
        cpmdc_steep_displace(1, x, force, 0.0, trial) != -1 ||
        cpmdc_steep_displace(1, x, force, -0.25, trial) != -1) {
        return fail("displace arguments");
    }
    if (!untouched(x, x0, 3) || !untouched(trial, trial0, 3)) {
        return fail("displace wrote on failure");
    }

    double step = 0.25;
    int accepted = 4;
    if (cpmdc_steep_resize(&step, NAN, 0.0, 1.2, 0.5, &accepted) != -1 || step != 0.25 ||
        accepted != 4) {
        return fail("non finite energy");
    }
    if (cpmdc_steep_resize(&step, 1.0, 0.0, 0.0, 0.5, &accepted) != -1 || step != 0.25 ||
        accepted != 4) {
        return fail("zero grow");
    }
    if (cpmdc_steep_resize(&step, 1.0, 2.0, 1.2, -0.5, &accepted) != -1 || accepted != 4) {
        return fail("negative shrink");
    }
    if (cpmdc_steep_resize(NULL, 1.0, 0.0, 1.2, 0.5, &accepted) != -1 ||
        cpmdc_steep_resize(&step, 1.0, 0.0, 1.2, 0.5, NULL) != -1) {
        return fail("null resize");
    }
    if (step != 0.25 || accepted != 4) {
        return fail("resize wrote on failure");
    }
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 2) {
        return fail("missing library path");
    }
    if (exact_displace() || longest_atom_moves_the_step() || resize_accepts_only_a_decrease() ||
        harmonic() || rejects() || library_has_no_symbol(argv[1])) {
        return 1;
    }
    return 0;
}
