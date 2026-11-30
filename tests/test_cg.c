#include "cpmdc_cg.h"
#include "cpmdc_span.h"

#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int fail(const char *msg) {
    fprintf(stderr, "cg: %s\n", msg);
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
    fprintf(stderr, "cg: got %.17g want %.17g\n", got, want);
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
        fprintf(stderr, "cg: cannot read %s\n", path);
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
    const char *needle = "cpmdc_cg_step";
    const size_t nlen = strlen(needle);
    int found = 0;
    if (got >= nlen) {
        for (size_t i = 0; i + nlen <= got; ++i) {
            if (memcmp(bytes + i, needle, nlen) == 0) {
                found = 1;
                break;
            }
        }
    }
    free(bytes);
    if (found) {
        return fail("libcpmdc exports the CG step");
    }
    printf("cg_stat absent %s\n", needle);
    return 0;
}

static int first_step_exact(void) {
    double x[3] = {1.0, 2.0, 3.0};
    double force[3] = {4.0, -2.0, 6.0};
    double direction[3];
    double force_prev[3];
    int ready = 0;
    memset(direction, 0x7f, sizeof(direction));
    memset(force_prev, 0x7f, sizeof(force_prev));
    if (cpmdc_cg_step(1, x, force, direction, force_prev, &ready, 2.0, 100.0) != 0) {
        return fail("exact step");
    }
    if (x[0] != 3.0 || x[1] != 1.0 || x[2] != 6.0) {
        return fail("exact position");
    }
    if (direction[0] != 4.0 || direction[1] != -2.0 || direction[2] != 6.0) {
        return fail("exact direction");
    }
    if (ready != 1 || force_prev[0] != 4.0 || force_prev[1] != -2.0 || force_prev[2] != 6.0) {
        return fail("exact history");
    }
    return 0;
}

static int newton_step(void) {
    double x[3] = {1.0, -0.5, 0.25};
    double force[3] = {-2.0, 1.0, -0.5};
    double direction[3];
    double force_prev[3];
    int ready = 0;
    if (cpmdc_cg_step(1, x, force, direction, force_prev, &ready, 2.0, 10.0) != 0) {
        return fail("newton step");
    }
    if (x[0] != 0.0 || x[1] != 0.0 || x[2] != 0.0 || direction[0] != -2.0 || direction[1] != 1.0 ||
        direction[2] != -0.5) {
        return fail("newton position");
    }
    return 0;
}

static int capped_step(void) {
    double x[3] = {0.0, 0.0, 0.0};
    double force[3] = {3.0, 4.0, 0.0};
    double direction[3];
    double force_prev[3];
    int ready = 0;
    if (cpmdc_cg_step(1, x, force, direction, force_prev, &ready, 1.0, 0.2) != 0) {
        return fail("capped step");
    }
    if (!close_to(x[0], 0.12) || !close_to(x[1], 0.16) || !close_to(x[2], 0.0)) {
        return fail("capped position");
    }
    if (direction[0] != 3.0 || direction[1] != 4.0 || direction[2] != 0.0) {
        return fail("capped direction");
    }
    return 0;
}

static int positive_beta(void) {
    double x[3] = {1.0, 2.0, 3.0};
    double force[3] = {0.0, -1.0, 0.0};
    double direction[3] = {-1.0, 0.0, 0.0};
    double force_prev[3] = {-1.0, 0.0, 0.0};
    int ready = 1;
    if (cpmdc_cg_step(1, x, force, direction, force_prev, &ready, 2.0, 10.0) != 0) {
        return fail("positive beta");
    }
    if (x[0] != 0.5 || x[1] != 1.5 || x[2] != 3.0) {
        return fail("positive position");
    }
    if (direction[0] != -1.0 || direction[1] != -1.0 || direction[2] != 0.0 || ready != 1 ||
        force_prev[1] != -1.0) {
        return fail("positive direction");
    }
    return 0;
}

static int negative_beta(void) {
    double x[3] = {0.0, 0.0, 0.0};
    double force[3] = {-0.25, 0.0, 0.0};
    double direction[3] = {-1.0, 0.0, 0.0};
    double force_prev[3] = {-1.0, 0.0, 0.0};
    int ready = 1;
    if (cpmdc_cg_step(1, x, force, direction, force_prev, &ready, 1.0, 10.0) != 0) {
        return fail("negative beta");
    }
    if (x[0] != -0.25 || x[1] != 0.0 || x[2] != 0.0 || direction[0] != -0.25 ||
        direction[1] != 0.0) {
        return fail("negative position");
    }
    return 0;
}

static int restart_on_zero_force(void) {
    double x[3] = {0.0, 0.0, 0.0};
    double force[3] = {2.0, 0.0, 0.0};
    double direction[3] = {9.0, 9.0, 9.0};
    double force_prev[3] = {0.0, 0.0, 0.0};
    int ready = 1;
    if (cpmdc_cg_step(1, x, force, direction, force_prev, &ready, 2.0, 10.0) != 0) {
        return fail("restart");
    }
    if (x[0] != 1.0 || x[1] != 0.0 || x[2] != 0.0 || direction[0] != 2.0 || direction[1] != 0.0) {
        return fail("restart position");
    }
    return 0;
}

static int shared_cap(void) {
    double x[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double force[6] = {3.0, 0.0, 0.0, 0.0, 0.0, 0.4};
    double direction[6];
    double force_prev[6];
    int ready = 0;
    if (cpmdc_cg_step(2, x, force, direction, force_prev, &ready, 1.0, 0.5) != 0) {
        return fail("shared cap");
    }
    if (!close_to(x[0], 0.5) || !close_to(x[5], 0.4 * 0.5 / 3.0) || x[1] != 0.0 || x[4] != 0.0) {
        return fail("shared position");
    }
    return 0;
}

static int uphill_becomes_descent(void) {
    /* The quotient is 2, so the unguarded direction is
     * (-1, 0, 0) + 2 * (1, 0, 0) = (1, 0, 0). The gradient is (1, 0, 0). */
    double x[3] = {0.0, 4.0, -2.0};
    double force[3] = {-1.0, 0.0, 0.0};
    double direction[3] = {1.0, 0.0, 0.0};
    double force_prev[3] = {1.0, 0.0, 0.0};
    int ready = 1;
    if (cpmdc_cg_step(1, x, force, direction, force_prev, &ready, 1.0, 10.0) != 0) {
        return fail("uphill step");
    }
    const double dotted =
        -(force[0] * direction[0] + force[1] * direction[1] + force[2] * direction[2]);
    if (!(dotted < 0.0) || direction[0] != -1.0 || direction[1] != 0.0 || direction[2] != 0.0) {
        return fail("uphill direction");
    }
    if (x[0] != -1.0 || x[1] != 4.0 || x[2] != -2.0 || ready != 1 || force_prev[0] != -1.0) {
        return fail("uphill position");
    }
    return 0;
}

static int work_bytes_fit(void) {
    size_t out = 7;
    if (size_mul(0, SIZE_MAX, &out) != 0 || out != 0) {
        return fail("zero left");
    }
    out = 7;
    if (size_mul(SIZE_MAX, 0, &out) != 0 || out != 0) {
        return fail("zero right");
    }
    if (size_mul(SIZE_MAX, 1u, &out) != 0 || out != SIZE_MAX) {
        return fail("size identity");
    }
    out = 7;
    if (size_mul(SIZE_MAX, 2u, &out) != -1 || out != 7) {
        return fail("size wrap");
    }
    if (span_bytes(SIZE_MAX, &out) != -1) {
        return fail("span wrap");
    }
    const size_t widest = SIZE_MAX / sizeof(double);
    if (span_bytes(widest, &out) != 0 || out != widest * sizeof(double)) {
        return fail("span fit");
    }
    const size_t n3 = (size_t)(INT_MAX / 3) * 3u;
    size_t pair = 0;
    if (size_mul(n3, 2u, &pair) != 0) {
        return fail("pair count");
    }
    const int wrapped = pair > SIZE_MAX / sizeof(double);
    const int rc = span_bytes(pair, &out);
    if (wrapped) {
        if (rc != -1) {
            return fail("work bytes wrap");
        }
    } else if (rc != 0 || out != pair * sizeof(double)) {
        return fail("work bytes fit");
    }
    return 0;
}

static int rejects(void) {
    double x[3] = {1.0, 0.0, 0.0};
    double force[3] = {1.0, 0.0, 0.0};
    double direction[3] = {1.0, 0.0, 0.0};
    double force_prev[3] = {1.0, 0.0, 0.0};
    int ready = 1;
    const double x0[3] = {1.0, 0.0, 0.0};
    const double d0[3] = {1.0, 0.0, 0.0};
    if (cpmdc_cg_step(1, x, force, x, force_prev, &ready, 1.0, 1.0) != -1 ||
        !same_doubles(x, x0, 3) || ready != 1) {
        return fail("overlap");
    }
    ready = 2;
    if (cpmdc_cg_step(1, x, force, direction, force_prev, &ready, 1.0, 1.0) != -1 || ready != 2) {
        return fail("ready");
    }
    ready = 0;
    force[0] = NAN;
    if (cpmdc_cg_step(1, x, force, direction, force_prev, &ready, 1.0, 1.0) != -1 || ready != 0 ||
        !same_doubles(direction, d0, 3)) {
        return fail("non finite force");
    }
    force[0] = 1.0;
    if (cpmdc_cg_step(0, x, force, direction, force_prev, &ready, 1.0, 1.0) != -1 ||
        cpmdc_cg_step(1, x, force, direction, force_prev, &ready, -1.0, 1.0) != -1 ||
        cpmdc_cg_step(1, x, force, direction, force_prev, &ready, 1.0, 0.0) != -1 ||
        cpmdc_cg_step(1, NULL, force, direction, force_prev, &ready, 1.0, 1.0) != -1 ||
        x[0] != 1.0 || ready != 0) {
        return fail("arguments");
    }
    force[0] = 1e308;
    direction[0] = 1e308;
    force_prev[0] = 1e308;
    ready = 1;
    if (cpmdc_cg_step(1, x, force, direction, force_prev, &ready, 1.0, 1.0) != -1 || x[0] != 1.0 ||
        ready != 1 || direction[0] != 1e308) {
        return fail("overflow");
    }
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 2) {
        return fail("missing library path");
    }
    if (first_step_exact() || newton_step() || capped_step() || positive_beta() || negative_beta() ||
        restart_on_zero_force() || shared_cap() || uphill_becomes_descent() || work_bytes_fit() ||
        rejects() ||
        library_has_no_symbol(argv[1])) {
        return 1;
    }
    return 0;
}
