#include "cpmdc_neb.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int g_failed = 0;

static void fail(const char *message) {
    fprintf(stderr, "neb: %s\n", message);
    g_failed = 1;
}

static int close_to(double got, double expect) {
    const double scale = fabs(expect) > 1.0 ? fabs(expect) : 1.0;
    return fabs(got - expect) <= 1e-12 * scale;
}

static int expect_eq(double got, double expect, const char *label) {
    if (close_to(got, expect)) {
        return 0;
    }
    fprintf(stderr, "neb: %s got %.17g expect %.17g\n", label, got, expect);
    g_failed = 1;
    return -1;
}

static int expect_raw_tangent(double energy_prev, double energy, double energy_next, double raw_x,
                              double raw_y, const char *label) {
    double r_prev[3] = {0.0, 0.0, 0.0};
    double r[3] = {1.0, 0.0, 0.0};
    double r_next[3] = {1.0, 1.0, 0.0};
    double tangent[3] = {9.0, 9.0, 9.0};
    char label_x[80];
    char label_y[80];
    char label_z[80];
    const double norm = hypot(raw_x, raw_y);
    if (cpmdc_neb_tangent(3, r_prev, r, r_next, energy_prev, energy, energy_next, tangent) != 0 ||
        !(norm > 0.0)) {
        fail(label);
        return -1;
    }
    snprintf(label_x, sizeof label_x, "%s x", label);
    snprintf(label_y, sizeof label_y, "%s y", label);
    snprintf(label_z, sizeof label_z, "%s z", label);
    expect_eq(tangent[0], raw_x / norm, label_x);
    expect_eq(tangent[1], raw_y / norm, label_y);
    expect_eq(tangent[2], 0.0, label_z);
    return 0;
}

static int uphill(void) {
    double r_prev[3] = {0.0, 0.0, 0.0};
    double r[3] = {1.0, 0.0, 0.0};
    double r_next[3] = {3.0, 0.0, 0.0};
    double force[3] = {-4.0, 0.0, 0.0};
    double neb_force[3] = {7.0, 7.0, 7.0};
    double tangent[3] = {7.0, 7.0, 7.0};
    if (cpmdc_neb_force(3, r_prev, r, r_next, 0.0, 1.0, 2.0, force, 2.0, 2.0, 0, neb_force,
                        tangent) != 0) {
        fail("uphill");
        return -1;
    }
    if (neb_force[0] != 2.0 || neb_force[1] != 0.0 || neb_force[2] != 0.0 || tangent[0] != 1.0 ||
        tangent[1] != 0.0 || tangent[2] != 0.0) {
        fail("uphill values");
    }
    if (cpmdc_neb_force(3, r_prev, r, r_next, 0.0, 1.0, 2.0, force, 2.0, 2.0, 1, neb_force,
                        NULL) != 0 ||
        neb_force[0] != 4.0 || neb_force[1] != 0.0 || neb_force[2] != 0.0) {
        fail("uphill climb");
    }
    double saved[3] = {neb_force[0], neb_force[1], neb_force[2]};
    if (cpmdc_neb_force(3, r_prev, r, r_next, 0.0, 1.0, 2.0, force, NAN, NAN, 1, neb_force, NULL) !=
            0 ||
        neb_force[0] != saved[0]) {
        fail("climb reads a spring");
    }
    return g_failed ? -1 : 0;
}

static int downhill_and_flat(void) {
    double r_prev[3] = {0.0, 0.0, 0.0};
    double r[3] = {1.0, 0.0, 0.0};
    double r_next[3] = {2.0, 0.0, 0.0};
    double force[3] = {3.0, 0.0, 0.0};
    double neb_force[3];
    double tangent[3];
    if (cpmdc_neb_force(3, r_prev, r, r_next, 2.0, 1.0, 0.0, force, 4.0, 4.0, 0, neb_force,
                        tangent) != 0 ||
        neb_force[0] != 0.0 || neb_force[1] != 0.0 || tangent[0] != 1.0) {
        fail("downhill");
    }
    force[0] = 5.0;
    r_next[0] = 3.0;
    if (cpmdc_neb_force(3, r_prev, r, r_next, 1.0, 1.0, 1.0, force, 1.0, 1.0, 0, neb_force,
                        tangent) != 0 ||
        neb_force[0] != 5.0 || tangent[0] != 0.0 || tangent[1] != 0.0 || tangent[2] != 0.0) {
        fail("flat energy");
    }
    return g_failed ? -1 : 0;
}

static int weighted(void) {
    double r_prev[3] = {0.0, 0.0, 0.0};
    double r[3] = {1.0, 0.0, 0.0};
    double r_next[3] = {1.0, 1.0, 0.0};
    double force[3] = {0.0, -2.0, 0.0};
    double neb_force[3];
    double tangent[3];
    if (cpmdc_neb_force(3, r_prev, r, r_next, 0.0, 1.0, 0.0, force, 1.0, 1.0, 0, neb_force,
                        tangent) != 0) {
        fail("weighted");
        return -1;
    }
    expect_eq(neb_force[0], 0x1.ffffffffffffep-1, "weighted x");
    expect_eq(neb_force[1], -0x1.0000000000001p+0, "weighted y");
    expect_eq(neb_force[2], 0.0, "weighted z");
    {
        const double chord = 1.0 / sqrt(2.0);
        expect_eq(tangent[0], chord, "equal gap force x");
        expect_eq(tangent[1], chord, "equal gap force y");
        expect_eq(tangent[2], 0.0, "equal gap force z");
    }
    if (cpmdc_neb_force(3, r_prev, r, r_next, 0.0, 1.0, 0.0, force, 1.0, 1.0, 1, neb_force,
                        NULL) != 0) {
        fail("weighted climb");
        return -1;
    }
    expect_eq(neb_force[0], 0x1.ffffffffffffep+0, "climb x");
    expect_eq(neb_force[1], -0x1.0000000000000p-51, "climb y");
    expect_eq(neb_force[2], 0.0, "climb z");
    if (cpmdc_neb_force(3, r_prev, r, r_next, 0.0, 1.0, 0.0, force, 1.0, 3.0, 0, neb_force,
                        tangent) != 0) {
        fail("unequal springs");
        return -1;
    }
    expect_eq(neb_force[0], 0x1.3504f333f9de6p+1, "unequal x");
    expect_eq(neb_force[1], 0x1.a827999fcef3p-2, "unequal y");
    expect_eq(neb_force[2], 0.0, "unequal z");
    /* Energies 0, 1, 0 have equal absolute gaps, so both weight branches
     * are the chord. The next two calls put the larger gap on one
     * displacement and then the other. The minimum repeats the tie. */
    if (expect_raw_tangent(0.0, 1.0, 0.0, 1.0, 1.0, "equal gap") != 0 ||
        expect_raw_tangent(0.0, 5.0, 1.0, 4.0, 5.0, "higher image") != 0 ||
        expect_raw_tangent(2.0, 3.0, 0.0, 3.0, 1.0, "lower image") != 0 ||
        expect_raw_tangent(2.0, 0.0, 2.0, 1.0, 1.0, "equal minimum") != 0) {
        return -1;
    }
    return g_failed ? -1 : 0;
}

static int two_atoms(void) {
    double r_prev[6] = {0.0, 0.0, 0.0, 0.0, 1.0, 0.0};
    double r[6] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0};
    double r_next[6] = {1.0, 0.0, 0.0, 0.0, 2.0, 0.0};
    double force[6] = {0.0, 1.0, 0.0, -1.0, 0.0, 2.0};
    double neb_force[6];
    double expect_regular[6] = {0.0, 1.0, 0.0, -1.0, 1.0, 2.0};
    double expect_climb[6] = {0.0, 1.0, 0.0, -1.0, 0.0, 2.0};
    if (cpmdc_neb_force(6, r_prev, r, r_next, 0.0, 0.5, 1.5, force, 0.5, 1.5, 0, neb_force, NULL) !=
        0) {
        fail("two atoms");
        return -1;
    }
    for (int i = 0; i < 6; ++i) {
        if (neb_force[i] != expect_regular[i]) {
            fail("two atom regular");
        }
    }
    if (cpmdc_neb_force(6, r_prev, r, r_next, 0.0, 0.5, 1.5, force, 0.5, 1.5, 1, neb_force, NULL) !=
        0) {
        fail("two atom climb");
        return -1;
    }
    for (int i = 0; i < 6; ++i) {
        if (neb_force[i] != expect_climb[i]) {
            fail("two atom climb value");
        }
    }
    return g_failed ? -1 : 0;
}

static int tiny_tangent(void) {
    double r_prev[1] = {0.0};
    double r[1] = {0.0};
    double r_next[1] = {1e-200};
    double force[1] = {0.0};
    double neb_force[1] = {0.0};
    double tangent[1] = {0.0};
    if (cpmdc_neb_force(1, r_prev, r, r_next, 0.0, 1.0, 2.0, force, 1.0, 1.0, 0, neb_force,
                        tangent) != 0) {
        fail("tiny tangent");
        return -1;
    }
    if (!(fabs(tangent[0] - 1.0) <= 1e-12) || !(neb_force[0] > 0.0) ||
        !(fabs(neb_force[0] / 1e-200 - 1.0) <= 1e-9)) {
        fprintf(stderr, "neb: tiny tangent flushed got force %.17g tangent %.17g\n", neb_force[0],
                tangent[0]);
        fail("tiny tangent flushed");
    }
    return g_failed ? -1 : 0;
}

static int spring_product(void) {
    double r_prev[1] = {-1e308};
    double r[1] = {0.0};
    double r_next[1] = {1e308};
    double force[1] = {1.0};
    double neb_force[1] = {3.0};
    double tangent[1] = {4.0};
    if (cpmdc_neb_force(1, r_prev, r, r_next, 0.0, 1.0, 2.0, force, 1e308, 1e308, 0, neb_force,
                        tangent) != -1 ||
        neb_force[0] != 3.0 || tangent[0] != 4.0) {
        fail("spring product");
    }
    return g_failed ? -1 : 0;
}

static int rejections_write_nothing(void) {
    double r_prev[3] = {0.0, 0.0, 0.0};
    double r[3] = {1.0, 0.0, 0.0};
    double r_next[3] = {3.0, 0.0, 0.0};
    double force[3] = {-4.0, 0.0, 0.0};
    double neb_force[3] = {9.0, 9.0, 9.0};
    double tangent[3] = {8.0, 8.0, 8.0};
    if (cpmdc_neb_force(0, r_prev, r, r_next, 0.0, 1.0, 2.0, force, 2.0, 2.0, 0, neb_force,
                        tangent) != -1 ||
        cpmdc_neb_force(3, NULL, r, r_next, 0.0, 1.0, 2.0, force, 2.0, 2.0, 0, neb_force,
                        tangent) != -1 ||
        cpmdc_neb_force(3, r_prev, r, r_next, 0.0, 1.0, 2.0, force, 2.0, 2.0, 2, neb_force,
                        tangent) != -1 ||
        cpmdc_neb_force(3, r_prev, r, r_next, 0.0, 1.0, 2.0, force, -1.0, 2.0, 0, neb_force,
                        tangent) != -1 ||
        cpmdc_neb_force(3, r_prev, r, r_next, NAN, 1.0, 2.0, force, 2.0, 2.0, 0, neb_force,
                        tangent) != -1 ||
        cpmdc_neb_tangent(3, r_prev, r, r_next, 0.0, 1.0, 2.0, NULL) != -1 ||
        cpmdc_neb_force(3, r_prev, r, r_next, 0.0, 1.0, 2.0, force, 2.0, 2.0, 0, force, tangent) !=
            -1) {
        fail("rejection code");
    }
    if (neb_force[0] != 9.0 || neb_force[1] != 9.0 || tangent[0] != 8.0 || tangent[2] != 8.0) {
        fail("rejection wrote");
    }
    r[0] = NAN;
    if (cpmdc_neb_force(3, r_prev, r, r_next, 0.0, 1.0, 2.0, force, 2.0, 2.0, 0, neb_force,
                        tangent) != -1 ||
        neb_force[0] != 9.0 || tangent[0] != 8.0) {
        fail("nonfinite position wrote");
    }
    r[0] = 1.0;
    if (cpmdc_neb_tangent(3, r_prev, r, r_next, 0.0, 1.0, 2.0, tangent) != 0 || tangent[0] != 1.0 ||
        tangent[1] != 0.0 || tangent[2] != 0.0) {
        fail("tangent alone");
    }
    return g_failed ? -1 : 0;
}

static int bytes_contain(const char *buf, size_t n, const char *name) {
    const size_t name_n = strlen(name);
    if (name_n == 0 || name_n > n) {
        return 0;
    }
    for (size_t i = 0; i + name_n <= n; ++i) {
        if (memcmp(buf + i, name, name_n) == 0) {
            return 1;
        }
    }
    return 0;
}

static int library_omits(const char *path) {
    FILE *fp = fopen(path, "rb");
    if (!fp) {
        fail("open library");
        return -1;
    }
    if (fseek(fp, 0, SEEK_END) != 0) {
        fclose(fp);
        fail("seek library");
        return -1;
    }
    long n = ftell(fp);
    if (n < 0) {
        fclose(fp);
        fail("size library");
        return -1;
    }
    rewind(fp);
    char *buf = malloc((size_t)n + 1u);
    if (!buf || fread(buf, 1, (size_t)n, fp) != (size_t)n) {
        free(buf);
        fclose(fp);
        fail("read library");
        return -1;
    }
    fclose(fp);
    buf[n] = '\0';
    /* Both entry points stay out of libcpmdc. One name would miss the other. */
    const char *names[] = {"cpmdc_neb_force", "cpmdc_neb_tangent"};
    const size_t nbytes = (size_t)n;
    for (size_t s = 0; s < sizeof names / sizeof names[0]; ++s) {
        if (bytes_contain(buf, nbytes, names[s])) {
            fprintf(stderr, "neb: libcpmdc exports %s\n", names[s]);
            free(buf);
            g_failed = 1;
            return -1;
        }
    }
    free(buf);
    return 0;
}

static int wide_index(void) {
    /* A regression check that the last entry is written for a band larger
     * than any small fixed index. The last coordinate is the only one that
     * moves, so a short or early loop leaves it alone. */
    enum { n = 70000 };
    double *r_prev = calloc((size_t)n, sizeof(double));
    double *r = calloc((size_t)n, sizeof(double));
    double *r_next = calloc((size_t)n, sizeof(double));
    double *force = calloc((size_t)n, sizeof(double));
    double *neb_force = calloc((size_t)n, sizeof(double));
    double *tangent = calloc((size_t)n, sizeof(double));
    if (r_prev == NULL || r == NULL || r_next == NULL || force == NULL || neb_force == NULL ||
        tangent == NULL) {
        free(r_prev);
        free(r);
        free(r_next);
        free(force);
        free(neb_force);
        free(tangent);
        fail("wide index alloc");
        return -1;
    }
    r[n - 1] = 1.0;
    r_next[n - 1] = 3.0;
    force[n - 1] = -4.0;
    if (cpmdc_neb_force(n, r_prev, r, r_next, 0.0, 1.0, 2.0, force, 2.0, 2.0, 0, neb_force,
                        tangent) != 0 ||
        tangent[0] != 0.0 || tangent[n / 2] != 0.0 || tangent[n - 1] != 1.0 ||
        neb_force[0] != 0.0 || neb_force[n / 2] != 0.0 || neb_force[n - 1] != 2.0) {
        fail("wide index");
    }
    if (cpmdc_neb_force(n, r_prev, r, r_next, 0.0, 1.0, 2.0, force, 2.0, 2.0, 1, neb_force,
                        NULL) != 0 ||
        neb_force[0] != 0.0 || neb_force[n - 1] != 4.0) {
        fail("wide index climb");
    }
    free(r_prev);
    free(r);
    free(r_next);
    free(force);
    free(neb_force);
    free(tangent);
    return g_failed ? -1 : 0;
}

int main(int argc, char **argv) {
    if (argc < 2) {
        fail("usage: test_neb libcpmdc.so");
        return 1;
    }
    uphill();
    downhill_and_flat();
    weighted();
    two_atoms();
    tiny_tangent();
    spring_product();
    rejections_write_nothing();
    wide_index();
    library_omits(argv[1]);
    if (g_failed) {
        return 1;
    }
    printf("neb ok\n");
    return 0;
}
