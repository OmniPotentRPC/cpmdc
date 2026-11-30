#include "cpmdc_baoab.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int g_failed = 0;

static void fail(const char *message) {
    fprintf(stderr, "baoab: %s\n", message);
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
    fprintf(stderr, "baoab: %s got %.17g expect %.17g\n", label, got, expect);
    g_failed = 1;
    return -1;
}

static void fill(double *values, int n, double value) {
    for (int i = 0; i < n; ++i) {
        values[i] = value;
    }
}

static int coefficients_match(void) {
    double decay = 0.0;
    double noise = 0.0;
    if (cpmdc_baoab_coefficients(0.1, 1.0, 1.0, 1.0, &decay, &noise) != 0) {
        fail("coefficients");
        return -1;
    }
    expect_eq(decay, 0x1.cf46d99d52b3ap-1, "decay");
    expect_eq(noise, 0x1.b3f9b640f5c31p-2, "noise");
    double saved_decay = decay;
    double saved_noise = noise;
    if (cpmdc_baoab_coefficients(-0.1, 1.0, 1.0, 1.0, &decay, &noise) != -1 ||
        cpmdc_baoab_coefficients(0.1, -1.0, 1.0, 1.0, &decay, &noise) != -1 ||
        cpmdc_baoab_coefficients(0.1, 1.0, -1.0, 1.0, &decay, &noise) != -1 ||
        cpmdc_baoab_coefficients(0.1, 1.0, 1.0, 0.0, &decay, &noise) != -1 ||
        cpmdc_baoab_coefficients(0.1, 1.0, 1.0, 1.0, NULL, &noise) != -1 ||
        cpmdc_baoab_coefficients(0.1, 1.0, 1.0, 1.0, &decay, &decay) != -1 ||
        cpmdc_baoab_coefficients(NAN, 1.0, 1.0, 1.0, &decay, &noise) != -1) {
        fail("coefficient rejection");
    }
    if (decay != saved_decay || noise != saved_noise) {
        fail("coefficient rejection wrote");
    }
    if (cpmdc_baoab_coefficients(0.5, 0.0, 0.0, 2.0, &decay, &noise) != 0 || decay != 1.0 ||
        noise != 0.0) {
        fail("zero friction coefficients");
    }
    if (cpmdc_baoab_coefficients(0.1, 1.0, 1.0, 2.0, &decay, &noise) != 0 ||
        decay != 0x1.cf46d99d52b3ap-1 || noise != 0x1.3447fbf1530e5p-2) {
        fail("mass 2 coefficients");
    }
    if (cpmdc_baoab_coefficients(0.1, 1.0, 1.0, 3.0, &decay, &noise) != 0 ||
        decay != 0x1.cf46d99d52b3ap-1 || noise != 0x1.f76bcb613c1e1p-3) {
        fail("mass 3 coefficients");
    }
    if (cpmdc_baoab_coefficients(1e-8, 1e308, 1e-8, 1e-8, &decay, &noise) != 0 ||
        decay != 0x1.fffffffffffffp-1 || noise != 0x1.ba66ec32acb5fp+498) {
        fail("tiny mass coefficients");
    }
    if (cpmdc_baoab_coefficients(1.0, 1e308, 1.0, 1e-8, &decay, &noise) != 0 ||
        decay != 0x1.78b56362cef38p-2 || noise != 0x1.b1750388c6c85p+524) {
        fail("large temperature coefficients");
    }
    return g_failed ? -1 : 0;
}

static int one_particle(void) {
    const double mass = 1.0;
    double force[3] = {-1.0, 0.0, 0.0};
    double x[3] = {1.0, 0.0, 0.0};
    double v[3] = {0.0, 0.0, 0.0};
    double normal[3] = {0.5, 0.0, 0.0};
    if (cpmdc_baoab_advance(1, 0.1, 1.0, 1.0, &mass, force, x, v, normal) != 0) {
        fail("advance");
        return -1;
    }
    force[0] = -x[0];
    if (cpmdc_baoab_complete(1, 0.1, &mass, force, v) != 0) {
        fail("complete");
        return -1;
    }
    expect_eq(x[0], 0x1.018178ddf8271p+0, "x");
    expect_eq(v[0], 0x1.e0a2b4c49d856p-4, "v");
    expect_eq(x[1], 0.0, "x1");
    expect_eq(v[2], 0.0, "v2");
    return g_failed ? -1 : 0;
}

static int cold_step_ignores_samples(void) {
    const double mass = 1.0;
    double force[3] = {-1.0, 0.0, 0.0};
    double x[3] = {1.0, 0.0, 0.0};
    double v[3] = {0.0, 0.0, 0.0};
    double normal[3] = {NAN, NAN, NAN};
    if (cpmdc_baoab_advance(1, 0.1, 0.0, 1.0, &mass, force, x, v, normal) != 0) {
        fail("cold advance");
        return -1;
    }
    force[0] = -x[0];
    if (cpmdc_baoab_complete(1, 0.1, &mass, force, v) != 0) {
        fail("cold complete");
        return -1;
    }
    expect_eq(x[0], 0x1.fd8fd2a7ed3bcp-1, "cold x");
    expect_eq(v[0], -0x1.8522ab4ee65fcp-4, "cold v");
    return g_failed ? -1 : 0;
}

static int verlet_step(void) {
    const double mass = 2.0;
    double force[3] = {4.0, 0.0, 0.0};
    double x[3] = {0.0, 0.0, 0.0};
    double v[3] = {1.0, 0.0, 0.0};
    double normal[3] = {NAN, NAN, NAN};
    if (cpmdc_baoab_advance(1, 0.5, 0.0, 0.0, &mass, force, x, v, NULL) != 0) {
        fail("verlet advance");
        return -1;
    }
    if (x[0] != 0.75 || v[0] != 1.5) {
        fail("verlet half");
    }
    force[0] = -2.0;
    if (cpmdc_baoab_complete(1, 0.5, &mass, force, v) != 0 || x[0] != 0.75 || v[0] != 1.25) {
        fail("verlet complete");
    }
    double x_null[3] = {0.75, 0.0, 0.0};
    double v_null[3] = {1.25, 0.0, 0.0};
    double x_nan[3] = {0.75, 0.0, 0.0};
    double v_nan[3] = {1.25, 0.0, 0.0};
    if (cpmdc_baoab_advance(1, 0.5, 0.0, 0.0, &mass, force, x_null, v_null, NULL) != 0 ||
        cpmdc_baoab_advance(1, 0.5, 0.0, 0.0, &mass, force, x_nan, v_nan, normal) != 0 ||
        x_nan[0] != x_null[0] || v_nan[0] != v_null[0]) {
        fail("verlet read a sample");
    }
    return g_failed ? -1 : 0;
}

static int rejections_write_nothing(void) {
    const double mass[2] = {1.0, 2.0};
    double force[6];
    double x[6];
    double v[6];
    double normal[6];
    fill(force, 6, 0.25);
    fill(x, 6, 0.5);
    fill(v, 6, -0.25);
    fill(normal, 6, 0.125);
    double x0[6];
    double v0[6];
    memcpy(x0, x, sizeof x);
    memcpy(v0, v, sizeof v);
    if (cpmdc_baoab_advance(0, 0.1, 1.0, 1.0, mass, force, x, v, normal) != -1 ||
        cpmdc_baoab_advance(1, -0.1, 1.0, 1.0, mass, force, x, v, normal) != -1 ||
        cpmdc_baoab_advance(1, 0.1, 1.0, 1.0, NULL, force, x, v, normal) != -1 ||
        cpmdc_baoab_advance(1, 0.1, 1.0, 1.0, mass, force, x, v, NULL) != -1 ||
        cpmdc_baoab_complete(1, -0.1, mass, force, v) != -1 ||
        cpmdc_baoab_complete(1, 0.1, mass, force, NULL) != -1) {
        fail("argument rejection");
    }
    force[1] = NAN;
    if (cpmdc_baoab_advance(1, 0.1, 1.0, 1.0, mass, force, x, v, normal) != -1) {
        fail("nonfinite force");
    }
    force[1] = 0.25;
    normal[0] = NAN;
    if (cpmdc_baoab_advance(1, 0.1, 1.0, 1.0, mass, force, x, v, normal) != -1) {
        fail("nonfinite sample");
    }
    normal[0] = 0.125;
    if (cpmdc_baoab_advance(1, 0.1, 1.0, 1.0, mass, force, x, x, normal) != -1) {
        fail("overlap");
    }
    if (memcmp(x, x0, sizeof x) != 0 || memcmp(v, v0, sizeof v) != 0) {
        fail("rejection wrote");
    }
    return g_failed ? -1 : 0;
}

static int two_atoms(void) {
    const double mass[2] = {1.0, 2.0};
    double force[6] = {-1.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double x[6] = {1.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double v[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double normal[6] = {0.5, 0.0, 0.0, 0.0, 0.0, 0.0};
    if (cpmdc_baoab_advance(2, 0.1, 1.0, 1.0, mass, force, x, v, normal) != 0) {
        fail("two advance");
        return -1;
    }
    force[0] = -x[0];
    if (cpmdc_baoab_complete(2, 0.1, mass, force, v) != 0) {
        fail("two complete");
        return -1;
    }
    expect_eq(x[0], 0x1.018178ddf8271p+0, "atom0 x");
    expect_eq(v[0], 0x1.e0a2b4c49d856p-4, "atom0 v");
    expect_eq(x[3], 0.0, "atom1 x");
    expect_eq(v[3], 0.0, "atom1 v");
    return g_failed ? -1 : 0;
}

static int several_atoms(void) {
    const double mass[3] = {2.0, 3.0, 4.0};
    double force[9] = {
        0.5, -0.25, 0.125, -0.5, 0.75, -0.125, 1.0, -1.5, 0.25,
    };
    double x[9] = {
        0.2, -0.3, 0.4, -0.5, 0.6, -0.7, 0.8, -0.9, 1.1,
    };
    double v[9] = {
        0.1, -0.2, 0.3, -0.4, 0.5, -0.6, 0.7, -0.8, 0.9,
    };
    const double normal[9] = {
        0.3, -0.4, 0.5, -0.6, 0.7, -0.8, 0.9, -1.0, 1.1,
    };
    if (cpmdc_baoab_advance(3, 0.1, 1.0, 1.0, mass, force, x, v, normal) != 0) {
        fail("several advance");
        return -1;
    }
    const double force2[9] = {
        -0.2, 0.1, -0.05, 0.3, -0.2, 0.15, -0.4, 0.25, -0.1,
    };
    if (cpmdc_baoab_complete(3, 0.1, mass, force2, v) != 0) {
        fail("several complete");
        return -1;
    }
    static const double expect_x[9] = {
        0x1.b8cacb2cb3129p-3,  -0x1.4d7b0f9b6e682p-2, 0x1.bedebf4b859f9p-2,
        -0x1.17b003d5c12dep-1, 0x1.5098adc185af7p-1,  -0x1.88cb4a739a0d0p-1,
        0x1.c13fbbb90e30fp-1,  -0x1.fa2cd263032d7p-1, 0x1.329e0434d193bp+0,
    };
    static const double expect_v[9] = {
        0x1.7f340873c0026p-3,  -0x1.37daa8c8772d4p-2, 0x1.b1b8dd6b8f2fap-2,
        -0x1.061fdf7910c2dp-1, 0x1.43d2449cbccc7p-1,  -0x1.7a55deaf49decp-1,
        0x1.a99e817f5942ep-1,  -0x1.e6b3a2ef72c0ap-1, 0x1.0cd335680d9e1p+0,
    };
    for (int i = 0; i < 9; ++i) {
        if (x[i] != expect_x[i]) {
            fprintf(stderr, "baoab: x[%d] got %a expect %a\n", i, x[i], expect_x[i]);
            g_failed = 1;
        }
        if (v[i] != expect_v[i]) {
            fprintf(stderr, "baoab: v[%d] got %a expect %a\n", i, v[i], expect_v[i]);
            g_failed = 1;
        }
    }
    return g_failed ? -1 : 0;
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
    const char *name = "cpmdc_baoab_advance";
    const size_t name_n = strlen(name);
    int found = 0;
    for (long i = 0; i + (long)name_n <= n; ++i) {
        if (memcmp(buf + i, name, name_n) == 0) {
            found = 1;
            break;
        }
    }
    free(buf);
    if (found) {
        fail("libcpmdc exports the baoab step");
        return -1;
    }
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 2) {
        fail("usage: test_baoab libcpmdc.so");
        return 1;
    }
    coefficients_match();
    one_particle();
    cold_step_ignores_samples();
    verlet_step();
    rejections_write_nothing();
    two_atoms();
    several_atoms();
    library_omits(argv[1]);
    if (g_failed) {
        return 1;
    }
    printf("baoab ok\n");
    return 0;
}
