#include "cpmdc_bfgs.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int fail(const char *msg) {
    fprintf(stderr, "bfgs: %s\n", msg);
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
    fprintf(stderr, "bfgs: got %.17g want %.17g\n", got, want);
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
        fprintf(stderr, "bfgs: cannot read %s\n", path);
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
    const char *needle = "cpmdc_bfgs_step";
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
        return fail("libcpmdc exports the BFGS step");
    }
    printf("bfgs_stat absent %s\n", needle);
    return 0;
}

static int first_step_exact(void) {
    double x[3] = {1.0, 2.0, 3.0};
    double force[3] = {4.0, -2.0, 6.0};
    double hessian[9];
    double x_prev[3];
    double force_prev[3];
    int ready = 0;
    memset(hessian, 0x7f, sizeof(hessian));
    if (cpmdc_bfgs_step(1, x, force, hessian, x_prev, force_prev, &ready, 2.0, 100.0) != 0) {
        return fail("exact step");
    }
    if (x[0] != 3.0 || x[1] != 1.0 || x[2] != 6.0) {
        return fail("exact position");
    }
    if (hessian[0] != 2.0 || hessian[4] != 2.0 || hessian[8] != 2.0 || hessian[1] != 0.0) {
        return fail("exact hessian");
    }
    if (ready != 1 || x_prev[0] != 1.0 || x_prev[1] != 2.0 || x_prev[2] != 3.0 ||
        force_prev[0] != 4.0 || force_prev[1] != -2.0 || force_prev[2] != 6.0) {
        return fail("exact history");
    }
    return 0;
}

static int capped_step(void) {
    double x[3] = {0.0, 0.0, 0.0};
    double force[3] = {3.0, 4.0, 0.0};
    double hessian[9];
    double x_prev[3];
    double force_prev[3];
    int ready = 0;
    if (cpmdc_bfgs_step(1, x, force, hessian, x_prev, force_prev, &ready, 1.0, 0.2) != 0) {
        return fail("capped step");
    }
    if (!close_to(x[0], 0.12) || !close_to(x[1], 0.16) || !close_to(x[2], 0.0)) {
        return fail("capped position");
    }
    return 0;
}

static int relax(int atoms, const double *k, double alpha, double max_step, int steps,
                 const double *start, const double *want) {
    const int n3 = atoms * 3;
    double *x = calloc((size_t)n3, sizeof(double));
    double *force = calloc((size_t)n3, sizeof(double));
    double *hessian = calloc((size_t)n3 * (size_t)n3, sizeof(double));
    double *x_prev = calloc((size_t)n3, sizeof(double));
    double *force_prev = calloc((size_t)n3, sizeof(double));
    if (x == NULL || force == NULL || hessian == NULL || x_prev == NULL || force_prev == NULL) {
        free(x);
        free(force);
        free(hessian);
        free(x_prev);
        free(force_prev);
        return fail("relax allocation");
    }
    memcpy(x, start, (size_t)n3 * sizeof(double));
    int ready = 0;
    int bad = 0;
    for (int step = 0; step < steps; ++step) {
        for (int i = 0; i < n3; ++i) {
            force[i] = -k[i % 3] * x[i];
        }
        if (cpmdc_bfgs_step(atoms, x, force, hessian, x_prev, force_prev, &ready, alpha,
                            max_step) != 0) {
            bad = 1;
            break;
        }
    }
    if (!bad) {
        for (int i = 0; i < n3; ++i) {
            if (!close_to(x[i], want[i])) {
                bad = 1;
                break;
            }
        }
    }
    free(x);
    free(force);
    free(hessian);
    free(x_prev);
    free(force_prev);
    return bad ? fail("relax") : 0;
}

static int matches_ase(void) {
    const double k1[3] = {1.0, 1.0, 1.0};
    const double iso0[3] = {1.0, 0.2, -0.3};
    const double iso2[3] = {0.6237116526465611, 0.1247423305293122, -0.1871134957939683};
    const double k3[3] = {1.0, 2.0, 3.0};
    const double aniso3[3] = {0.1055381042921307, -0.04499636861678204, 0.06963533953351637};
    const double pair0[6] = {0.3, 0.0, 0.0, 0.0, 0.5, 0.1};
    const double pair2[6] = {5.2912898646362005e-02, 1.2140457643992252e-17, -3.6087573575885059e-19,
                             -5.8543644573347667e-19, 8.8188164410603315e-02, 1.7637632882120682e-02};
    if (relax(1, k1, 4.0, 0.2, 2, iso0, iso2) != 0) {
        return fail("isotropic");
    }
    if (relax(1, k3, 4.0, 0.5, 3, iso0, aniso3) != 0) {
        return fail("anisotropic");
    }
    if (relax(2, k1, 3.0, 0.25, 2, pair0, pair2) != 0) {
        return fail("two atoms");
    }
    return 0;
}

static int skip_tiny_move(void) {
    double hessian[9] = {2.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 2.0};
    double x[3] = {0.0, 0.0, 0.0};
    double x_prev[3] = {1e-8, 0.0, 0.0};
    double force[3] = {1.0, 0.0, 0.0};
    double force_prev[3] = {0.0, 0.0, 0.0};
    int ready = 1;
    if (cpmdc_bfgs_step(1, x, force, hessian, x_prev, force_prev, &ready, 9.0, 10.0) != 0) {
        return fail("skip call");
    }
    if (hessian[0] != 2.0 || hessian[1] != 0.0 || hessian[4] != 2.0 || x[0] != 0.5) {
        return fail("skip values");
    }
    return 0;
}

static int applies_rank_two(void) {
    double hessian[9] = {2.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 2.0};
    double x[3] = {1.0, 0.0, 0.0};
    double x_prev[3] = {0.0, 0.0, 0.0};
    double force[3] = {0.0, 0.0, 0.0};
    double force_prev[3] = {1.0, 0.0, 0.0};
    int ready = 1;
    if (cpmdc_bfgs_step(1, x, force, hessian, x_prev, force_prev, &ready, 9.0, 10.0) != 0) {
        return fail("rank two call");
    }
    if (hessian[0] != 1.0 || hessian[4] != 2.0 || hessian[8] != 2.0 || x[0] != 1.0) {
        return fail("rank two values");
    }
    return 0;
}

static int near_scaled(double got, double want) {
    const double tol = fabs(want) * 1e-8;
    if (fabs(got - want) <= tol) {
        return 1;
    }
    fprintf(stderr, "bfgs: got %.17g want %.17g\n", got, want);
    return 0;
}

static int scaled_hessian(void) {
    const double scales[5] = {1.0, 1e-6, 1e-15, 1e-18, 1e15};
    const double capped0 = 0.4 / sqrt(5.0);
    const double capped1 = -0.2 / sqrt(5.0);
    for (int index = 0; index < 5; ++index) {
        const double scale = scales[index];
        double hessian[9] = {2.0 * scale, scale, 0.0, scale, 2.0 * scale, 0.0, 0.0, 0.0, 3.0 * scale};
        double x[3] = {0.0, 0.0, 0.0};
        double x_prev[3] = {0.0, 0.0, 0.0};
        double force[3] = {1.0, 0.0, 0.0};
        double force_prev[3] = {0.0, 0.0, 0.0};
        int ready = 1;
        if (cpmdc_bfgs_step(1, x, force, hessian, x_prev, force_prev, &ready, 1.0, 0.2) != 0) {
            fprintf(stderr, "bfgs: scaled call %.17g\n", scale);
            return 1;
        }
        const double newton0 = (2.0 / 3.0) / scale;
        const double newton1 = (-1.0 / 3.0) / scale;
        const double length = hypot(newton0, newton1);
        const double want0 = length >= 0.2 ? capped0 : newton0;
        const double want1 = length >= 0.2 ? capped1 : newton1;
        if (!near_scaled(x[0], want0) || !near_scaled(x[1], want1) || !near_scaled(x[2], 0.0)) {
            fprintf(stderr, "bfgs: scaled position %.17g\n", scale);
            return 1;
        }
    }
    return 0;
}

static int indefinite_hessian(void) {
    double hessian[9] = {2.0, 0.0, 0.0, 0.0, -4.0, 0.0, 0.0, 0.0, 3.0};
    double x[3] = {0.0, 0.0, 0.0};
    double x_prev[3] = {0.0, 0.0, 0.0};
    double force[3] = {1.0, 2.0, -1.0};
    double force_prev[3] = {0.0, 0.0, 0.0};
    int ready = 1;
    if (cpmdc_bfgs_step(1, x, force, hessian, x_prev, force_prev, &ready, 1.0, 10.0) != 0) {
        return fail("indefinite call");
    }
    if (!close_to(x[0], 0.5) || !close_to(x[1], 0.5) || !close_to(x[2], -1.0 / 3.0)) {
        return fail("indefinite position");
    }
    return 0;
}

static int max_abs_not_curvature(void) {
    const double shift = ldexp(1.0, -24);
    const double diag = ldexp(1.0, 50);
    double hessian[9] = {diag, 0.0, 0.0, 0.0, diag, 0.0, 0.0, 0.0, diag};
    double saved[9];
    double x[3] = {0.0, 0.0, 0.0};
    double x_prev[3] = {-shift, -shift, -shift};
    double force[3] = {1.0, 0.0, 0.0};
    double force_prev[3] = {1.0 + ldexp(1.0, 24), 0.0, 0.0};
    int ready = 1;
    memcpy(saved, hessian, sizeof(saved));
    if (cpmdc_bfgs_step(1, x, force, hessian, x_prev, force_prev, &ready, 1.0, 1.0) != 0) {
        return fail("max abs call");
    }
    if (!same_doubles(hessian, saved, 9) || x[0] != ldexp(1.0, -50) || x[1] != 0.0 || x[2] != 0.0) {
        return fail("max abs values");
    }
    return 0;
}

static int rejects_bad_hessian(void) {
    double x[3] = {1.0, 2.0, 3.0};
    double force[3] = {1.0, 0.0, 0.0};
    double hessian[9] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double zeros[9] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double x_prev[3] = {1.0, 2.0, 3.0};
    double force_prev[3] = {4.0, 5.0, 6.0};
    const double x0[3] = {1.0, 2.0, 3.0};
    const double fprev[3] = {4.0, 5.0, 6.0};
    int ready = 1;
    if (cpmdc_bfgs_step(1, x, force, hessian, x_prev, force_prev, &ready, 1.0, 0.2) != -1 ||
        !same_doubles(x, x0, 3) || !same_doubles(hessian, zeros, 9) || !same_doubles(x_prev, x0, 3) ||
        !same_doubles(force_prev, fprev, 3) || ready != 1) {
        return fail("all zero hessian");
    }
    hessian[1] = NAN;
    if (cpmdc_bfgs_step(1, x, force, hessian, x_prev, force_prev, &ready, 1.0, 0.2) != -1 ||
        !same_doubles(x, x0, 3) || isfinite(hessian[1]) || ready != 1) {
        return fail("non finite hessian");
    }
    return 0;
}

static int rejects(void) {
    double x[3] = {1.0, 0.0, 0.0};
    double force[3] = {0.0, 1.0, 0.0};
    double hessian[9] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
    double x_prev[3] = {0.0, 0.0, 0.0};
    double force_prev[3] = {0.0, 0.0, 0.0};
    int ready = 1;
    const double x0[3] = {1.0, 0.0, 0.0};
    const double h0[9] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
    if (cpmdc_bfgs_step(1, x, force, hessian, x_prev, force_prev, &ready, 1.0, 1.0) != -1 ||
        !same_doubles(x, x0, 3) || !same_doubles(hessian, h0, 9) || ready != 1) {
        return fail("zero curvature product");
    }
    if (cpmdc_bfgs_step(1, x, force, hessian, x, force_prev, &ready, 1.0, 1.0) != -1 ||
        !same_doubles(x, x0, 3)) {
        return fail("overlap");
    }
    hessian[0] = 0.0;
    x_prev[0] = 1.0;
    force[1] = 0.0;
    force[0] = 1.0;
    if (cpmdc_bfgs_step(1, x, force, hessian, x_prev, force_prev, &ready, 1.0, 1.0) != -1 ||
        x[0] != 1.0 || hessian[0] != 0.0 || ready != 1) {
        return fail("zero eigenvalue");
    }
    ready = 2;
    if (cpmdc_bfgs_step(1, x, force, hessian, x_prev, force_prev, &ready, 1.0, 1.0) != -1 ||
        ready != 2) {
        return fail("ready");
    }
    ready = 0;
    force[0] = NAN;
    if (cpmdc_bfgs_step(1, x, force, hessian, x_prev, force_prev, &ready, 1.0, 1.0) != -1 ||
        ready != 0) {
        return fail("non finite force");
    }
    force[0] = 1.0;
    if (cpmdc_bfgs_step(0, x, force, hessian, x_prev, force_prev, &ready, 1.0, 1.0) != -1 ||
        cpmdc_bfgs_step(1, x, force, hessian, x_prev, force_prev, &ready, -1.0, 1.0) != -1 ||
        cpmdc_bfgs_step(1, NULL, force, hessian, x_prev, force_prev, &ready, 1.0, 1.0) != -1) {
        return fail("arguments");
    }
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 2) {
        return fail("missing library path");
    }
    if (first_step_exact() || capped_step() || matches_ase() || skip_tiny_move() ||
        applies_rank_two() || scaled_hessian() || indefinite_hessian() || max_abs_not_curvature() ||
        rejects_bad_hessian() || rejects() || library_has_no_symbol(argv[1])) {
        return 1;
    }
    return 0;
}
