#include "cpmdc_lbfgs.h"

#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int fail(const char *msg) {
    fprintf(stderr, "lbfgs: %s\n", msg);
    return 1;
}

static int near(double got, double want) {
    return fabs(got - want) <= 1e-9;
}

static int library_has_no_symbol(const char *path) {
    FILE *file = fopen(path, "rb");
    if (file == NULL) {
        fprintf(stderr, "lbfgs: cannot read %s\n", path);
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
    const char *needle = "cpmdc_lbfgs_step";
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
        return fail("libcpmdc exports the L-BFGS step");
    }
    printf("lbfgs_stat absent %s\n", needle);
    return 0;
}

static int first_and_second(void) {
    const int memory = 5;
    double s[15] = {0};
    double y[15] = {0};
    double rho[5] = {0};
    double x[3] = {2.0, 2.0, 0.0};
    double force[3] = {-2.0, -8.0, 0.0};
    double x_prev[3] = {0};
    double g_prev[3] = {0};
    int stored = 0;
    int have_prev = 0;
    if (cpmdc_lbfgs_step(1, memory, force, x, s, y, rho, &stored, x_prev, g_prev, &have_prev,
                         100.0, 1.0) != 0) {
        return fail("first step");
    }
    if (stored != 0 || have_prev != 1 || !near(x[0], 0.0) || !near(x[1], -6.0) ||
        !near(x[2], 0.0) || !near(x_prev[0], 2.0) || !near(g_prev[0], 2.0) ||
        !near(g_prev[1], 8.0)) {
        return fail("first step values");
    }
    force[0] = -x[0];
    force[1] = -4.0 * x[1];
    force[2] = 0.0;
    if (cpmdc_lbfgs_step(1, memory, force, x, s, y, rho, &stored, x_prev, g_prev, &have_prev,
                         100.0, 1.0) != 0) {
        return fail("second step");
    }
    if (stored != 1 || !near(rho[0], 0.0038461538461538464) ||
        !near(x[0], 1.086141873690512) || !near(x[1], -0.067883867105656748) ||
        !near(x[2], 0.0)) {
        fprintf(stderr, "lbfgs: second x %.17g %.17g rho %.17g stored %d\n", x[0], x[1], rho[0],
                stored);
        return fail("second step values");
    }
    return 0;
}

static int clip_and_curvature(void) {
    const int memory = 2;
    double s[6] = {0};
    double y[6] = {0};
    double rho[2] = {0};
    double x[3] = {2.0, 0.0, 0.0};
    double force[3] = {-2.0, 0.0, 0.0};
    double x_prev[3] = {0};
    double g_prev[3] = {0};
    int stored = 0;
    int have_prev = 0;
    if (cpmdc_lbfgs_step(1, memory, force, x, s, y, rho, &stored, x_prev, g_prev, &have_prev, 0.2,
                         1.0) != 0) {
        return fail("clip");
    }
    if (!near(x[0], 1.8) || x[1] != 0.0 || stored != 0) {
        return fail("clip values");
    }
    x[0] = 1.0;
    x[1] = 0.0;
    x[2] = 0.0;
    force[0] = 1.0;
    x_prev[0] = 0.0;
    g_prev[0] = 1.0;
    g_prev[1] = 0.0;
    g_prev[2] = 0.0;
    have_prev = 1;
    stored = 0;
    if (cpmdc_lbfgs_step(1, memory, force, x, s, y, rho, &stored, x_prev, g_prev, &have_prev, 10.0,
                         1.0) != 0) {
        return fail("negative curvature");
    }
    if (stored != 0 || !near(x[0], 2.0) || have_prev != 1) {
        return fail("negative curvature values");
    }
    return 0;
}

static int drop_oldest(void) {
    double s[3] = {0};
    double y[3] = {0};
    double rho = 0.0;
    double x[3] = {2.0, 0.0, 0.0};
    double force[3] = {-2.0, 0.0, 0.0};
    double x_prev[3] = {0};
    double g_prev[3] = {0};
    int stored = 0;
    int have_prev = 0;
    if (cpmdc_lbfgs_step(1, 1, force, x, s, y, &rho, &stored, x_prev, g_prev, &have_prev, 10.0,
                         1.0) != 0) {
        return fail("drop first");
    }
    force[0] = 0.0;
    if (cpmdc_lbfgs_step(1, 1, force, x, s, y, &rho, &stored, x_prev, g_prev, &have_prev, 10.0,
                         1.0) != 0) {
        return fail("drop store");
    }
    if (stored != 1 || !near(rho, 0.25) || !near(s[0], -2.0)) {
        return fail("drop stored pair");
    }
    x[0] = 1.0;
    force[0] = -1.0;
    if (cpmdc_lbfgs_step(1, 1, force, x, s, y, &rho, &stored, x_prev, g_prev, &have_prev, 10.0,
                         1.0) != 0) {
        return fail("drop replace");
    }
    if (stored != 1 || !near(rho, 1.0) || !near(s[0], 1.0) || !near(x[0], 0.0)) {
        fprintf(stderr, "lbfgs: drop rho %.17g s %.17g x %.17g\n", rho, s[0], x[0]);
        return fail("drop replaced pair");
    }
    return 0;
}

static int quadratic(void) {
    const int memory = 4;
    double s[12] = {0};
    double y[12] = {0};
    double rho[4] = {0};
    double x[3] = {1.5, -0.75, 0.25};
    double x_prev[3] = {0};
    double g_prev[3] = {0};
    int stored = 0;
    int have_prev = 0;
    const double r0 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
    for (int step = 0; step < 12; ++step) {
        double force[3] = {-x[0], -4.0 * x[1], -x[2]};
        if (cpmdc_lbfgs_step(1, memory, force, x, s, y, rho, &stored, x_prev, g_prev, &have_prev,
                             0.5, 1.0) != 0) {
            return fail("quadratic step");
        }
    }
    const double r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
    printf("lbfgs_stat quadratic_r2 %.17g\n", r2);
    if (!isfinite(r2) || !(r2 < 1e-6) || !(r2 < r0)) {
        return fail("quadratic radius");
    }
    return 0;
}

static int same_doubles(const double *got, const double *want, int n) {
    for (int i = 0; i < n; ++i) {
        if (got[i] != want[i]) {
            return 0;
        }
    }
    return 1;
}

static double step_norm(const double *x) {
    return sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]);
}

static int clear_step(double x[3], double s[3], double y[3], double *rho, double x_prev[3],
                      double g_prev[3], int *stored, int *have_prev) {
    memset(x, 0, 3 * sizeof(double));
    memset(s, 0, 3 * sizeof(double));
    memset(y, 0, 3 * sizeof(double));
    memset(x_prev, 0, 3 * sizeof(double));
    memset(g_prev, 0, 3 * sizeof(double));
    *rho = 0.0;
    *stored = 0;
    *have_prev = 0;
    return 0;
}

static int scale_overflow_clips(void) {
    double s[3];
    double y[3];
    double rho = 0.0;
    double x[3];
    double x_prev[3];
    double g_prev[3];
    int stored = 0;
    int have_prev = 0;
    double force[3] = {-1e200, 0.0, 0.0};
    clear_step(x, s, y, &rho, x_prev, g_prev, &stored, &have_prev);
    if (cpmdc_lbfgs_step(1, 1, force, x, s, y, &rho, &stored, x_prev, g_prev, &have_prev, 1.0,
                         1e200) != 0 ||
        x[0] != -1.0 || x[1] != 0.0 || x[2] != 0.0) {
        fprintf(stderr, "lbfgs: huge scale x %.17g %.17g %.17g\n", x[0], x[1], x[2]);
        return fail("huge scale clip");
    }
    force[0] = -2.0;
    clear_step(x, s, y, &rho, x_prev, g_prev, &stored, &have_prev);
    if (cpmdc_lbfgs_step(1, 1, force, x, s, y, &rho, &stored, x_prev, g_prev, &have_prev, 0.2,
                         DBL_MAX) != 0 ||
        x[0] != -0.2 || x[1] != 0.0 || x[2] != 0.0 || step_norm(x) != 0.2) {
        fprintf(stderr, "lbfgs: max scale x %.17g norm %.17g\n", x[0], step_norm(x));
        return fail("max scale clip");
    }
    force[0] = -DBL_MAX;
    force[1] = -DBL_MAX;
    force[2] = 0.0;
    clear_step(x, s, y, &rho, x_prev, g_prev, &stored, &have_prev);
    const double component = -1.5 / sqrt(2.0);
    if (cpmdc_lbfgs_step(1, 1, force, x, s, y, &rho, &stored, x_prev, g_prev, &have_prev, 1.5,
                         1.0) != 0 ||
        x[0] != component || x[1] != component || x[2] != 0.0) {
        fprintf(stderr, "lbfgs: dblmax x %.17g %.17g %.17g\n", x[0], x[1], x[2]);
        return fail("dblmax components");
    }
    force[0] = 1e300;
    force[1] = 1e300;
    force[2] = 1e300;
    clear_step(x, s, y, &rho, x_prev, g_prev, &stored, &have_prev);
    if (cpmdc_lbfgs_step(1, 1, force, x, s, y, &rho, &stored, x_prev, g_prev, &have_prev, 0.2,
                         1.0) != 0 ||
        !isfinite(x[0]) || !isfinite(x[1]) || !isfinite(x[2]) || step_norm(x) != 0.2) {
        fprintf(stderr, "lbfgs: e300 x %.17g %.17g %.17g norm %.17g\n", x[0], x[1], x[2],
                step_norm(x));
        return fail("large finite norm");
    }
    return 0;
}

static int wide_limit_bits(void) {
    double s[3];
    double y[3];
    double rho = 0.0;
    double x[3];
    double x_prev[3];
    double g_prev[3];
    int stored = 0;
    int have_prev = 0;
    const double pow_h0 = ldexp(1.0, 1000);
    const double pow_force = -ldexp(1.0, 100);
    double force[3] = {pow_force, 0.0, 0.0};
    const double neg_max[3] = {-DBL_MAX, 0.0, 0.0};
    clear_step(x, s, y, &rho, x_prev, g_prev, &stored, &have_prev);
    if (cpmdc_lbfgs_step(1, 1, force, x, s, y, &rho, &stored, x_prev, g_prev, &have_prev, DBL_MAX,
                         pow_h0) != 0 ||
        memcmp(x, neg_max, sizeof neg_max) != 0) {
        fprintf(stderr, "lbfgs: pow2 max x %.17g\n", x[0]);
        return fail("pow2 max step");
    }
    force[0] = -1e200;
    clear_step(x, s, y, &rho, x_prev, g_prev, &stored, &have_prev);
    if (cpmdc_lbfgs_step(1, 1, force, x, s, y, &rho, &stored, x_prev, g_prev, &have_prev, DBL_MAX,
                         1e200) != 0 ||
        memcmp(x, neg_max, sizeof neg_max) != 0) {
        fprintf(stderr, "lbfgs: e200 max x %.17g\n", x[0]);
        return fail("e200 max step");
    }
    force[0] = pow_force;
    force[1] = pow_force;
    clear_step(x, s, y, &rho, x_prev, g_prev, &stored, &have_prev);
    const double component = (DBL_MAX / sqrt(2.0)) * -1.0;
    const double two_axis[3] = {component, component, 0.0};
    if (cpmdc_lbfgs_step(1, 1, force, x, s, y, &rho, &stored, x_prev, g_prev, &have_prev, DBL_MAX,
                         pow_h0) != 0 ||
        memcmp(x, two_axis, sizeof two_axis) != 0) {
        fprintf(stderr, "lbfgs: pow2 two x %.17g %.17g\n", x[0], x[1]);
        return fail("pow2 two axis");
    }
    double hist_s[3] = {ldexp(1.0, 100), 0.0, 0.0};
    double hist_y[3] = {ldexp(1.0, -100), 0.0, 0.0};
    double hist_rho = 1.0;
    double hist_force[3] = {-ldexp(1.0, 100), -ldexp(1.0, 900), 0.0};
    const double pair_expect[3] = {-ldexp(DBL_MAX, -800), -DBL_MAX, 0.0};
    clear_step(x, s, y, &rho, x_prev, g_prev, &stored, &have_prev);
    stored = 1;
    if (cpmdc_lbfgs_step(1, 1, hist_force, x, hist_s, hist_y, &hist_rho, &stored, x_prev, g_prev,
                         &have_prev, DBL_MAX, 1.0) != 0 ||
        memcmp(x, pair_expect, sizeof pair_expect) != 0) {
        fprintf(stderr, "lbfgs: pair max x %.17g %.17g\n", x[0], x[1]);
        return fail("pair max step");
    }
    return 0;
}

static int pair_scale_overflow(void) {
    double s[3] = {ldexp(1.0, 100), 0.0, 0.0};
    double y[3] = {ldexp(1.0, -100), 0.0, 0.0};
    double rho = 1.0;
    double x[3] = {0.0, 0.0, 0.0};
    double x_prev[3] = {0.0, 0.0, 0.0};
    double g_prev[3] = {0.0, 0.0, 0.0};
    double force[3] = {-ldexp(1.0, 100), -ldexp(1.0, 900), 0.0};
    int stored = 1;
    int have_prev = 0;
    if (cpmdc_lbfgs_step(1, 1, force, x, s, y, &rho, &stored, x_prev, g_prev, &have_prev, 1.0,
                         1.0) != 0 ||
        x[0] != -ldexp(1.0, -800) || x[1] != -1.0 || x[2] != 0.0) {
        fprintf(stderr, "lbfgs: pair overflow x %.17g %.17g %.17g\n", x[0], x[1], x[2]);
        return fail("pair scale overflow");
    }
    return 0;
}

static int rejected(void) {
    double s[6] = {1, 2, 3, 4, 5, 6};
    double y[6] = {1, 0, 0, 0, 1, 0};
    double rho[2] = {1, 1};
    double x[3] = {1, 2, 3};
    double force[3] = {-1, 0, 0};
    double x_prev[3] = {0, 0, 0};
    double g_prev[3] = {0, 0, 0};
    int stored = 0;
    int have_prev = 0;
    const double s0[6] = {1, 2, 3, 4, 5, 6};
    const double x0[3] = {1, 2, 3};
    if (cpmdc_lbfgs_step(0, 2, force, x, s, y, rho, &stored, x_prev, g_prev, &have_prev, 1.0,
                         1.0) != -1 ||
        stored != 0 || !same_doubles(x, x0, 3)) {
        return fail("reject count");
    }
    if (cpmdc_lbfgs_step(1, INT_MAX, force, x, s, y, rho, &stored, x_prev, g_prev, &have_prev, 1.0,
                         1.0) != -1 ||
        !same_doubles(s, s0, 6)) {
        return fail("reject memory");
    }
    stored = 3;
    if (cpmdc_lbfgs_step(1, 2, force, x, s, y, rho, &stored, x_prev, g_prev, &have_prev, 1.0,
                         1.0) != -1 ||
        stored != 3) {
        return fail("reject stored");
    }
    stored = 0;
    have_prev = 2;
    if (cpmdc_lbfgs_step(1, 2, force, x, s, y, rho, &stored, x_prev, g_prev, &have_prev, 1.0,
                         1.0) != -1 ||
        have_prev != 2) {
        return fail("reject primed");
    }
    have_prev = 0;
    force[0] = nan("");
    if (cpmdc_lbfgs_step(1, 2, force, x, s, y, rho, &stored, x_prev, g_prev, &have_prev, 1.0,
                         1.0) != -1 ||
        !same_doubles(x, x0, 3) || have_prev != 0) {
        return fail("reject nan");
    }
    force[0] = -1.0;
    if (cpmdc_lbfgs_step(1, 2, force, x, s, y, rho, &stored, x_prev, g_prev, &have_prev, 0.0,
                         1.0) != -1 ||
        x[0] != 1.0) {
        return fail("reject max step");
    }
    if (cpmdc_lbfgs_step(1, 2, force, x, x, y, rho, &stored, x_prev, g_prev, &have_prev, 1.0,
                         1.0) != -1 ||
        x[0] != 1.0) {
        return fail("reject overlap");
    }
    if (cpmdc_lbfgs_step(1, 2, NULL, x, s, y, rho, &stored, x_prev, g_prev, &have_prev, 1.0,
                         1.0) != -1) {
        return fail("reject null");
    }
    return 0;
}

static int rel_close(double got, double want) {
    if (got == want) {
        return 1;
    }
    const double den = fabs(want) > 1.0 ? fabs(want) : 1.0;
    return fabs(got - want) <= 1e-15 * den;
}

/* Independent long-double two-loop. The step is the negative of r. */
static void ld_raw_step(int pairs, const double *force, const double *s, const double *y,
                        const double *rho, double h0, long double raw[3]) {
    long double q[3];
    long double r[3];
    long double alpha[4];
    for (int i = 0; i < 3; ++i) {
        q[i] = -(long double)force[i];
    }
    for (int logical = pairs - 1; logical >= 0; --logical) {
        long double proj = 0.0L;
        for (int i = 0; i < 3; ++i) {
            proj += (long double)s[logical * 3 + i] * q[i];
        }
        alpha[logical] = (long double)rho[logical] * proj;
        for (int i = 0; i < 3; ++i) {
            q[i] -= alpha[logical] * (long double)y[logical * 3 + i];
        }
    }
    long double scale = (long double)h0;
    if (pairs > 0) {
        const int newest = pairs - 1;
        long double sy = 0.0L;
        long double yy = 0.0L;
        for (int i = 0; i < 3; ++i) {
            const long double yc = (long double)y[newest * 3 + i];
            sy += (long double)s[newest * 3 + i] * yc;
            yy += yc * yc;
        }
        scale = sy / yy;
    }
    for (int i = 0; i < 3; ++i) {
        r[i] = scale * q[i];
    }
    for (int logical = 0; logical < pairs; ++logical) {
        long double proj = 0.0L;
        for (int i = 0; i < 3; ++i) {
            proj += (long double)y[logical * 3 + i] * r[i];
        }
        const long double beta = (long double)rho[logical] * proj;
        const long double delta = alpha[logical] - beta;
        for (int i = 0; i < 3; ++i) {
            r[i] += (long double)s[logical * 3 + i] * delta;
        }
    }
    for (int i = 0; i < 3; ++i) {
        raw[i] = -r[i];
    }
}

static void ld_clip(const long double raw[3], double max_step, double out[3]) {
    long double sum = 0.0L;
    for (int i = 0; i < 3; ++i) {
        sum += raw[i] * raw[i];
    }
    const long double norm = sqrtl(sum);
    if (norm > (long double)max_step) {
        const long double factor = (long double)max_step / norm;
        for (int i = 0; i < 3; ++i) {
            out[i] = (double)(raw[i] * factor);
        }
        return;
    }
    for (int i = 0; i < 3; ++i) {
        out[i] = (double)raw[i];
    }
}

static int run_overflow(const char *name, int memory, int pairs, double max_step, double h0,
                        const double *force, const double *s_in, const double *y_in,
                        const double *rho_in, const double *exact) {
    double s[6];
    double y[6];
    double rho[2];
    double x[3] = {0.0, 0.0, 0.0};
    double x_prev[3] = {3.0, 4.0, 5.0};
    double g_prev[3] = {6.0, 7.0, 8.0};
    memset(s, 0, sizeof s);
    memset(y, 0, sizeof y);
    memset(rho, 0, sizeof rho);
    memcpy(s, s_in, (size_t)pairs * 3u * sizeof(double));
    memcpy(y, y_in, (size_t)pairs * 3u * sizeof(double));
    memcpy(rho, rho_in, (size_t)pairs * sizeof(double));
    double s_keep[6];
    double y_keep[6];
    double rho_keep[2];
    memcpy(s_keep, s, sizeof s);
    memcpy(y_keep, y, sizeof y);
    memcpy(rho_keep, rho, sizeof rho);
    int stored = pairs;
    int have_prev = 0;
    if (cpmdc_lbfgs_step(1, memory, force, x, s, y, rho, &stored, x_prev, g_prev, &have_prev,
                         max_step, h0) != 0) {
        fprintf(stderr, "lbfgs: %s rejected x %.17g %.17g %.17g\n", name, x[0], x[1], x[2]);
        return fail(name);
    }
    long double raw[3];
    ld_raw_step(pairs, force, s_keep, y_keep, rho_keep, h0, raw);
    double want[3];
    ld_clip(raw, max_step, want);
    if (!rel_close(x[0], want[0]) || !rel_close(x[1], want[1]) || !rel_close(x[2], want[2])) {
        fprintf(stderr, "lbfgs: %s ld x %.17g %.17g %.17g want %.17g %.17g %.17g\n", name, x[0],
                x[1], x[2], want[0], want[1], want[2]);
        return fail(name);
    }
    if (exact != NULL && (x[0] != exact[0] || x[1] != exact[1] || x[2] != exact[2])) {
        fprintf(stderr, "lbfgs: %s bits x %.17g %.17g %.17g exact %.17g %.17g %.17g\n", name, x[0],
                x[1], x[2], exact[0], exact[1], exact[2]);
        return fail(name);
    }
    if (stored != pairs || have_prev != 1 || memcmp(s, s_keep, sizeof s) != 0 ||
        memcmp(y, y_keep, sizeof y) != 0 || memcmp(rho, rho_keep, sizeof rho) != 0) {
        fprintf(stderr, "lbfgs: %s history stored %d primed %d\n", name, stored, have_prev);
        return fail(name);
    }
    return 0;
}

static void axis_pair(double *s, double *y, double *rho, int slot, int axis, int s_exp, int y_exp) {
    s[slot * 3 + axis] = ldexp(1.0, s_exp);
    y[slot * 3 + axis] = ldexp(1.0, y_exp);
    rho[slot] = ldexp(1.0, -(s_exp + y_exp));
}

static int loop_overflow(void) {
    double s[6];
    double y[6];
    double rho[2];
    double force[3];
    const double neg_one[3] = {-1.0, 0.0, 0.0};
    const double neg_max[3] = {-DBL_MAX, 0.0, 0.0};

    memset(s, 0, sizeof s);
    memset(y, 0, sizeof y);
    memset(rho, 0, sizeof rho);
    memset(force, 0, sizeof force);
    axis_pair(s, y, rho, 0, 0, 900, -100);
    force[0] = -ldexp(1.0, 100);
    if (run_overflow("forward first", 1, 1, 1.0, 1.0, force, s, y, rho, neg_one) ||
        run_overflow("forward first max", 1, 1, DBL_MAX, 1.0, force, s, y, rho, neg_max)) {
        return 1;
    }

    memset(s, 0, sizeof s);
    memset(y, 0, sizeof y);
    memset(rho, 0, sizeof rho);
    memset(force, 0, sizeof force);
    axis_pair(s, y, rho, 0, 0, 600, -150);
    force[0] = -ldexp(1.0, 400);
    if (run_overflow("forward second", 1, 1, 1.0, 1.0, force, s, y, rho, neg_one) ||
        run_overflow("forward second max", 1, 1, DBL_MAX, 1.0, force, s, y, rho, neg_max)) {
        return 1;
    }

    memset(s, 0, sizeof s);
    memset(y, 0, sizeof y);
    memset(rho, 0, sizeof rho);
    memset(force, 0, sizeof force);
    axis_pair(s, y, rho, 0, 0, 600, -100);
    force[0] = -ldexp(1.0, 500);
    if (run_overflow("backward", 1, 1, 1.0, 1.0, force, s, y, rho, neg_one) ||
        run_overflow("backward max", 1, 1, DBL_MAX, 1.0, force, s, y, rho, neg_max)) {
        return 1;
    }

    memset(s, 0, sizeof s);
    memset(y, 0, sizeof y);
    memset(rho, 0, sizeof rho);
    memset(force, 0, sizeof force);
    axis_pair(s, y, rho, 0, 0, 500, -100);
    force[0] = -ldexp(1.0, 500);
    force[1] = -ldexp(1.0, 100);
    const double split_max[3] = {-DBL_MAX, -ldexp(DBL_MAX, -400), 0.0};
    const double split_one[3] = {-1.0, -ldexp(1.0, -400), 0.0};
    if (run_overflow("forward two", 1, 1, DBL_MAX, 1.0, force, s, y, rho, split_max) ||
        run_overflow("forward two unit", 1, 1, 1.0, 1.0, force, s, y, rho, split_one)) {
        return 1;
    }

    memset(s, 0, sizeof s);
    memset(y, 0, sizeof y);
    memset(rho, 0, sizeof rho);
    memset(force, 0, sizeof force);
    axis_pair(s, y, rho, 0, 0, 1000, -20);
    force[0] = -ldexp(1.0, 30);
    force[1] = -ldexp(1.0, 30);
    const double diag = -1.0 / sqrt(2.0);
    const double diag_one[3] = {diag, diag, 0.0};
    const double diag_max_c = (DBL_MAX / sqrt(2.0)) * -1.0;
    const double diag_max[3] = {diag_max_c, diag_max_c, 0.0};
    if (run_overflow("backward two", 1, 1, 1.0, 1.0, force, s, y, rho, diag_one) ||
        run_overflow("backward two max", 1, 1, DBL_MAX, 1.0, force, s, y, rho, diag_max)) {
        return 1;
    }

    /* Oldest pair overflows on the first forward update. The newer pair
     * adds a finite second component afterwards. */
    memset(s, 0, sizeof s);
    memset(y, 0, sizeof y);
    memset(rho, 0, sizeof rho);
    memset(force, 0, sizeof force);
    axis_pair(s, y, rho, 0, 0, 900, -100);
    axis_pair(s, y, rho, 1, 1, 980, -10);
    force[0] = -ldexp(1.0, 100);
    force[1] = -ldexp(1.0, 10);
    const double later_ratio[3] = {-1.0, -ldexp(1.0, -100), 0.0};
    const double later_max[3] = {-DBL_MAX, -ldexp(DBL_MAX, -100), 0.0};
    if (run_overflow("forward first of two", 2, 2, 1.0, 1.0, force, s, y, rho, later_ratio) ||
        run_overflow("forward first of two max", 2, 2, DBL_MAX, 1.0, force, s, y, rho, later_max)) {
        return 1;
    }

    /* Oldest pair stays finite. The newer pair overflows on the later
     * forward update. Both components remain visible after the clip. */
    memset(s, 0, sizeof s);
    memset(y, 0, sizeof y);
    memset(rho, 0, sizeof rho);
    memset(force, 0, sizeof force);
    axis_pair(s, y, rho, 0, 1, 980, -10);
    axis_pair(s, y, rho, 1, 0, 900, -100);
    force[0] = -ldexp(1.0, 100);
    force[1] = -ldexp(1.0, 10);
    if (run_overflow("forward later of two", 2, 2, 1.0, 1.0, force, s, y, rho, later_ratio) ||
        run_overflow("forward later of two max", 2, 2, DBL_MAX, 1.0, force, s, y, rho,
                     later_max)) {
        return 1;
    }

    return 0;
}

static int one_pair(const char *name, double max_step, const double force[3], const double s_in[3],
                    const double y_in[3], double rho_in, const double x_in[3],
                    const double exact[3], int expect_ok) {
    double s[3];
    double y[3];
    double x[3];
    double rho = rho_in;
    double x_prev[3] = {1.0, 2.0, 3.0};
    double g_prev[3] = {4.0, 5.0, 6.0};
    const double x_prev0[3] = {1.0, 2.0, 3.0};
    const double g_prev0[3] = {4.0, 5.0, 6.0};
    memcpy(s, s_in, sizeof s);
    memcpy(y, y_in, sizeof y);
    memcpy(x, x_in, sizeof x);
    int stored = 1;
    int have_prev = 0;
    const int rc = cpmdc_lbfgs_step(1, 1, force, x, s, y, &rho, &stored, x_prev, g_prev,
                                    &have_prev, max_step, 1.0);
    if (expect_ok) {
        if (rc != 0 || stored != 1 || have_prev != 1 || rho != rho_in ||
            memcmp(s, s_in, sizeof s) != 0 || memcmp(y, y_in, sizeof y) != 0 ||
            x[0] != exact[0] || x[1] != exact[1] || x[2] != exact[2] ||
            memcmp(x_prev, x_in, sizeof x) != 0 || g_prev[0] != -force[0] ||
            g_prev[1] != -force[1] || g_prev[2] != -force[2]) {
            fprintf(stderr,
                    "lbfgs: %s rc %d x %.17g %.17g %.17g want %.17g %.17g %.17g stored %d\n", name,
                    rc, x[0], x[1], x[2], exact[0], exact[1], exact[2], stored);
            return fail(name);
        }
        return 0;
    }
    if (rc != -1 || stored != 1 || have_prev != 0 || rho != rho_in ||
        memcmp(x, x_in, sizeof x) != 0 || memcmp(s, s_in, sizeof s) != 0 ||
        memcmp(y, y_in, sizeof y) != 0 || memcmp(x_prev, x_prev0, sizeof x_prev0) != 0 ||
        memcmp(g_prev, g_prev0, sizeof g_prev0) != 0) {
        fprintf(stderr, "lbfgs: %s wrote on reject rc %d x %.17g stored %d primed %d\n", name, rc,
                x[0], stored, have_prev);
        return fail(name);
    }
    return 0;
}

static void put_axis(double v[3], double value) {
    v[0] = value;
    v[1] = 0.0;
    v[2] = 0.0;
}

static int scale_quotient(void) {
    double s[3];
    double y[3];
    double force[3];
    const double origin[3] = {0.0, 0.0, 0.0};
    const double placed[3] = {0.25, 0.5, 0.75};
    const double neg_one[3] = {-1.0, 0.0, 0.0};
    const double neg_max[3] = {-DBL_MAX, 0.0, 0.0};
    const double unit = -1.0;

    memset(force, 0, sizeof force);
    force[0] = unit;
    put_axis(s, ldexp(1.0, 10));
    put_axis(y, ldexp(1.0, 600));
    const double tiny[3] = {0.25, 0.5, 0.75};
    const double tiny_origin[3] = {ldexp(-1.0, -590), 0.0, 0.0};
    if (one_pair("finite products", 1.0, force, s, y, ldexp(1.0, -610), placed, tiny, 1) ||
        one_pair("finite products origin", 1.0, force, s, y, ldexp(1.0, -610), origin, tiny_origin,
                 1)) {
        return 1;
    }

    put_axis(s, ldexp(1.0, 1020));
    put_axis(y, ldexp(1.0, 20));
    const double clipped[3] = {-0.75, 0.5, 0.75};
    const double clipped_max[3] = {-DBL_MAX, 0.5, 0.75};
    if (one_pair("wide backward clip", 1.0, force, s, y, 1.0, placed, clipped, 1) ||
        one_pair("wide backward max", DBL_MAX, force, s, y, 1.0, placed, clipped_max, 1) ||
        one_pair("wide backward step", 1.0, force, s, y, 1.0, origin, neg_one, 1) ||
        one_pair("wide backward step max", DBL_MAX, force, s, y, 1.0, origin, neg_max, 1)) {
        return 1;
    }
    if (one_pair("wide forward clip", 1.0, force, s, y, ldexp(1.0, -1022), origin, neg_one, 1) ||
        one_pair("wide forward max", DBL_MAX, force, s, y, ldexp(1.0, -1022), origin, neg_max,
                 1)) {
        return 1;
    }

    put_axis(s, ldexp(1.0, 400));
    put_axis(y, ldexp(1.0, 600));
    const double scaled_step[3] = {ldexp(-1.0, -200), 0.0, 0.0};
    if (one_pair("yy overflow scale", 1.0, force, s, y, ldexp(1.0, -1000), origin, scaled_step,
                 1)) {
        return 1;
    }

    put_axis(s, ldexp(1.0, 600));
    put_axis(y, ldexp(1.0, 600));
    if (one_pair("both dots overflow", 1.0, force, s, y, 1.0, origin, neg_one, 1)) {
        return 1;
    }

    put_axis(s, ldexp(1.0, -1000));
    put_axis(y, ldexp(1.0, -1000));
    if (one_pair("both dots underflow", 1.0, force, s, y, 1.0, origin, neg_one, 1)) {
        return 1;
    }

    put_axis(s, ldexp(1.0, -10));
    put_axis(y, ldexp(1.0, 600));
    const double small_step[3] = {ldexp(-1.0, -610), 0.0, 0.0};
    if (one_pair("small quotient", 1.0, force, s, y, ldexp(1.0, -590), origin, small_step, 1)) {
        return 1;
    }

    put_axis(s, ldexp(1.0, 520));
    put_axis(y, ldexp(1.0, 520));
    if (one_pair("equal large pair", 1.0, force, s, y, ldexp(1.0, -1040), origin, neg_one, 1)) {
        return 1;
    }

    s[0] = ldexp(1.0, 512);
    s[1] = ldexp(1.0, 512);
    s[2] = 0.0;
    y[0] = 1.0;
    y[1] = 1.0;
    y[2] = 0.0;
    force[0] = -ldexp(1.0, 511);
    force[1] = -ldexp(1.0, 511);
    force[2] = 0.0;
    const double unclipped[3] = {-ldexp(1.0, 1023), -ldexp(1.0, 1023), 0.0};
    if (one_pair("wide unclipped", DBL_MAX, force, s, y, ldexp(1.0, -513), origin, unclipped, 1)) {
        return 1;
    }

    memset(force, 0, sizeof force);
    force[0] = unit;
    put_axis(s, ldexp(1.0, 900));
    put_axis(y, ldexp(1.0, -200));
    if (one_pair("quotient overflows", 1.0, force, s, y, ldexp(1.0, -700), placed, placed, 0)) {
        return 1;
    }
    put_axis(s, ldexp(1.0, 1023));
    put_axis(y, ldexp(1.0, -2));
    if (one_pair("quotient 2^1025", 1.0, force, s, y, ldexp(1.0, -1021), placed, placed, 0)) {
        return 1;
    }
    put_axis(s, ldexp(-1.0, 10));
    put_axis(y, ldexp(1.0, 600));
    if (one_pair("negative wide quotient", 1.0, force, s, y, 1.0, placed, placed, 0)) {
        return 1;
    }
    put_axis(s, -1.0);
    put_axis(y, 1.0);
    if (one_pair("negative quotient", 1.0, force, s, y, 1.0, placed, placed, 0)) {
        return 1;
    }
    return 0;
}

/* s is 2^-10 and y is 2^600, so y.s is 2^590 and rho is 2^-590.
 * y.y does not fit in a double. The backward loop cancels q and the
 * forward update restores s, so the step is -2^-10. The pair scale
 * 2^-610 is finite and is not itself the step. */
static int keep_pair_wide_yy(void) {
    double s[3] = {0.0, 0.0, 0.0};
    double y[3] = {0.0, 0.0, 0.0};
    double rho = -1.0;
    double x[3] = {0.0, 0.0, 0.0};
    double x_prev[3] = {-ldexp(1.0, -10), 0.0, 0.0};
    double g_prev[3] = {0.0, 0.0, 0.0};
    double force[3] = {-ldexp(1.0, 600), 0.0, 0.0};
    int stored = 0;
    int have_prev = 1;
    if (cpmdc_lbfgs_step(1, 1, force, x, s, y, &rho, &stored, x_prev, g_prev, &have_prev, DBL_MAX,
                         1.0) != 0) {
        fprintf(stderr, "lbfgs: keep pair rc x %.17g stored %d rho %.17g\n", x[0], stored, rho);
        return fail("keep pair");
    }
    if (stored != 1 || rho != ldexp(1.0, -590) || x[0] != -ldexp(1.0, -10) || x[1] != 0.0 ||
        x[2] != 0.0 || s[0] != ldexp(1.0, -10) || y[0] != ldexp(1.0, 600) || s[1] != 0.0 ||
        y[1] != 0.0 || have_prev != 1 || x_prev[0] != 0.0 || g_prev[0] != ldexp(1.0, 600)) {
        fprintf(stderr, "lbfgs: keep pair x %.17g s %.17g y %.17g rho %.17g stored %d g %.17g\n",
                x[0], s[0], y[0], rho, stored, g_prev[0]);
        return fail("keep pair values");
    }
    return 0;
}

/* Multi-component pairs. The plain dots overflow or cancel, and the scale is
 * the correctly rounded exact quotient. */
static int span_and_cancel(void) {
    double s[3];
    double y[3];
    double force[3];
    const double origin[3] = {0.0, 0.0, 0.0};
    const double inv = 1.0 / sqrt(2.0);

    memset(force, 0, sizeof force);
    force[2] = -1.0;
    s[0] = ldexp(1.0, 1022);
    s[1] = ldexp(1.0, -50);
    s[2] = 0.0;
    y[0] = ldexp(1.0, -473);
    y[1] = ldexp(1.0, 600);
    y[2] = 0.0;
    const double span_step[3] = {0.0, 0.0, ldexp(-1.5, -650)};
    if (one_pair("span both terms", 1.0, force, s, y, 1.0, origin, span_step, 1)) {
        return 1;
    }

    memset(force, 0, sizeof force);
    force[1] = -1.0;
    s[0] = ldexp(1.0, 1022);
    s[1] = ldexp(1.0, -52);
    s[2] = 0.0;
    y[0] = 0.0;
    y[1] = ldexp(1.0, 512);
    y[2] = 0.0;
    const double cross_step[3] = {-1.0, -ldexp(1.0, -1074), 0.0};
    if (one_pair("span one term", 1.0, force, s, y, ldexp(1.0, -460), origin, cross_step, 1)) {
        return 1;
    }

    memset(force, 0, sizeof force);
    force[2] = -1.0;
    s[0] = ldexp(1.0, 1023);
    s[1] = ldexp(1.0, -50);
    s[2] = 0.0;
    y[0] = ldexp(1.0, -560);
    y[1] = ldexp(1.0, 512);
    y[2] = 0.0;
    const double third_step[3] = {0.0, 0.0, -0x1.8p-561};
    if (one_pair("span third", 1.0, force, s, y, 1.0, origin, third_step, 1)) {
        return 1;
    }

    s[0] = ldexp(1.0, 1023);
    s[1] = 0.0;
    s[2] = 0.0;
    y[0] = ldexp(1.0, -561);
    y[1] = ldexp(1.0, 512);
    y[2] = 0.0;
    const double lone_step[3] = {0.0, 0.0, ldexp(-1.0, -562)};
    if (one_pair("span lone", 1.0, force, s, y, 1.0, origin, lone_step, 1)) {
        return 1;
    }

    memset(force, 0, sizeof force);
    force[0] = -1.0;
    s[0] = ldexp(1.0, 1000);
    s[1] = -ldexp(1.0, 1000);
    s[2] = ldexp(1.0, 37);
    y[0] = ldexp(1.0, 100);
    y[1] = ldexp(1.0, 100);
    y[2] = ldexp(1.0, -10);
    /* The third component is the clipped 2^1011 residual. Its magnitude is
     * 2^-963 times 1/sqrt(2). */
    const double cancel_dir[3] = {-inv, inv, ldexp(-inv, -963)};
    if (one_pair("cancel residual", 1.0, force, s, y, ldexp(1.0, -27), origin, cancel_dir, 1)) {
        return 1;
    }

    s[0] = ldexp(1.0, 1023);
    s[1] = -ldexp(1.0, 1023);
    s[2] = ldexp(1.0, 231);
    y[0] = ldexp(1.0, 512);
    y[1] = ldexp(1.0, 512);
    y[2] = ldexp(1.0, 231);
    force[0] = -y[0];
    force[1] = -y[1];
    force[2] = -y[2];
    const double restore[3] = {-s[0], -s[1], -s[2]};
    if (one_pair("cancel restore", DBL_MAX, force, s, y, ldexp(1.0, -462), origin, restore, 1)) {
        return 1;
    }

    memset(force, 0, sizeof force);
    force[1] = -1.0;
    s[0] = ldexp(1.0, 600);
    s[1] = ldexp(1.0, -100);
    s[2] = -ldexp(1.0, 600);
    y[0] = ldexp(1.0, 600);
    y[1] = ldexp(1.0, 600);
    y[2] = ldexp(1.0, 600);
    /* Double two-loop of the rounded quotient 2^-700/3. The middle entry is
     * the reported -3.168485943825266e-211, and the outer entries sit one
     * ulp from +/- 5/3. */
    const double order_raw[3] = {-0x1.aaaaaaaaaaaaap+0, -0x1.aaaaaaaaaaaaap-700,
                                 0x1.aaaaaaaaaaaaap+0};
    const double order_clip[3] = {-inv, ldexp(-inv, -700), inv};
    if (one_pair("sum order", 4.0, force, s, y, ldexp(1.0, -500), origin, order_raw, 1) ||
        one_pair("sum order clip", 1.0, force, s, y, ldexp(1.0, -500), origin, order_clip, 1)) {
        return 1;
    }

    double x[3] = {0.0, 0.0, 0.0};
    double x_prev[3] = {-ldexp(1.0, 1000), ldexp(1.0, 1000), -ldexp(1.0, 37)};
    double g_prev[3] = {1.0 - ldexp(1.0, 100), -ldexp(1.0, 100), -ldexp(1.0, -10)};
    double rho = -1.0;
    int stored = 0;
    int have_prev = 1;
    memset(force, 0, sizeof force);
    force[0] = -1.0;
    memset(s, 0, sizeof s);
    memset(y, 0, sizeof y);
    if (cpmdc_lbfgs_step(1, 1, force, x, s, y, &rho, &stored, x_prev, g_prev, &have_prev, 1.0,
                         1.0) != 0 ||
        stored != 1 || rho != ldexp(1.0, -27) || x[0] != cancel_dir[0] || x[1] != cancel_dir[1] ||
        x[2] != cancel_dir[2] || s[0] != ldexp(1.0, 1000) || s[1] != -ldexp(1.0, 1000) ||
        s[2] != ldexp(1.0, 37) || y[0] != ldexp(1.0, 100) || y[1] != ldexp(1.0, 100) ||
        y[2] != ldexp(1.0, -10)) {
        fprintf(stderr, "lbfgs: keep cancel rc x %.17g %.17g %.17g rho %.17g stored %d\n", x[0],
                x[1], x[2], rho, stored);
        return fail("keep cancel");
    }

    memset(x, 0, sizeof x);
    x_prev[0] = -ldexp(1.0, 530);
    x_prev[1] = ldexp(1.0, 530) - ldexp(1.0, 478);
    x_prev[2] = 0.0;
    memset(g_prev, 0, sizeof g_prev);
    memset(force, 0, sizeof force);
    force[0] = -ldexp(1.0, 500);
    force[1] = -ldexp(1.0, 500);
    rho = -1.0;
    stored = 0;
    have_prev = 1;
    memset(s, 0, sizeof s);
    memset(y, 0, sizeof y);
    const double kept[3] = {x_prev[0], x_prev[1], x_prev[2]};
    if (cpmdc_lbfgs_step(1, 1, force, x, s, y, &rho, &stored, x_prev, g_prev, &have_prev, DBL_MAX,
                         1.0) != 0 ||
        stored != 1 || rho != ldexp(1.0, -978) || x[0] != kept[0] || x[1] != kept[1] ||
        x[2] != kept[2] || s[0] != ldexp(1.0, 530) ||
        s[1] != -(ldexp(1.0, 530) - ldexp(1.0, 478)) || y[0] != ldexp(1.0, 500) ||
        y[1] != ldexp(1.0, 500) || have_prev != 1) {
        fprintf(stderr,
                "lbfgs: keep factor x %.17g %.17g s %.17g %.17g rho %.17g stored %d\n", x[0], x[1],
                s[0], s[1], rho, stored);
        return fail("keep factor");
    }
    return 0;
}

static void d_two_loop(const double *g, const double *s, const double *y, double rho, double *r) {
    double q[3];
    double alpha;
    memcpy(q, g, sizeof q);
    double proj = 0.0;
    for (int i = 0; i < 3; ++i) {
        proj += s[i] * q[i];
    }
    alpha = rho * proj;
    for (int i = 0; i < 3; ++i) {
        q[i] -= alpha * y[i];
    }
    double sy = 0.0;
    double yy = 0.0;
    for (int i = 0; i < 3; ++i) {
        sy += s[i] * y[i];
        yy += y[i] * y[i];
    }
    const double scale = sy / yy;
    for (int i = 0; i < 3; ++i) {
        r[i] = scale * q[i];
    }
    proj = 0.0;
    for (int i = 0; i < 3; ++i) {
        proj += y[i] * r[i];
    }
    const double beta = rho * proj;
    for (int i = 0; i < 3; ++i) {
        r[i] += s[i] * (alpha - beta);
    }
}

static int finite_step_bits(void) {
    const int memory = 5;
    double s[15] = {0};
    double y[15] = {0};
    double rho[5] = {0};
    double x[3] = {2.0, 2.0, 0.0};
    double force[3] = {-2.0, -8.0, 0.0};
    double x_prev[3] = {0};
    double g_prev[3] = {0};
    int stored = 0;
    int have_prev = 0;
    if (cpmdc_lbfgs_step(1, memory, force, x, s, y, rho, &stored, x_prev, g_prev, &have_prev,
                         100.0, 1.0) != 0) {
        return fail("finite first");
    }
    const double first[3] = {0.0, -6.0, 0.0};
    if (memcmp(x, first, sizeof first) != 0) {
        return fail("finite first bits");
    }
    force[0] = -x[0];
    force[1] = -4.0 * x[1];
    force[2] = 0.0;
    double g[3] = {-force[0], -force[1], -force[2]};
    double s_new[3];
    double y_new[3];
    for (int i = 0; i < 3; ++i) {
        s_new[i] = x[i] - x_prev[i];
        y_new[i] = g[i] - g_prev[i];
    }
    double ys = 0.0;
    for (int i = 0; i < 3; ++i) {
        ys += y_new[i] * s_new[i];
    }
    double direction[3];
    d_two_loop(g, s_new, y_new, 1.0 / ys, direction);
    const double expect[3] = {x[0] - direction[0], x[1] - direction[1], x[2] - direction[2]};
    if (cpmdc_lbfgs_step(1, memory, force, x, s, y, rho, &stored, x_prev, g_prev, &have_prev,
                         100.0, 1.0) != 0 ||
        memcmp(x, expect, sizeof expect) != 0) {
        fprintf(stderr, "lbfgs: finite second x %.17g %.17g expect %.17g %.17g\n", x[0], x[1],
                expect[0], expect[1]);
        return fail("finite second bits");
    }
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 2) {
        return fail("missing library path");
    }
    if (first_and_second() || clip_and_curvature() || drop_oldest() || quadratic() || rejected() ||
        scale_overflow_clips() || pair_scale_overflow() || wide_limit_bits() || loop_overflow() ||
        scale_quotient() || keep_pair_wide_yy() || span_and_cancel() || finite_step_bits() ||
        library_has_no_symbol(argv[1])) {
        return 1;
    }
    return 0;
}
