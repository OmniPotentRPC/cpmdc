#include "cpmdc_fire.h"

#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int fail(const char *msg) {
    fprintf(stderr, "fire: %s\n", msg);
    return 1;
}

static int near(double got, double want) {
    return fabs(got - want) <= 1e-12;
}

static int library_has_no_symbol(const char *path) {
    FILE *file = fopen(path, "rb");
    if (file == NULL) {
        fprintf(stderr, "fire: cannot read %s\n", path);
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
    const char *needles[2] = {"cpmdc_fire_control", "cpmdc_fire_integrate"};
    for (int n = 0; n < 2; ++n) {
        const char *needle = needles[n];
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
        if (found) {
            free(bytes);
            return fail("libcpmdc exports the FIRE step");
        }
        printf("fire_stat absent %s\n", needle);
    }
    free(bytes);
    return 0;
}

static int mixed_step(void) {
    const double mass = 2.0;
    double force[3] = {-1.0, 0.0, 0.0};
    double x[3] = {1.0, 2.0, 3.0};
    double v[3] = {-0.2, 0.3, 0.0};
    double dt = 0.1;
    double alpha = 0.25;
    int n_pos = 0;
    int primed = 1;
    int refresh = 7;
    if (cpmdc_fire_control(1, force, x, v, &dt, 1.0, 0.002, &alpha, 0.25, 1.1, 0.5, 0.99,
                           20, &n_pos, &primed, &refresh) != 0) {
        return fail("mixed control");
    }
    if (refresh != 0 || n_pos != 1 || primed != 1 || !near(dt, 0.1) || !near(alpha, 0.25)) {
        return fail("mixed control state");
    }
    if (!near(x[0], 1.0) || !near(v[0], -0.2) || !near(v[1], 0.3)) {
        return fail("mixed control moved");
    }
    if (cpmdc_fire_integrate(1, &mass, force, x, v, dt, alpha, 0.2) != 0) {
        return fail("mixed integrate");
    }
    if (!near(v[0], -0.28512812094883316) || !near(v[1], 0.22499999999999998) ||
        !near(v[2], 0.0)) {
        return fail("mixed velocity");
    }
    if (!near(x[0], 0.97148718790511668) || !near(x[1], 2.0225) || !near(x[2], 3.0)) {
        return fail("mixed position");
    }
    return 0;
}

static int half_step(void) {
    const double mass = 1.0;
    double force[3] = {-1.0, 0.0, 0.0};
    double x[3] = {1.0, 2.0, 3.0};
    double v[3] = {0.4, -0.2, 0.0};
    double dt = 0.1;
    double alpha = 0.1;
    int n_pos = 4;
    int primed = 1;
    int refresh = 7;
    if (cpmdc_fire_control(1, force, x, v, &dt, 1.0, 0.002, &alpha, 0.25, 1.1, 0.5, 0.99,
                           20, &n_pos, &primed, &refresh) != 0) {
        return fail("half control");
    }
    if (refresh != 1 || n_pos != 0 || !near(dt, 0.05) || !near(alpha, 0.25)) {
        return fail("half control state");
    }
    if (!near(x[0], 0.99) || !near(x[1], 2.005) || !near(x[2], 3.0)) {
        return fail("half position");
    }
    if (v[0] != 0.0 || v[1] != 0.0 || v[2] != 0.0) {
        return fail("half velocity");
    }
    force[0] = -x[0];
    force[1] = -x[1];
    force[2] = -x[2];
    if (cpmdc_fire_integrate(1, &mass, force, x, v, dt, alpha, 0.2) != 0) {
        return fail("half integrate");
    }
    if (!near(v[0], -0.049500000000000002) || !near(v[1], -0.10025000000000001) ||
        !near(v[2], -0.15000000000000002)) {
        return fail("half integrate velocity");
    }
    if (!near(x[0], 0.98752499999999999) || !near(x[1], 1.9999874999999998) ||
        !near(x[2], 2.9925000000000002)) {
        return fail("half integrate position");
    }
    return 0;
}

static int cap_dt_max(void) {
    double force[3] = {1.0, 0.0, 0.0};
    double x[3] = {1.0, 2.0, 3.0};
    double v[3] = {0.5, 0.0, 0.0};
    double dt = 1.0;
    double alpha = 0.5;
    int n_pos = 0;
    int primed = 1;
    int refresh = 7;
    if (cpmdc_fire_control(1, force, x, v, &dt, 1.5, 0.125, &alpha, 0.25, 2.0, 0.5, 0.5, 0,
                           &n_pos, &primed, &refresh) != 0) {
        return fail("dt max control");
    }
    if (n_pos != 1 || refresh != 0 || primed != 1 || !near(dt, 1.5) || !near(alpha, 0.25)) {
        return fail("dt max state");
    }
    if (x[0] != 1.0 || x[1] != 2.0 || x[2] != 3.0 || v[0] != 0.5 || v[1] != 0.0 || v[2] != 0.0) {
        return fail("dt max moved");
    }
    return 0;
}

static int floor_dt_min(void) {
    double force[3] = {-1.0, 0.0, 0.0};
    double x[3] = {1.0, 2.0, 4.0};
    double v[3] = {0.5, -0.25, 0.0};
    double dt = 1.0;
    double alpha = 0.1;
    int n_pos = 3;
    int primed = 1;
    int refresh = 7;
    if (cpmdc_fire_control(1, force, x, v, &dt, 2.0, 0.75, &alpha, 0.25, 1.1, 0.5, 0.99, 20,
                           &n_pos, &primed, &refresh) != 0) {
        return fail("dt min control");
    }
    if (n_pos != 0 || refresh != 1 || primed != 1 || !near(dt, 0.75) || !near(alpha, 0.25)) {
        return fail("dt min state");
    }
    if (!near(x[0], 0.8125) || !near(x[1], 2.09375) || x[2] != 4.0) {
        return fail("dt min position");
    }
    if (v[0] != 0.0 || v[1] != 0.0 || v[2] != 0.0) {
        return fail("dt min velocity");
    }
    return 0;
}

static int zero_force(void) {
    const double mass = 1.0;
    double force[3] = {0.0, 0.0, 0.0};
    double x[3] = {1.0, 0.0, 0.0};
    double v[3] = {1.0, 0.0, 0.0};
    if (cpmdc_fire_integrate(1, &mass, force, x, v, 0.1, 0.25, 1.0) != 0) {
        return fail("zero force");
    }
    if (!near(v[0], 0.75) || !near(x[0], 1.075) || v[1] != 0.0) {
        return fail("zero force values");
    }
    return 0;
}

static int clip_displacement(void) {
    const double mass = 1.0;
    double force[3] = {0.0, 0.0, 0.0};
    double x[3] = {0.0, 0.0, 0.0};
    double v[3] = {10.0, 0.0, 0.0};
    if (cpmdc_fire_integrate(1, &mass, force, x, v, 1.0, 0.0, 0.2) != 0) {
        return fail("clip");
    }
    if (!near(x[0], 0.2) || !near(v[0], 10.0) || x[1] != 0.0) {
        return fail("clip values");
    }
    return 0;
}

static int delay_then_grow(void) {
    double force[3] = {1.0, 0.0, 0.0};
    double x[3] = {0.0, 0.0, 0.0};
    double v[3] = {0.1, 0.0, 0.0};
    double dt = 0.1;
    double alpha = 0.25;
    int n_pos = 0;
    int primed = 1;
    int refresh = 7;
    if (cpmdc_fire_control(1, force, x, v, &dt, 1.0, 0.002, &alpha, 0.25, 1.1, 0.5, 0.99, 1,
                           &n_pos, &primed, &refresh) != 0) {
        return fail("delay control");
    }
    if (n_pos != 1 || !near(dt, 0.1) || !near(alpha, 0.25) || refresh != 0) {
        return fail("delay held");
    }
    if (cpmdc_fire_control(1, force, x, v, &dt, 1.0, 0.002, &alpha, 0.25, 1.1, 0.5, 0.99, 1,
                           &n_pos, &primed, &refresh) != 0) {
        return fail("grow control");
    }
    if (n_pos != 2 || !near(dt, 0.11) || !near(alpha, 0.2475) || refresh != 0) {
        return fail("grow values");
    }
    return 0;
}

static int first_call(void) {
    double force[3] = {1.0, 0.0, 0.0};
    double x[3] = {1.0, 2.0, 3.0};
    double v[3] = {0.0, 0.0, 0.0};
    double dt = 0.1;
    double alpha = 0.25;
    int n_pos = 3;
    int primed = 0;
    int refresh = 7;
    if (cpmdc_fire_control(1, force, x, v, &dt, 1.0, 0.002, &alpha, 0.25, 1.1, 0.5, 0.99, 20,
                           &n_pos, &primed, &refresh) != 0) {
        return fail("first control");
    }
    if (primed != 1 || refresh != 0 || n_pos != 3 || !near(dt, 0.1) || !near(alpha, 0.25) ||
        x[0] != 1.0 || v[0] != 0.0) {
        return fail("first state");
    }
    return 0;
}

static int two_masses(void) {
    const double mass[2] = {1.0, 2.0};
    double force[6] = {1.0, 0.0, 0.0, 0.0, 2.0, 0.0};
    double x[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double v[6] = {0.1, 0.0, 0.0, 0.0, 0.1, 0.0};
    double dt = 0.1;
    double alpha = 0.25;
    int n_pos = 0;
    int primed = 1;
    int refresh = 0;
    if (cpmdc_fire_control(2, force, x, v, &dt, 1.0, 0.002, &alpha, 0.25, 1.1, 0.5, 0.99, 5,
                           &n_pos, &primed, &refresh) != 0) {
        return fail("two control");
    }
    if (refresh != 0 || n_pos != 1 || !near(dt, 0.1)) {
        return fail("two control state");
    }
    if (cpmdc_fire_integrate(2, mass, force, x, v, dt, alpha, 1.0) != 0) {
        return fail("two integrate");
    }
    if (!near(v[0], 0.18162277660168383) || !near(v[4], 0.21324555320336763) ||
        v[1] != 0.0 || v[5] != 0.0) {
        return fail("two velocity");
    }
    return 0;
}

static int harmonic(void) {
    double x[3] = {1.0, 0.5, 0.25};
    double v[3] = {0.0, 0.0, 0.0};
    const double mass = 1.0;
    double dt = 0.1;
    double alpha = 0.25;
    int n_pos = 0;
    int primed = 0;
    const double r0 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
    for (int step = 0; step < 80; ++step) {
        double force[3] = {-x[0], -x[1], -x[2]};
        int refresh = 0;
        if (cpmdc_fire_control(1, force, x, v, &dt, 1.0, 0.002, &alpha, 0.25, 1.1, 0.5, 0.99,
                               20, &n_pos, &primed, &refresh) != 0) {
            return fail("harmonic control");
        }
        if (refresh != 0) {
            force[0] = -x[0];
            force[1] = -x[1];
            force[2] = -x[2];
        }
        if (cpmdc_fire_integrate(1, &mass, force, x, v, dt, alpha, 0.2) != 0) {
            return fail("harmonic integrate");
        }
    }
    const double r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
    if (!isfinite(r2) || !(r2 < 1e-6) || !(r2 < r0)) {
        fprintf(stderr, "fire: harmonic r2 %.17g\n", r2);
        return fail("harmonic radius");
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

static int rejected(void) {
    const double mass = 1.0;
    double force[3] = {1.0, 0.0, 0.0};
    double x[3] = {1.0, 2.0, 3.0};
    double v[3] = {0.1, 0.0, 0.0};
    double x0[3];
    double v0[3];
    memcpy(x0, x, sizeof x);
    memcpy(v0, v, sizeof v);
    double dt = 0.1;
    double alpha = 0.25;
    int n_pos = 1;
    int primed = 1;
    int refresh = 7;
    if (cpmdc_fire_control(0, force, x, v, &dt, 1.0, 0.002, &alpha, 0.25, 1.1, 0.5, 0.99, 20,
                           &n_pos, &primed, &refresh) != -1 ||
        refresh != 7 || n_pos != 1) {
        return fail("reject count");
    }
    if (cpmdc_fire_control(INT_MAX / 3 + 1, force, x, v, &dt, 1.0, 0.002, &alpha, 0.25, 1.1,
                           0.5, 0.99, 20, &n_pos, &primed, &refresh) != -1) {
        return fail("reject huge");
    }
    force[0] = nan("");
    if (cpmdc_fire_control(1, force, x, v, &dt, 1.0, 0.002, &alpha, 0.25, 1.1, 0.5, 0.99, 20,
                           &n_pos, &primed, &refresh) != -1 ||
        !same_doubles(x, x0, 3) || !same_doubles(v, v0, 3) || refresh != 7) {
        return fail("reject nan");
    }
    force[0] = 1.0;
    primed = 2;
    if (cpmdc_fire_control(1, force, x, v, &dt, 1.0, 0.002, &alpha, 0.25, 1.1, 0.5, 0.99, 20,
                           &n_pos, &primed, &refresh) != -1 ||
        primed != 2) {
        return fail("reject primed");
    }
    primed = 1;
    if (cpmdc_fire_control(1, force, x, v, &x[0], 1.0, 0.002, &alpha, 0.25, 1.1, 0.5, 0.99, 20,
                           &n_pos, &primed, &refresh) != -1 ||
        !same_doubles(x, x0, 3)) {
        return fail("reject alias");
    }
    n_pos = INT_MAX;
    if (cpmdc_fire_control(1, force, x, v, &dt, 1.0, 0.002, &alpha, 0.25, 1.1, 0.5, 0.99, 20,
                           &n_pos, &primed, &refresh) != -1 ||
        n_pos != INT_MAX) {
        return fail("reject n_pos");
    }
    n_pos = 1;
    double overlap[4] = {1.0, 2.0, 3.0, 4.0};
    if (cpmdc_fire_integrate(1, &mass, force, overlap, overlap + 1, 0.1, 0.25, 0.2) != -1 ||
        overlap[0] != 1.0 || overlap[3] != 4.0) {
        return fail("reject overlap");
    }
    if (cpmdc_fire_integrate(1, &mass, force, x, v, 0.1, 0.25, 0.0) != -1 ||
        !same_doubles(x, x0, 3)) {
        return fail("reject max step");
    }
    if (cpmdc_fire_control(1, NULL, x, v, &dt, 1.0, 0.002, &alpha, 0.25, 1.1, 0.5, 0.99, 20,
                           &n_pos, &primed, &refresh) != -1) {
        return fail("reject null");
    }
    force[0] = 1.0;
    memcpy(x, x0, sizeof x);
    memcpy(v, v0, sizeof v);
    dt = 0.1;
    alpha = 0.25;
    n_pos = 1;
    primed = 1;
    refresh = 7;
    x[0] = nan("");
    if (cpmdc_fire_control(1, force, x, v, &dt, 1.0, 0.002, &alpha, 0.25, 1.1, 0.5, 0.99, 20,
                           &n_pos, &primed, &refresh) != -1 ||
        !isnan(x[0]) || x[1] != x0[1] || x[2] != x0[2] || !same_doubles(v, v0, 3) ||
        dt != 0.1 || alpha != 0.25 || n_pos != 1 || primed != 1 || refresh != 7) {
        return fail("reject nan position");
    }
    x[0] = x0[0];
    v[0] = nan("");
    primed = 0;
    if (cpmdc_fire_control(1, force, x, v, &dt, 1.0, 0.002, &alpha, 0.25, 1.1, 0.5, 0.99, 20,
                           &n_pos, &primed, &refresh) != -1 ||
        !same_doubles(x, x0, 3) || !isnan(v[0]) || v[1] != v0[1] || v[2] != v0[2] ||
        dt != 0.1 || alpha != 0.25 || n_pos != 1 || primed != 0 || refresh != 7) {
        return fail("reject nan velocity");
    }
    v[0] = v0[0];
    primed = 1;
    dt = 0.0;
    if (cpmdc_fire_control(1, force, x, v, &dt, 1.0, 0.002, &alpha, 0.25, 1.1, 0.5, 0.99, 20,
                           &n_pos, &primed, &refresh) != -1 ||
        dt != 0.0 || alpha != 0.25 || n_pos != 1 || primed != 1 || refresh != 7 ||
        !same_doubles(x, x0, 3) || !same_doubles(v, v0, 3)) {
        return fail("reject dt zero");
    }
    dt = -0.1;
    if (cpmdc_fire_control(1, force, x, v, &dt, 1.0, 0.002, &alpha, 0.25, 1.1, 0.5, 0.99, 20,
                           &n_pos, &primed, &refresh) != -1 ||
        dt != -0.1 || alpha != 0.25 || n_pos != 1 || primed != 1 || refresh != 7 ||
        !same_doubles(x, x0, 3) || !same_doubles(v, v0, 3)) {
        return fail("reject dt negative");
    }
    dt = 0.1;
    if (cpmdc_fire_control(1, force, x, v, &dt, 1.0, nan(""), &alpha, 0.25, 1.1, 0.5, 0.99, 20,
                           &n_pos, &primed, &refresh) != -1 ||
        dt != 0.1 || alpha != 0.25 || n_pos != 1 || primed != 1 || refresh != 7 ||
        !same_doubles(x, x0, 3) || !same_doubles(v, v0, 3)) {
        return fail("reject nan dt_min");
    }
    memcpy(x, x0, sizeof x);
    memcpy(v, v0, sizeof v);
    dt = 0.0;
    primed = 0;
    refresh = 7;
    alpha = 0.25;
    n_pos = 1;
    if (cpmdc_fire_control(1, force, x, v, &dt, 1.0, 0.002, &alpha, 0.25, 1.1, 0.5, 0.99, 20,
                           &n_pos, &primed, &refresh) != -1 ||
        dt != 0.0 || primed != 0 || refresh != 7 || alpha != 0.25 || n_pos != 1 ||
        !same_doubles(x, x0, 3) || !same_doubles(v, v0, 3)) {
        return fail("reject dt zero unprimed");
    }
    force[0] = -1.0;
    dt = -0.1;
    primed = 1;
    if (cpmdc_fire_control(1, force, x, v, &dt, 1.0, 0.002, &alpha, 0.25, 1.1, 0.5, 0.99, 20,
                           &n_pos, &primed, &refresh) != -1 ||
        dt != -0.1 || primed != 1 || refresh != 7 || !same_doubles(x, x0, 3) ||
        !same_doubles(v, v0, 3)) {
        return fail("reject dt negative power");
    }
    force[0] = 1.0;
    memcpy(x, x0, sizeof x);
    memcpy(v, v0, sizeof v);
    if (cpmdc_fire_integrate(1, &mass, force, x, v, nan(""), 0.25, 0.2) != -1 ||
        !same_doubles(x, x0, 3) || !same_doubles(v, v0, 3)) {
        return fail("reject integrate dt");
    }
    if (cpmdc_fire_integrate(1, &mass, force, x, v, 0.1, nan(""), 0.2) != -1 ||
        !same_doubles(x, x0, 3) || !same_doubles(v, v0, 3)) {
        return fail("reject integrate alpha");
    }
    const double bad_mass = nan("");
    if (cpmdc_fire_integrate(1, &bad_mass, force, x, v, 0.1, 0.25, 0.2) != -1 ||
        !same_doubles(x, x0, 3) || !same_doubles(v, v0, 3)) {
        return fail("reject integrate mass");
    }
    force[0] = nan("");
    if (cpmdc_fire_integrate(1, &mass, force, x, v, 0.1, 0.25, 0.2) != -1 ||
        !same_doubles(x, x0, 3) || !same_doubles(v, v0, 3)) {
        return fail("reject integrate force");
    }
    force[0] = 1.0;
    x[0] = nan("");
    if (cpmdc_fire_integrate(1, &mass, force, x, v, 0.1, 0.25, 0.2) != -1 ||
        !isnan(x[0]) || x[1] != x0[1] || x[2] != x0[2] || !same_doubles(v, v0, 3)) {
        return fail("reject integrate position");
    }
    return 0;
}

static int large_velocity_small_force(void) {
    const double mass = 1.0;
    double force[3] = {1e-10, 0.0, 0.0};
    double x[3] = {0.0, 0.0, 0.0};
    double v[3] = {1e150, 0.0, 0.0};
    if (cpmdc_fire_integrate(1, &mass, force, x, v, 0.1, 0.25, 0.2) != 0) {
        return fail("large velocity");
    }
    if (!isfinite(v[0]) || !isfinite(x[0]) || v[1] != 0.0 || v[2] != 0.0 || x[1] != 0.0) {
        return fail("large velocity finite");
    }
    if (!(fabs(v[0] - 1e150) / 1e150 <= 1e-12) || !near(x[0], 0.2)) {
        fprintf(stderr, "fire: large velocity v %.17g x %.17g\n", v[0], x[0]);
        return fail("large velocity values");
    }
    return 0;
}

static int clipped_overflow_step(const double velocity[3], double dt) {
    const double mass = 1.0;
    const double max_step = 0.2;
    double force[3] = {1e-10, 0.0, 0.0};
    double x[3] = {0.0, 0.0, 0.0};
    double v[3] = {velocity[0], velocity[1], velocity[2]};
    if (cpmdc_fire_integrate(1, &mass, force, x, v, dt, 0.25, max_step) != 0) {
        fprintf(stderr, "fire: clip v %.17g %.17g %.17g dt %.17g\n", velocity[0], velocity[1],
                velocity[2], dt);
        return fail("clip overflow");
    }
    const double moved = sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]);
    if (moved != max_step || !isfinite(v[0]) || !isfinite(v[1]) || !isfinite(v[2])) {
        fprintf(stderr, "fire: moved %.17g v %.17g %.17g %.17g\n", moved, v[0], v[1], v[2]);
        return fail("clip overflow step");
    }
    return 0;
}

static int clipped_overflow_cases(void) {
    const double along[3] = {1.4e155, 0.0, 0.0};
    const double wider[3] = {1e160, 0.0, 0.0};
    const double huge[3] = {1e200, 0.0, 0.0};
    const double spread[3] = {1e160, 7.0, 8.0};
    const double long_dt[3] = {2e154, 0.0, 0.0};
    if (clipped_overflow_step(along, 0.1) || clipped_overflow_step(wider, 0.1) ||
        clipped_overflow_step(huge, 0.1) || clipped_overflow_step(spread, 0.1) ||
        clipped_overflow_step(long_dt, 1.0)) {
        return 1;
    }
    const double mass = 1.0;
    double force[3] = {1e-10, 0.0, 0.0};
    double x[3] = {1.0, 2.0, 3.0};
    double v[3] = {1e308, 0.0, 0.0};
    const double x0[3] = {1.0, 2.0, 3.0};
    const double v0[3] = {1e308, 0.0, 0.0};
    if (cpmdc_fire_integrate(1, &mass, force, x, v, 10.0, 0.25, 0.2) != -1 ||
        !same_doubles(x, x0, 3) || !same_doubles(v, v0, 3)) {
        return fail("reject infinite displacement");
    }
    return 0;
}

static int huge_force_direction(void) {
    const double mass = 1.0;
    const double big = DBL_MAX;
    const double dt = 0.1;
    const double alpha = 0.25;
    const double max_step = 0.2;
    double force[3] = {big, big, big};
    double x[3] = {1.0, 2.0, 3.0};
    double v[3] = {0.0, 0.0, 0.0};
    if (cpmdc_fire_integrate(1, &mass, force, x, v, dt, alpha, max_step) != 0) {
        return fail("huge force");
    }
    const double velocity = dt * big;
    const double step = max_step / sqrt(3.0);
    if (v[0] != velocity || v[1] != velocity || v[2] != velocity) {
        fprintf(stderr, "fire: huge force v %.17g %.17g %.17g\n", v[0], v[1], v[2]);
        return fail("huge force velocity");
    }
    if (x[0] != 1.0 + step || x[1] != 2.0 + step || x[2] != 3.0 + step) {
        fprintf(stderr, "fire: huge force x %.17g %.17g %.17g\n", x[0], x[1], x[2]);
        return fail("huge force position");
    }
    double zero[3] = {0.0, 0.0, 0.0};
    double wide[3] = {big, big, big};
    double origin[3] = {1.0, 2.0, 3.0};
    if (cpmdc_fire_integrate(1, &mass, zero, origin, wide, dt, alpha, max_step) != 0) {
        return fail("huge zero force");
    }
    const double kept = (1.0 - alpha) * big;
    if (wide[0] != kept || wide[1] != kept || wide[2] != kept) {
        fprintf(stderr, "fire: huge zero v %.17g\n", wide[0]);
        return fail("huge zero velocity");
    }
    if (origin[0] != 1.0 + step || origin[1] != 2.0 + step || origin[2] != 3.0 + step) {
        fprintf(stderr, "fire: huge zero x %.17g %.17g %.17g\n", origin[0], origin[1], origin[2]);
        return fail("huge zero position");
    }
    const double large = 1e200;
    double both[3] = {large, large, large};
    double flat[3] = {0.0, 0.0, 0.0};
    double place[3] = {0.0, 0.0, 0.0};
    if (cpmdc_fire_integrate(1, &mass, both, place, flat, dt, alpha, max_step) != 0) {
        return fail("large finite force");
    }
    const double fscale = large;
    const double froot = sqrt(3.0);
    const double fnorm = fscale * froot;
    const double vm = dt * large;
    const double vnorm = vm * froot;
    const double keep = 1.0 - alpha;
    const double mixed = keep * vm + (alpha * vnorm) * (large / fnorm);
    const double dr = dt * mixed;
    const double clip_peak = fabs(dr);
    const double clip_root = sqrt(3.0);
    const double clipped = (max_step / clip_root) * (dr / clip_peak);
    const double expect_v[3] = {mixed, mixed, mixed};
    const double expect_x[3] = {clipped, clipped, clipped};
    if (memcmp(flat, expect_v, sizeof expect_v) != 0 ||
        memcmp(place, expect_x, sizeof expect_x) != 0) {
        fprintf(stderr, "fire: large finite v %.17g x %.17g\n", flat[0], place[0]);
        return fail("large finite values");
    }
    return 0;
}

static int velocity_only_overflow(void) {
    const double mass = 1.0;
    const double dt = 0.1;
    const double alpha = 0.25;
    const double max_step = 0.2;
    const double speed = 0.8 * DBL_MAX;
    double force[3] = {1.0, 0.0, 0.0};
    double x[3] = {0.0, 0.0, 0.0};
    double v[3] = {speed, speed, 0.0};
    if (cpmdc_fire_integrate(1, &mass, force, x, v, dt, alpha, max_step) != 0) {
        return fail("velocity overflow");
    }
    double vm[3] = {speed + dt * force[0] / mass, speed, 0.0};
    const double fscale = 1.0;
    const double froot = 1.0;
    const double fnorm = fscale * froot;
    double vscale = 0.0;
    for (int i = 0; i < 3; ++i) {
        const double mag = fabs(vm[i]);
        if (mag > vscale) {
            vscale = mag;
        }
    }
    double vsum = 0.0;
    for (int i = 0; i < 3; ++i) {
        const double scaled = vm[i] / vscale;
        vsum += scaled * scaled;
    }
    const double vroot = sqrt(vsum);
    if (!isfinite(fnorm) || isfinite(vscale * vroot)) {
        return fail("velocity overflow branch");
    }
    const double keep = 1.0 - alpha;
    double mixed[3];
    double peak = 0.0;
    for (int i = 0; i < 3; ++i) {
        const double unit = (force[i] / fscale) / froot;
        const double inner = keep * (vm[i] / vscale) + (alpha * vroot) * unit;
        mixed[i] = vscale * inner;
        const double mag = fabs(dt * mixed[i]);
        if (mag > peak) {
            peak = mag;
        }
    }
    double sum = 0.0;
    for (int i = 0; i < 3; ++i) {
        const double scaled = (dt * mixed[i]) / peak;
        sum += scaled * scaled;
    }
    const double root = sqrt(sum);
    double expect_x[3];
    for (int i = 0; i < 3; ++i) {
        const double dr = dt * mixed[i];
        expect_x[i] = (max_step / root) * (dr / peak);
    }
    if (memcmp(v, mixed, sizeof mixed) != 0 || memcmp(x, expect_x, sizeof expect_x) != 0) {
        fprintf(stderr, "fire: velocity overflow v %.17g %.17g %.17g x %.17g %.17g %.17g\n", v[0],
                v[1], v[2], x[0], x[1], x[2]);
        return fail("velocity overflow values");
    }
    return 0;
}

static int zero_force_huge_velocity(void) {
    const double mass = 1.0;
    const double dt = 1e-20;
    const double alpha = 0.25;
    const double max_step = 1e300;
    double force[3] = {0.0, 0.0, 0.0};
    double x[3] = {0.0, 0.0, 0.0};
    double v[3] = {DBL_MAX, DBL_MAX, DBL_MAX};
    if (cpmdc_fire_integrate(1, &mass, force, x, v, dt, alpha, max_step) != 0) {
        return fail("zero force huge velocity");
    }
    const double mixed = (1.0 - alpha) * DBL_MAX;
    if (isfinite(mixed * sqrt(3.0))) {
        return fail("zero force huge velocity norm");
    }
    const double expect_v[3] = {mixed, mixed, mixed};
    const double step = dt * mixed;
    const double expect_x[3] = {step, step, step};
    if (memcmp(v, expect_v, sizeof expect_v) != 0 || memcmp(x, expect_x, sizeof expect_x) != 0) {
        fprintf(stderr, "fire: zero force huge v %.17g x %.17g\n", v[0], x[0]);
        return fail("zero force huge velocity values");
    }
    return 0;
}

static int cancel_to_zero_velocity(void) {
    const double mass = 1.0;
    const double dt = 1.0;
    const double alpha = 0.5;
    const double max_step = 1.0;
    double force[3] = {DBL_MAX, DBL_MAX, 0.0};
    double x[3] = {4.0, 5.0, 6.0};
    double v[3] = {-DBL_MAX, -DBL_MAX, 0.0};
    const double expect_x[3] = {4.0, 5.0, 6.0};
    const double expect_v[3] = {0.0, 0.0, 0.0};
    if (isfinite(DBL_MAX * sqrt(2.0))) {
        return fail("cancel force norm");
    }
    if (cpmdc_fire_integrate(1, &mass, force, x, v, dt, alpha, max_step) != 0) {
        return fail("cancel to zero velocity");
    }
    if (memcmp(v, expect_v, sizeof expect_v) != 0 || memcmp(x, expect_x, sizeof expect_x) != 0) {
        fprintf(stderr, "fire: cancel v %.17g %.17g %.17g x %.17g %.17g %.17g\n", v[0], v[1], v[2],
                x[0], x[1], x[2]);
        return fail("cancel to zero velocity values");
    }
    return 0;
}

static int zero_power(void) {
    double force[3] = {0.0, 1.0, 0.0};
    double x[3] = {1.0, 2.0, 3.0};
    double v[3] = {0.4, 0.0, 0.0};
    double dt = 0.1;
    double alpha = 0.1;
    int n_pos = 2;
    int primed = 1;
    int refresh = 7;
    if (cpmdc_fire_control(1, force, x, v, &dt, 1.0, 0.002, &alpha, 0.25, 1.1, 0.5, 0.99, 20,
                           &n_pos, &primed, &refresh) != 0) {
        return fail("zero power");
    }
    if (refresh != 1 || n_pos != 0 || !near(dt, 0.05) || !near(x[0], 0.99) || v[0] != 0.0) {
        return fail("zero power values");
    }
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 2) {
        return fail("missing library path");
    }
    if (mixed_step() || half_step() || cap_dt_max() || floor_dt_min() || zero_force() ||
        clip_displacement() || delay_then_grow() || first_call() || two_masses() || harmonic() ||
        rejected() || zero_power() || large_velocity_small_force() ||
        clipped_overflow_cases() || huge_force_direction() || velocity_only_overflow() ||
        zero_force_huge_velocity() || cancel_to_zero_velocity() ||
        library_has_no_symbol(argv[1])) {
        return 1;
    }
    return 0;
}
