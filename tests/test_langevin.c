/* C11 hides MAP_ANONYMOUS unless this is defined before any system header. */
#define _DEFAULT_SOURCE
#include "cpmdc_langevin.h"

#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <unistd.h>

static int fail(const char *msg) {
    fprintf(stderr, "langevin: %s\n", msg);
    return 1;
}

static int close_to(double got, double ref) {
    const double scale = fabs(ref) > 1.0 ? fabs(ref) : 1.0;
    return fabs(got - ref) <= 1e-12 * scale;
}

static int coefficients_reject(void) {
    double c1 = 3.0;
    double c2 = 4.0;
    double c3 = 5.0;
    double c4 = 6.0;
    double c5 = 7.0;
    if (cpmdc_langevin_coefficients(0.1, 1.0, 0.2, 1.0, NULL, &c2, &c3, &c4, &c5) != -1) {
        return fail("null coefficient pointer was accepted");
    }
    if (c2 != 4.0 || c3 != 5.0 || c4 != 6.0 || c5 != 7.0) {
        return fail("null coefficient pointer wrote an output");
    }
    if (cpmdc_langevin_coefficients(-0.1, 1.0, 0.2, 1.0, &c1, &c2, &c3, &c4, &c5) != -1 ||
        c1 != 3.0) {
        return fail("negative dt was accepted or wrote c1");
    }
    if (cpmdc_langevin_coefficients(0.1, -1.0, 0.2, 1.0, &c1, &c2, &c3, &c4, &c5) != -1 ||
        c1 != 3.0) {
        return fail("negative kT was accepted");
    }
    if (cpmdc_langevin_coefficients(0.1, 1.0, -0.2, 1.0, &c1, &c2, &c3, &c4, &c5) != -1 ||
        c1 != 3.0) {
        return fail("negative friction was accepted");
    }
    if (cpmdc_langevin_coefficients(0.1, 1.0, 0.2, 0.0, &c1, &c2, &c3, &c4, &c5) != -1 ||
        c1 != 3.0) {
        return fail("zero mass was accepted");
    }
    if (cpmdc_langevin_coefficients(NAN, 1.0, 0.2, 1.0, &c1, &c2, &c3, &c4, &c5) != -1 ||
        c1 != 3.0) {
        return fail("NaN dt was accepted");
    }
    if (cpmdc_langevin_coefficients(0.0, 0.0, 0.0, 2.0, &c1, &c2, &c3, &c4, &c5) != 0) {
        return fail("zero step was rejected");
    }
    if (c1 != 0.0 || c2 != 0.0 || c3 != 0.0 || c4 != 0.0 || c5 != 0.0) {
        return fail("zero step coefficients were not zero");
    }
    if (cpmdc_langevin_coefficients(0.5, 3.0, 0.0, 2.0, &c1, &c2, &c3, &c4, &c5) != 0) {
        return fail("friction zero coefficients were rejected");
    }
    if (c1 != 0.25 || c2 != 0.0 || c3 != 0.0 || c4 != 0.0 || c5 != 0.0) {
        return fail("friction zero is not velocity Verlet");
    }
    return 0;
}

static int verlet_exact(void) {
    const double nan = NAN;
    double mass = 2.0;
    double force = 4.0;
    double x = 0.0;
    double v = 1.0;
    double rnd = 9.0;
    double x0 = 0.0;
    double v0 = 1.0;
    double pad[2] = {8.0, 8.0};
    double force3[3] = {4.0, 0.0, 0.0};
    double x3[3] = {0.0, pad[0], pad[1]};
    double v3[3] = {1.0, 3.0, 5.0};
    double rnd3[3] = {9.0, 9.0, 9.0};
    if (cpmdc_langevin_advance(1, 0.5, 1.0, 0.0, &mass, force3, x3, v3, &nan, &nan, rnd3) !=
        0) {
        return fail("friction zero advance rejected NaN noise");
    }
    if (v3[0] != 1.5 || x3[0] != 0.75 || rnd3[0] != 0.0 || v3[1] != 3.0 || x3[1] != 9.5) {
        fprintf(stderr, "langevin: verlet v0 %.17g x0 %.17g rnd0 %.17g v1 %.17g x1 %.17g\n",
                v3[0], x3[0], rnd3[0], v3[1], x3[1]);
        return fail("friction zero advance is not velocity Verlet");
    }
    force3[0] = -2.0;
    if (cpmdc_langevin_complete(1, 0.5, 0.0, &mass, force3, v3, NULL) != 0) {
        return fail("friction zero complete rejected a null noise buffer");
    }
    if (v3[0] != 1.25) {
        return fail("friction zero complete is not velocity Verlet");
    }
    x = x0;
    v = v0;
    rnd = 9.0;
    force = 4.0;
    if (cpmdc_langevin_advance(0, 0.5, 0.0, 0.0, &mass, &force, &x, &v, NULL, NULL, &rnd) !=
            -1 ||
        x != x0 || v != v0 || rnd != 9.0) {
        return fail("n below 1 wrote a coordinate");
    }
    double force_bad[3] = {NAN, 0.0, 0.0};
    double x_bad[3] = {1.25, 0.0, 0.0};
    double v_bad[3] = {2.5, 0.0, 0.0};
    double rnd_bad[3] = {3.5, 3.5, 3.5};
    if (cpmdc_langevin_advance(1, 0.5, 0.0, 0.0, &mass, force_bad, x_bad, v_bad, NULL, NULL,
                               rnd_bad) != -1 ||
        x_bad[0] != 1.25 || v_bad[0] != 2.5 || rnd_bad[0] != 3.5) {
        return fail("NaN force wrote a coordinate");
    }
    (void)pad;
    return 0;
}

static int oracle_step(void) {
    const double dt = 0.1;
    const double kT = 2.0;
    const double friction = 0.3;
    const double mass_value = 4.0;
    const double expect_c1 = 0.049625;
    const double expect_c2 = 0.0148875;
    const double expect_c3 = 0.08595302132560553;
    const double expect_c4 = 0.00075;
    const double expect_c5 = 0.005;
    const double expect_v1 = 0.3258796149279239;
    const double expect_x1 = -0.4729120385072076;
    const double expect_v2 = 0.3789186345886083;
    const double expect_v1_atom1 = 0.86184049657139783;
    const double expect_x1_atom1 = 0.087598263219512876;
    const double expect_rv_atom1 = -0.048834503428602058;
    const double expect_v2_atom1 = 0.72573784275008901;
    double c1 = 0.0;
    double c2 = 0.0;
    double c3 = 0.0;
    double c4 = 0.0;
    double c5 = 0.0;
    if (cpmdc_langevin_coefficients(dt, kT, friction, mass_value, &c1, &c2, &c3, &c4, &c5) !=
        0) {
        return fail("oracle coefficients rejected");
    }
    if (!close_to(c1, expect_c1) || !close_to(c2, expect_c2) || !close_to(c3, expect_c3) ||
        !close_to(c4, expect_c4) || !close_to(c5, expect_c5)) {
        fprintf(stderr, "langevin: c %.17g %.17g %.17g %.17g %.17g\n", c1, c2, c3, c4, c5);
        return fail("oracle coefficients disagree");
    }
    double mass[2] = {4.0, 2.0};
    double force[6] = {1.5, 0.0, 0.0, -3.0, 0.0, 0.0};
    double x[6] = {-0.5, 1.0, 2.0, 0.0, 0.0, 0.0};
    double v[6] = {0.25, 0.0, 0.0, 1.0, 0.0, 0.0};
    double xi[6] = {0.7, 0.0, 0.0, -0.4, 0.0, 0.0};
    double eta[6] = {-1.1, 0.0, 0.0, 0.2, 0.0, 0.0};
    double rnd[6] = {8.0, 8.0, 8.0, 8.0, 8.0, 8.0};
    const double x_keep = x[1];
    const double v_keep = v[1];
    if (cpmdc_langevin_advance(2, dt, kT, friction, mass, force, x, v, xi, eta, rnd) != 0) {
        return fail("oracle advance rejected");
    }
    if (!close_to(v[0], expect_v1) || !close_to(x[0], expect_x1) || x[1] != x_keep ||
        v[1] != v_keep || !close_to(v[3], expect_v1_atom1) ||
        !close_to(x[3], expect_x1_atom1) || !close_to(rnd[3], expect_rv_atom1) ||
        v[4] != 0.0 || x[4] != 0.0 || rnd[4] != 0.0) {
        fprintf(stderr, "langevin: step v %.17g x %.17g atom1 v %.17g x %.17g rnd %.17g\n",
                v[0], x[0], v[3], x[3], rnd[3]);
        return fail("oracle advance disagrees");
    }
    force[0] = -0.25;
    if (cpmdc_langevin_complete(2, dt, friction, mass, force, v, rnd) != 0) {
        return fail("oracle complete rejected");
    }
    if (!close_to(v[0], expect_v2) || v[1] != v_keep || !close_to(v[3], expect_v2_atom1) ||
        v[4] != 0.0) {
        fprintf(stderr, "langevin: complete v %.17g atom1 %.17g\n", v[0], v[3]);
        return fail("oracle complete disagrees");
    }
    x[0] = 1.0;
    v[0] = 0.0;
    rnd[0] = 4.0;
    xi[0] = NAN;
    if (cpmdc_langevin_advance(2, dt, kT, friction, mass, force, x, v, xi, eta, rnd) != -1 ||
        x[0] != 1.0 || v[0] != 0.0 || rnd[0] != 4.0) {
        return fail("NaN noise wrote a coordinate");
    }
    return 0;
}

static double energy(double x, double v) {
    return 0.5 * v * v + 0.5 * x * x;
}

static int oscillator(double friction, int steps, double *final_energy) {
    double mass = 1.0;
    double x3[3] = {1.0, 0.0, 0.0};
    double v3[3] = {0.0, 0.0, 0.0};
    double force[3];
    double rnd[3];
    const double dt = 0.05;
    for (int step = 0; step < steps; ++step) {
        force[0] = -x3[0];
        force[1] = 0.0;
        force[2] = 0.0;
        if (cpmdc_langevin_advance(1, dt, 0.0, friction, &mass, force, x3, v3, NULL, NULL,
                                   rnd) != 0) {
            return fail("oscillator advance rejected");
        }
        force[0] = -x3[0];
        if (cpmdc_langevin_complete(1, dt, friction, &mass, force, v3, rnd) != 0) {
            return fail("oscillator complete rejected");
        }
    }
    *final_energy = energy(x3[0], v3[0]);
    return 0;
}

static int decay(void) {
    const double initial = 0.5;
    double held = 0.0;
    double damped = 0.0;
    if (oscillator(0.0, 400, &held) != 0 || oscillator(0.2, 400, &damped) != 0) {
        return 1;
    }
    printf("langevin_stat held %.9f damped %.9f initial %.9f\n", held, damped, initial);
    if (fabs(held - initial) > 0.02) {
        return fail("friction zero drifted off the oscillator");
    }
    if (!(damped < 0.5 * initial)) {
        return fail("friction did not remove energy at zero temperature");
    }
    return 0;
}

static int library_has_no_symbol(const char *path) {
    FILE *file = fopen(path, "rb");
    if (file == NULL) {
        fprintf(stderr, "langevin: cannot read %s\n", path);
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
    const char *needle = "cpmdc_langevin_advance";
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
        return fail("libcpmdc exports the Langevin step");
    }
    printf("langevin_stat absent %s bytes %ld\n", needle, size);
    return 0;
}

static int coeff_rejects(double dt, double kT, double friction, double mass, const char *msg) {
    double c1 = 3.0;
    double c2 = 4.0;
    double c3 = 5.0;
    double c4 = 6.0;
    double c5 = 7.0;
    if (cpmdc_langevin_coefficients(dt, kT, friction, mass, &c1, &c2, &c3, &c4, &c5) != -1 ||
        c1 != 3.0 || c2 != 4.0 || c3 != 5.0 || c4 != 6.0 || c5 != 7.0) {
        return fail(msg);
    }
    return 0;
}

static int coefficient_guards(void) {
    const double inf = INFINITY;
    if (coeff_rejects(-0.1, 0.0, 0.0, 1.0, "negative dt at zero friction and zero kT") != 0 ||
        coeff_rejects(-0.1, 1.0, 0.0, 1.0, "negative dt at zero friction") != 0 ||
        coeff_rejects(0.1, -1.0, -0.2, 1.0, "negative kT and friction") != 0 ||
        coeff_rejects(0.1, 1.0, 0.0, 0.0, "zero mass at zero friction") != 0 ||
        coeff_rejects(0.1, -1.0, 0.0, 1.0, "negative kT at zero friction") != 0 ||
        coeff_rejects(0.1, 0.0, -0.2, 1.0, "negative friction at zero kT") != 0 ||
        coeff_rejects(0.1, 1.0, 0.0, -1.0, "negative mass at zero friction") != 0 ||
        coeff_rejects(0.1, NAN, 0.0, 1.0, "NaN kT at zero friction") != 0 ||
        coeff_rejects(0.1, inf, 0.0, 1.0, "infinite kT at zero friction") != 0 ||
        coeff_rejects(0.1, 1.0, 0.0, inf, "infinite mass at zero friction") != 0 ||
        coeff_rejects(0.1, 1.0, 0.2, inf, "infinite mass") != 0 ||
        coeff_rejects(1e300, 1.0, 1.0, 1.0, "non-finite coefficients") != 0) {
        return 1;
    }
    return 0;
}

static int advance_quiet(double dt, double kT, double friction, double mass, double force,
                         double x, double v, const double *xi, const double *eta, const char *msg) {
    double mm = mass;
    double ff[3] = {force, 0.0, 0.0};
    double xx[3] = {x, 1.0, 2.0};
    double vv[3] = {v, 3.0, 4.0};
    double rr[3] = {9.0, 9.0, 9.0};
    if (cpmdc_langevin_advance(1, dt, kT, friction, &mm, ff, xx, vv, xi, eta, rr) != -1 ||
        xx[0] != x || xx[1] != 1.0 || xx[2] != 2.0 || vv[0] != v || vv[1] != 3.0 || vv[2] != 4.0 ||
        rr[0] != 9.0 || rr[1] != 9.0 || rr[2] != 9.0) {
        fprintf(stderr, "langevin: %s wrote x %.17g v %.17g rnd %.17g\n", msg, xx[0], vv[0], rr[0]);
        return fail(msg);
    }
    return 0;
}

static int advance_guards(void) {
    double mass = 1.0;
    double force = 1.0;
    double x = 1.5;
    double v = 2.5;
    double rnd = 9.0;
    double xi = 0.0;
    double eta = 0.0;
    if (cpmdc_langevin_advance(1, 0.1, 0.0, 0.0, NULL, &force, &x, &v, NULL, NULL, &rnd) != -1 ||
        x != 1.5 || v != 2.5 || rnd != 9.0) {
        return fail("null mass was accepted");
    }
    if (cpmdc_langevin_advance(1, 0.1, 0.0, 0.0, &mass, NULL, &x, &v, NULL, NULL, &rnd) != -1 ||
        x != 1.5 || v != 2.5 || rnd != 9.0) {
        return fail("null force was accepted");
    }
    if (cpmdc_langevin_advance(1, 0.1, 0.0, 0.0, &mass, &force, NULL, &v, NULL, NULL, &rnd) !=
            -1 ||
        v != 2.5 || rnd != 9.0) {
        return fail("null position was accepted");
    }
    x = 1.5;
    if (cpmdc_langevin_advance(1, 0.1, 0.0, 0.0, &mass, &force, &x, NULL, NULL, NULL, &rnd) !=
            -1 ||
        x != 1.5 || rnd != 9.0) {
        return fail("null velocity was accepted");
    }
    v = 2.5;
    if (cpmdc_langevin_advance(1, 0.1, 0.0, 0.0, &mass, &force, &x, &v, NULL, NULL, NULL) != -1 ||
        x != 1.5 || v != 2.5) {
        return fail("null noise buffer was accepted");
    }
    rnd = 9.0;
    if (cpmdc_langevin_advance(1, 0.1, 1.0, 0.2, &mass, &force, &x, &v, NULL, &eta, &rnd) != -1 ||
        x != 1.5 || v != 2.5 || rnd != 9.0) {
        return fail("null xi was accepted");
    }
    if (cpmdc_langevin_advance(1, 0.1, 1.0, 0.2, &mass, &force, &x, &v, &xi, NULL, &rnd) != -1 ||
        x != 1.5 || v != 2.5 || rnd != 9.0) {
        return fail("null eta was accepted");
    }
    if (advance_quiet(-0.1, 0.0, 0.0, 1.0, 1.0, 1.5, 2.5, NULL, NULL, "negative dt advance") !=
            0 ||
        advance_quiet(0.1, 0.0, -0.2, 1.0, 1.0, 1.5, 2.5, NULL, NULL,
                      "negative friction advance") != 0 ||
        advance_quiet(0.1, -1.0, 0.0, 1.0, 1.0, 1.5, 2.5, NULL, NULL, "negative kT advance") !=
            0 ||
        advance_quiet(0.1, NAN, 0.0, 1.0, 1.0, 1.5, 2.5, NULL, NULL, "NaN kT advance") != 0 ||
        advance_quiet(0.1, 0.0, 0.0, NAN, 1.0, 1.5, 2.5, NULL, NULL, "NaN mass advance") != 0 ||
        advance_quiet(0.1, 0.0, 0.0, 1.0, NAN, 1.5, 2.5, NULL, NULL, "NaN force advance") != 0) {
        return 1;
    }
    {
        double mm = 1.0;
        double ff[3] = {1.0, 0.0, 0.0};
        double xx[3] = {NAN, 1.0, 2.0};
        double vv[3] = {2.5, 3.0, 4.0};
        double rr[3] = {9.0, 9.0, 9.0};
        if (cpmdc_langevin_advance(1, 0.1, 0.0, 0.0, &mm, ff, xx, vv, NULL, NULL, rr) != -1 ||
            isfinite(xx[0]) || vv[0] != 2.5 || rr[0] != 9.0) {
            return fail("NaN position advance was accepted");
        }
        xx[0] = 1.5;
        xx[1] = 1.0;
        xx[2] = 2.0;
        vv[0] = NAN;
        vv[1] = 3.0;
        vv[2] = 4.0;
        rr[0] = 9.0;
        rr[1] = 9.0;
        rr[2] = 9.0;
        if (cpmdc_langevin_advance(1, 0.1, 0.0, 0.0, &mm, ff, xx, vv, NULL, NULL, rr) != -1 ||
            xx[0] != 1.5 || isfinite(vv[0]) || rr[0] != 9.0) {
            return fail("NaN velocity advance was accepted");
        }
    }
    double xi_bad[3] = {NAN, 0.0, 0.0};
    double eta_bad[3] = {0.0, 0.0, 0.0};
    if (advance_quiet(0.1, 1.0, 0.2, 1.0, 1.0, 1.5, 2.5, xi_bad, eta_bad, "NaN xi advance") != 0) {
        return 1;
    }
    xi_bad[0] = 0.0;
    eta_bad[0] = NAN;
    if (advance_quiet(0.1, 1.0, 0.2, 1.0, 1.0, 1.5, 2.5, xi_bad, eta_bad, "NaN eta advance") !=
        0) {
        return 1;
    }
    mass = INFINITY;
    xi = 0.0;
    eta = 0.0;
    x = 1.5;
    v = 2.5;
    rnd = 9.0;
    force = 1.0;
    if (cpmdc_langevin_advance(1, 0.1, 1.0, 0.2, &mass, &force, &x, &v, &xi, &eta, &rnd) != -1 ||
        x != 1.5 || v != 2.5 || rnd != 9.0) {
        return fail("infinite mass was accepted");
    }
    if (cpmdc_langevin_advance(-1, 0.1, 0.0, 0.0, &mass, &force, &x, &v, NULL, NULL, &rnd) !=
            -1 ||
        x != 1.5 || v != 2.5 || rnd != 9.0) {
        return fail("negative n was accepted");
    }
    return 0;
}

static int count_ceiling(void) {
    const int over = INT_MAX / 3 + 1;
    const long page = sysconf(_SC_PAGESIZE);
    if (page < (long)sizeof(double)) {
        return fail("count ceiling has no page");
    }
    char *guard = mmap(NULL, (size_t)page * 2, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS,
                       -1, 0);
    if (guard == MAP_FAILED) {
        return fail("count ceiling could not map a guard page");
    }
    if (mprotect(guard + page, (size_t)page, PROT_NONE) != 0) {
        munmap(guard, (size_t)page * 2);
        return fail("count ceiling could not map a guard page");
    }
    /* The next double is not readable, so a missing ceiling faults. */
    double *slot = (double *)(guard + page) - 1;
    *slot = 1.0;
    if (cpmdc_langevin_advance(over, 0.1, 0.0, 0.0, slot, slot, slot, slot, NULL, NULL, slot) !=
            -1 ||
        *slot != 1.0) {
        munmap(guard, (size_t)page * 2);
        return fail("count above INT_MAX/3 was accepted");
    }
    if (cpmdc_langevin_complete(over, 0.1, 0.0, slot, slot, slot, NULL) != -1 || *slot != 1.0) {
        munmap(guard, (size_t)page * 2);
        return fail("complete count above INT_MAX/3 was accepted");
    }
    munmap(guard, (size_t)page * 2);
    return 0;
}

static int overlap_rejected(void) {
    double mass = 1.0;
    double force[3] = {0.0, 0.0, 0.0};
    double shared[3] = {1.0, 0.0, 0.0};
    double rnd[3] = {7.0, 7.0, 7.0};
    if (cpmdc_langevin_advance(1, 0.5, 0.0, 0.0, &mass, force, shared, shared, NULL, NULL, rnd) !=
            -1 ||
        shared[0] != 1.0 || shared[1] != 0.0 || shared[2] != 0.0 || rnd[0] != 7.0) {
        fprintf(stderr, "langevin: overlap x %.17g rnd %.17g\n", shared[0], rnd[0]);
        return fail("overlapping position and velocity was accepted");
    }
    return 0;
}

static int alias_same(const double *got, const double *saved, size_t n) {
    return memcmp(got, saved, n * sizeof(double)) == 0;
}

static int alias_rejected(void) {
    {
        /* force at store, positions at store+1, velocities at store+5. */
        double mass = 1e-300;
        double store[8] = {1.0, 0.0, 0.0, 0.0, 3.0, 0.0, 0.0, 0.0};
        double saved[8];
        double rnd[3] = {9.0, 6.0, 5.0};
        double rnd_saved[3];
        memcpy(saved, store, sizeof store);
        memcpy(rnd_saved, rnd, sizeof rnd);
        const double mass_saved = mass;
        double *force = store;
        double *x = store + 1;
        double *v = store + 5;
        if (cpmdc_langevin_advance(1, 1.0, 0.0, 0.0, &mass, force, x, v, NULL, NULL, rnd) !=
                -1 ||
            !alias_same(store, saved, 8) || !alias_same(rnd, rnd_saved, 3) || mass != mass_saved) {
            fprintf(stderr, "langevin: force/x alias x0 %.17g v0 %.17g rnd0 %.17g store1 %.17g\n",
                    x[0], v[0], rnd[0], store[1]);
            return fail("force overlapping positions wrote a coordinate");
        }
    }
    {
        double mass = 1.0;
        double x[3] = {0.25, 0.25, 0.25};
        double x_saved[3];
        double rnd[3] = {4.0, 4.0, 4.0};
        double rnd_saved[3];
        double store[4] = {2.0, 0.0, 0.0, 0.0};
        double saved[4];
        memcpy(x_saved, x, sizeof x);
        memcpy(rnd_saved, rnd, sizeof rnd);
        memcpy(saved, store, sizeof store);
        double *force = store;
        double *v = store + 1;
        if (cpmdc_langevin_advance(1, 1.0, 0.0, 0.0, &mass, force, x, v, NULL, NULL, rnd) !=
                -1 ||
            !alias_same(store, saved, 4) || !alias_same(x, x_saved, 3) ||
            !alias_same(rnd, rnd_saved, 3)) {
            fprintf(stderr, "langevin: force/v alias x0 %.17g v0 %.17g rnd0 %.17g\n", x[0], v[0],
                    rnd[0]);
            return fail("force overlapping velocities wrote a coordinate");
        }
    }
    {
        double mass = 1.0;
        double x[3] = {0.2, 0.2, 0.2};
        double x_saved[3];
        double v[3] = {0.3, 0.3, 0.3};
        double v_saved[3];
        double store[4] = {1.0, 8.0, 8.0, 8.0};
        double saved[4];
        memcpy(x_saved, x, sizeof x);
        memcpy(v_saved, v, sizeof v);
        memcpy(saved, store, sizeof store);
        double *force = store;
        double *rnd = store + 1;
        if (cpmdc_langevin_advance(1, 1.0, 0.0, 0.0, &mass, force, x, v, NULL, NULL, rnd) !=
                -1 ||
            !alias_same(store, saved, 4) || !alias_same(x, x_saved, 3) ||
            !alias_same(v, v_saved, 3)) {
            fprintf(stderr, "langevin: force/rnd alias x0 %.17g v0 %.17g rnd0 %.17g\n", x[0], v[0],
                    rnd[0]);
            return fail("force overlapping velocity noise wrote a coordinate");
        }
    }
    {
        double mass = 1e-300;
        double store[4] = {1.0, 0.0, 0.0, 0.0};
        double saved[4];
        memcpy(saved, store, sizeof store);
        const double mass_saved = mass;
        double *force = store;
        double *v = store + 1;
        if (cpmdc_langevin_complete(1, 1.0, 0.0, &mass, force, v, NULL) != -1 ||
            !alias_same(store, saved, 4) || mass != mass_saved) {
            fprintf(stderr, "langevin: complete force/v alias v0 %.17g store1 %.17g\n", v[0],
                    store[1]);
            return fail("complete force overlapping velocities wrote a coordinate");
        }
    }
    {
        double mass = 1.0;
        double v[3] = {1.0, 0.0, 0.0};
        double v_saved[3];
        double store[4] = {2.0, 0.3, 0.3, 0.3};
        double saved[4];
        memcpy(v_saved, v, sizeof v);
        memcpy(saved, store, sizeof store);
        double *force = store;
        double *rnd = store + 1;
        if (cpmdc_langevin_complete(1, 0.5, 0.2, &mass, force, v, rnd) != -1 ||
            !alias_same(store, saved, 4) || !alias_same(v, v_saved, 3)) {
            fprintf(stderr, "langevin: complete force/rnd alias v0 %.17g rnd0 %.17g\n", v[0],
                    rnd[0]);
            return fail("complete force overlapping velocity noise wrote a coordinate");
        }
    }
    {
        double mass = 1.0;
        double force[3] = {0.0, 0.0, 0.0};
        double force_saved[3];
        double shared[3] = {1.0, 0.0, 0.0};
        double shared_saved[3];
        memcpy(force_saved, force, sizeof force);
        memcpy(shared_saved, shared, sizeof shared);
        if (cpmdc_langevin_complete(1, 0.5, 0.2, &mass, force, shared, shared) != -1 ||
            !alias_same(force, force_saved, 3) || !alias_same(shared, shared_saved, 3)) {
            fprintf(stderr, "langevin: complete v/rnd alias v0 %.17g\n", shared[0]);
            return fail("complete velocity overlapping velocity noise wrote a coordinate");
        }
    }
    return 0;
}

static int advance_dry_run(void) {
    double mass[2] = {1.0, 1e-300};
    double force[6] = {1.0, 0.0, 0.0, 1e308, 0.0, 0.0};
    double x[6] = {0.5, 0.0, 0.0, 0.0, 0.0, 0.0};
    double v[6] = {0.25, 0.0, 0.0, 0.0, 0.0, 0.0};
    double rnd[6] = {7.0, 7.0, 7.0, 7.0, 7.0, 7.0};
    if (cpmdc_langevin_advance(2, 0.1, 0.0, 0.0, mass, force, x, v, NULL, NULL, rnd) != -1 ||
        x[0] != 0.5 || v[0] != 0.25 || rnd[0] != 7.0) {
        fprintf(stderr, "langevin: dry advance x %.17g v %.17g rnd %.17g\n", x[0], v[0], rnd[0]);
        return fail("advance dry run wrote atom 0");
    }
    return 0;
}

static int complete_quiet(double dt, double friction, double mass, double force, double v,
                          const double *rnd, const char *msg) {
    double mm = mass;
    double ff[3] = {force, 0.0, 0.0};
    double vv[3] = {v, 3.0, 4.0};
    double rnd_buf[3] = {0.0, 0.0, 0.0};
    const double *rnd_ptr = NULL;
    if (rnd != NULL) {
        rnd_buf[0] = rnd[0];
        rnd_ptr = rnd_buf;
    }
    if (cpmdc_langevin_complete(1, dt, friction, &mm, ff, vv, rnd_ptr) != -1 || vv[0] != v ||
        vv[1] != 3.0 || vv[2] != 4.0) {
        fprintf(stderr, "langevin: %s wrote v %.17g\n", msg, vv[0]);
        return fail(msg);
    }
    return 0;
}

static int complete_guards(void) {
    double mass = 1.0;
    double force = 1.0;
    double v = 2.5;
    double rnd = 0.0;
    if (cpmdc_langevin_complete(1, 0.1, 0.0, NULL, &force, &v, NULL) != -1 || v != 2.5) {
        return fail("null complete mass was accepted");
    }
    if (cpmdc_langevin_complete(1, 0.1, 0.0, &mass, NULL, &v, NULL) != -1 || v != 2.5) {
        return fail("null complete force was accepted");
    }
    if (cpmdc_langevin_complete(1, 0.1, 0.0, &mass, &force, NULL, NULL) != -1) {
        return fail("null complete velocity was accepted");
    }
    v = 2.5;
    if (cpmdc_langevin_complete(1, 0.1, 0.2, &mass, &force, &v, NULL) != -1 || v != 2.5) {
        return fail("null complete noise was accepted");
    }
    if (complete_quiet(-0.1, 0.0, 1.0, 1.0, 2.5, NULL, "negative dt complete") != 0 ||
        complete_quiet(0.1, -0.2, 1.0, 1.0, 2.5, &rnd, "negative friction complete") != 0 ||
        complete_quiet(0.1, 0.0, NAN, 1.0, 2.5, NULL, "NaN mass complete") != 0 ||
        complete_quiet(0.1, 0.0, 1.0, NAN, 2.5, NULL, "NaN force complete") != 0) {
        return 1;
    }
    {
        double mm = 1.0;
        double ff[3] = {1.0, 0.0, 0.0};
        double vv[3] = {NAN, 3.0, 4.0};
        if (cpmdc_langevin_complete(1, 0.1, 0.0, &mm, ff, vv, NULL) != -1 || isfinite(vv[0])) {
            return fail("NaN velocity complete was accepted");
        }
    }
    rnd = NAN;
    if (complete_quiet(0.1, 0.2, 1.0, 1.0, 2.5, &rnd, "NaN noise complete") != 0) {
        return 1;
    }
    mass = 1.0;
    force = 1.0;
    v = 2.5;
    rnd = 0.0;
    if (cpmdc_langevin_complete(0, 0.1, 0.0, &mass, &force, &v, NULL) != -1 || v != 2.5) {
        return fail("complete n below 1 was accepted");
    }
    if (cpmdc_langevin_complete(-1, 0.1, 0.0, &mass, &force, &v, NULL) != -1 || v != 2.5) {
        return fail("complete negative n was accepted");
    }
    return 0;
}

static int complete_dry_run(void) {
    double mass[2] = {1.0, 1e-300};
    double force[6] = {1.0, 0.0, 0.0, 1e308, 0.0, 0.0};
    double v[6] = {0.25, 0.0, 0.0, 0.0, 0.0, 0.0};
    if (cpmdc_langevin_complete(2, 0.1, 0.0, mass, force, v, NULL) != -1 || v[0] != 0.25) {
        fprintf(stderr, "langevin: dry complete v %.17g\n", v[0]);
        return fail("complete dry run wrote atom 0");
    }
    return 0;
}

static int solve3(double m[3][4], double out[3]) {
    for (int col = 0; col < 3; ++col) {
        int pivot = col;
        for (int row = col + 1; row < 3; ++row) {
            if (fabs(m[row][col]) > fabs(m[pivot][col])) {
                pivot = row;
            }
        }
        if (!(fabs(m[pivot][col]) > 0.0)) {
            return -1;
        }
        if (pivot != col) {
            for (int j = col; j < 4; ++j) {
                const double tmp = m[col][j];
                m[col][j] = m[pivot][j];
                m[pivot][j] = tmp;
            }
        }
        const double scale = m[col][col];
        for (int j = col; j < 4; ++j) {
            m[col][j] /= scale;
        }
        for (int row = 0; row < 3; ++row) {
            if (row == col) {
                continue;
            }
            const double factor = m[row][col];
            for (int j = col; j < 4; ++j) {
                m[row][j] -= factor * m[col][j];
            }
        }
    }
    out[0] = m[0][3];
    out[1] = m[1][3];
    out[2] = m[2][3];
    return 0;
}

static int lyapunov(double a00, double a01, double a10, double a11, double b00, double b01,
                    double b10, double b11, double *sxx, double *svv, double *sxv) {
    const double qxx = b00 * b00 + b01 * b01;
    const double qvv = b10 * b10 + b11 * b11;
    const double qxv = b00 * b10 + b01 * b11;
    double m[3][4] = {
        {1.0 - a00 * a00, -a01 * a01, -2.0 * a00 * a01, qxx},
        {-a10 * a10, 1.0 - a11 * a11, -2.0 * a10 * a11, qvv},
        {-a00 * a10, -a01 * a11, 1.0 - (a01 * a10 + a00 * a11), qxv},
    };
    double sol[3];
    if (solve3(m, sol) != 0) {
        return -1;
    }
    *sxx = sol[0];
    *svv = sol[1];
    *sxv = sol[2];
    return 0;
}

static int oscillator_step(double dt, double x, double v, double xi, double eta, double *x_out,
                           double *v_out) {
    double mass = 1.0;
    double force[3] = {-x, 0.0, 0.0};
    double xx[3] = {x, 0.0, 0.0};
    double vv[3] = {v, 0.0, 0.0};
    double xii[3] = {xi, 0.0, 0.0};
    double et[3] = {eta, 0.0, 0.0};
    double rnd[3] = {0.0, 0.0, 0.0};
    if (cpmdc_langevin_advance(1, dt, 1.0, 1.0, &mass, force, xx, vv, xii, et, rnd) != 0) {
        return -1;
    }
    force[0] = -xx[0];
    if (cpmdc_langevin_complete(1, dt, 1.0, &mass, force, vv, rnd) != 0) {
        return -1;
    }
    *x_out = xx[0];
    *v_out = vv[0];
    return 0;
}

static void oscillator_formula(double dt, double c1, double c2, double c3, double c4, double c5,
                               double x, double v, double xi, double eta, double *x_out,
                               double *v_out) {
    const double rv = c3 * xi - c4 * eta;
    const double rp = c5 * eta;
    const double v1 = v + c1 * (-x) - c2 * v + rv;
    const double x1 = x + dt * v1 + rp;
    *x_out = x1;
    *v_out = v1 + c1 * (-x1) - c2 * v1 + rv;
}

static int stationary_variance(void) {
    const double dt = 0.05;
    double c1 = 0.0;
    double c2 = 0.0;
    double c3 = 0.0;
    double c4 = 0.0;
    double c5 = 0.0;
    if (cpmdc_langevin_coefficients(dt, 1.0, 1.0, 1.0, &c1, &c2, &c3, &c4, &c5) != 0) {
        return fail("stationary coefficients rejected");
    }
    const double args[5][4] = {
        {1.0, 0.0, 0.0, 0.0}, {0.0, 1.0, 0.0, 0.0}, {0.0, 0.0, 1.0, 0.0},
        {0.0, 0.0, 0.0, 1.0}, {0.0, 0.0, 0.0, 0.0},
    };
    double got[5][2];
    double formula[5][2];
    for (int i = 0; i < 5; ++i) {
        if (oscillator_step(dt, args[i][0], args[i][1], args[i][2], args[i][3], &got[i][0],
                            &got[i][1]) != 0) {
            return fail("stationary step rejected");
        }
        oscillator_formula(dt, c1, c2, c3, c4, c5, args[i][0], args[i][1], args[i][2], args[i][3],
                           &formula[i][0], &formula[i][1]);
        if (!close_to(got[i][0], formula[i][0]) || !close_to(got[i][1], formula[i][1])) {
            fprintf(stderr, "langevin: map %d got %.17g %.17g formula %.17g %.17g\n", i, got[i][0],
                    got[i][1], formula[i][0], formula[i][1]);
            return fail("stationary map disagrees with the coefficients");
        }
    }
    const double x = 0.3;
    const double v = -0.7;
    const double xi = 1.2;
    const double eta = -0.4;
    double linear_x = 0.0;
    double linear_v = 0.0;
    double stepped_x = 0.0;
    double stepped_v = 0.0;
    if (oscillator_step(dt, x, v, xi, eta, &stepped_x, &stepped_v) != 0) {
        return fail("stationary combination rejected");
    }
    linear_x = got[0][0] * x + got[1][0] * v + got[2][0] * xi + got[3][0] * eta + got[4][0];
    linear_v = got[0][1] * x + got[1][1] * v + got[2][1] * xi + got[3][1] * eta + got[4][1];
    if (!close_to(stepped_x, linear_x) || !close_to(stepped_v, linear_v)) {
        return fail("stationary step is not the probed linear map");
    }
    double sxx = 0.0;
    double svv = 0.0;
    double sxv = 0.0;
    double formula_sxx = 0.0;
    double formula_svv = 0.0;
    double formula_sxv = 0.0;
    if (lyapunov(got[0][0], got[1][0], got[0][1], got[1][1], got[2][0], got[3][0], got[2][1],
                 got[3][1], &sxx, &svv, &sxv) != 0 ||
        lyapunov(formula[0][0], formula[1][0], formula[0][1], formula[1][1], formula[2][0],
                 formula[3][0], formula[2][1], formula[3][1], &formula_sxx, &formula_svv,
                 &formula_sxv) != 0) {
        return fail("stationary Lyapunov solve failed");
    }
    if (!isfinite(sxx) || !isfinite(svv) || !isfinite(sxv) || !(sxx > 0.0) || !(svv > 0.0)) {
        return fail("stationary variance is not a positive finite number");
    }
    if (fabs(sxx - formula_sxx) > 1e-9 || fabs(svv - formula_svv) > 1e-9 ||
        fabs(sxv - formula_sxv) > 1e-9) {
        fprintf(stderr, "langevin: variance %.17g %.17g vs formula %.17g %.17g\n", sxx, svv,
                formula_sxx, formula_svv);
        return fail("stationary variance disagrees with the coefficient map");
    }
    if (fabs((sxx - 1.0) - 2.0852827398432083e-4) > 1e-9 ||
        fabs((svv - 1.0) - (-5.1725104417310597e-4)) > 1e-9) {
        fprintf(stderr, "langevin: variance bias x %.17g v %.17g\n", sxx - 1.0, svv - 1.0);
        return fail("stationary variance missed the discrete Lyapunov value");
    }
    return 0;
}

static int store_rejected_advance(double *store, size_t store_n, int n, double dt, double kT,
                                  double friction, double *mass, double *force, double *x,
                                  double *v, double *xi, double *eta, double *rnd,
                                  const char *msg) {
    double saved[40];
    if (store_n > 40) {
        return fail("overlap probe store is too small");
    }
    memcpy(saved, store, store_n * sizeof(double));
    const int rc = cpmdc_langevin_advance(n, dt, kT, friction, mass, force, x, v, xi, eta, rnd);
    if (rc != -1 || memcmp(store, saved, store_n * sizeof(double)) != 0) {
        fprintf(stderr, "langevin: %s rc %d store0 %.17g\n", msg, rc, store[0]);
        return fail(msg);
    }
    return 0;
}

static int reject_x_rnd(void) {
    double store[10] = {1.0, 0.0, 0.0, 0.5, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0};
    double *x = store;
    double *v = store + 3;
    double *mass = store + 6;
    double *force = store + 7;
    return store_rejected_advance(store, 10, 1, 0.5, 0.0, 0.0, mass, force, x, v, NULL, NULL, x,
                                  "positions overlapping velocity noise were accepted");
}

static int reject_v_rnd(void) {
    double store[10] = {0.5, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0};
    double *v = store;
    double *x = store + 3;
    double *mass = store + 6;
    double *force = store + 7;
    return store_rejected_advance(store, 10, 1, 0.5, 0.0, 0.0, mass, force, x, v, NULL, NULL, v,
                                  "velocities overlapping velocity noise were accepted");
}

static int reject_mass_x(void) {
    double store[12] = {2.0, 0.25, 0.25, 0.5, 0.0, 0.0, 3.0, 3.0, 3.0, 0.0, 0.0, 0.0};
    double *x = store;
    double *mass = store;
    double *v = store + 3;
    double *rnd = store + 6;
    double *force = store + 9;
    return store_rejected_advance(store, 12, 1, 0.5, 0.0, 0.0, mass, force, x, v, NULL, NULL, rnd,
                                  "masses overlapping positions were accepted");
}

static int reject_mass_v(void) {
    double store[12] = {2.0, 0.0, 0.0, 1.0, 0.0, 0.0, 3.0, 3.0, 3.0, 0.0, 0.0, 0.0};
    double *v = store;
    double *mass = store;
    double *x = store + 3;
    double *rnd = store + 6;
    double *force = store + 9;
    return store_rejected_advance(store, 12, 1, 0.5, 0.0, 0.0, mass, force, x, v, NULL, NULL, rnd,
                                  "masses overlapping velocities were accepted");
}

static int reject_mass_rnd(void) {
    double store[12] = {2.0, 4.0, 4.0, 1.0, 0.0, 0.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0};
    double *rnd = store;
    double *mass = store;
    double *x = store + 3;
    double *v = store + 6;
    double *force = store + 9;
    return store_rejected_advance(store, 12, 1, 0.5, 0.0, 0.0, mass, force, x, v, NULL, NULL, rnd,
                                  "masses overlapping velocity noise wrote a coordinate");
}

static int reject_xi_x(void) {
    int failed = 0;
    double store[16] = {0.2, 0.1, 0.1, 0.5, 0.0, 0.0, 8.0, 8.0, 8.0,
                        1.0, 0.0, 0.0, 0.0, 0.4, 0.1, 0.1};
    failed |= store_rejected_advance(store, 16, 1, 0.1, 1.0, 0.2, store + 9, store + 10, store,
                                     store + 3, store, store + 13, store + 6,
                                     "positions overlapping xi were accepted");
    double wide[40];
    for (int i = 0; i < 40; ++i) {
        wide[i] = 0.25;
    }
    wide[20] = 1.0;
    wide[21] = 1.0;
    failed |= store_rejected_advance(wide, 40, 2, 0.1, 1.0, 0.2, wide + 20, wide + 22, wide + 1,
                                     wide + 8, wide, wide + 28, wide + 14,
                                     "positions overlapping xi one double before were accepted");
    return failed == 0 ? 0 : 1;
}

static int reject_xi_v(void) {
    double store[16] = {0.2, 0.1, 0.1, 0.5, 0.0, 0.0, 8.0, 8.0, 8.0,
                        1.0, 0.0, 0.0, 0.0, 0.4, 0.1, 0.1};
    return store_rejected_advance(store, 16, 1, 0.1, 1.0, 0.2, store + 9, store + 10, store,
                                  store + 3, store + 3, store + 13, store + 6,
                                  "velocities overlapping xi were accepted");
}

static int reject_xi_rnd(void) {
    double store[16] = {0.2, 0.1, 0.1, 0.5, 0.0, 0.0, 8.0, 8.0, 8.0,
                        1.0, 0.0, 0.0, 0.0, 0.4, 0.1, 0.1};
    return store_rejected_advance(store, 16, 1, 0.1, 1.0, 0.2, store + 9, store + 10, store,
                                  store + 3, store + 6, store + 13, store + 6,
                                  "velocity noise overlapping xi was accepted");
}

static int reject_eta_x(void) {
    double store[16] = {0.2, 0.1, 0.1, 0.5, 0.0, 0.0, 8.0, 8.0, 8.0,
                        1.0, 0.0, 0.0, 0.0, 0.4, 0.1, 0.1};
    return store_rejected_advance(store, 16, 1, 0.1, 1.0, 0.2, store + 9, store + 10, store,
                                  store + 3, store + 13, store, store + 6,
                                  "positions overlapping eta were accepted");
}

static int reject_eta_v(void) {
    double store[16] = {0.2, 0.1, 0.1, 0.5, 0.0, 0.0, 8.0, 8.0, 8.0,
                        1.0, 0.0, 0.0, 0.0, 0.4, 0.1, 0.1};
    return store_rejected_advance(store, 16, 1, 0.1, 1.0, 0.2, store + 9, store + 10, store,
                                  store + 3, store + 13, store + 3, store + 6,
                                  "velocities overlapping eta were accepted");
}

static int reject_eta_rnd(void) {
    double store[16] = {0.2, 0.1, 0.1, 0.5, 0.0, 0.0, 8.0, 8.0, 8.0,
                        1.0, 0.0, 0.0, 0.0, 0.4, 0.1, 0.1};
    return store_rejected_advance(store, 16, 1, 0.1, 1.0, 0.2, store + 9, store + 10, store,
                                  store + 3, store + 13, store + 6, store + 6,
                                  "velocity noise overlapping eta was accepted");
}

static int reject_complete_mass_v(void) {
    double store[6] = {0.5, 0.0, 0.0, 0.0, 0.0, 0.0};
    double saved[6];
    memcpy(saved, store, sizeof store);
    double *v = store;
    double *mass = store;
    double *force = store + 3;
    const int rc = cpmdc_langevin_complete(1, 0.5, 0.0, mass, force, v, NULL);
    if (rc != -1 || memcmp(store, saved, sizeof store) != 0) {
        fprintf(stderr, "langevin: complete mass/v rc %d v0 %.17g\n", rc, v[0]);
        return fail("complete masses overlapping velocities were accepted");
    }
    return 0;
}

static int unread_nonfinite_accepted(void) {
    const double nan = NAN;
    const double inf = INFINITY;
    double mass = 1.0;
    double force[3] = {4.0, 0.0, 0.0};
    double x[3] = {0.0, 0.0, 0.0};
    double v[3] = {0.5, 0.0, 0.0};
    double xi[3] = {nan, nan, nan};
    double eta[3] = {nan, nan, nan};
    double rnd[3] = {7.0, 7.0, 7.0};
    if (cpmdc_langevin_advance(1, 0.5, 1.0, 0.0, &mass, force, x, v, xi, eta, rnd) != 0 ||
        v[0] != 1.5 || x[0] != 0.75 || rnd[0] != 0.0) {
        fprintf(stderr, "langevin: unread samples v %.17g x %.17g rnd %.17g\n", v[0], x[0],
                rnd[0]);
        return fail("friction zero advance with NaN samples is not velocity Verlet");
    }
    double v_nan[3] = {0.5, 0.0, 0.0};
    double noise_nan[3] = {nan, 0.0, 0.0};
    if (cpmdc_langevin_complete(1, 0.5, 0.0, &mass, force, v_nan, noise_nan) != 0 ||
        v_nan[0] != 1.5 || isfinite(noise_nan[0])) {
        fprintf(stderr, "langevin: unread NaN noise v %.17g\n", v_nan[0]);
        return fail("friction zero complete rejected a non-overlapping NaN noise buffer");
    }
    double v_inf[3] = {0.5, 0.0, 0.0};
    double noise_inf[3] = {inf, 0.0, 0.0};
    if (cpmdc_langevin_complete(1, 0.5, 0.0, &mass, force, v_inf, noise_inf) != 0 ||
        v_inf[0] != 1.5 || isfinite(noise_inf[0])) {
        fprintf(stderr, "langevin: unread Inf noise v %.17g\n", v_inf[0]);
        return fail("friction zero complete rejected a non-overlapping Inf noise buffer");
    }
    return 0;
}

static int new_overlap_rejected(void) {
    int failed = 0;
    failed |= reject_x_rnd();
    failed |= reject_v_rnd();
    failed |= reject_mass_x();
    failed |= reject_mass_v();
    failed |= reject_mass_rnd();
    failed |= reject_xi_x();
    failed |= reject_xi_v();
    failed |= reject_xi_rnd();
    failed |= reject_eta_x();
    failed |= reject_eta_v();
    failed |= reject_eta_rnd();
    failed |= reject_complete_mass_v();
    return failed == 0 ? 0 : 1;
}

static int unread_alias_and_cold_step(void) {
    double mass = 2.0;
    double force[3] = {4.0, 0.0, 0.0};
    double x[3] = {0.0, 0.0, 0.0};
    double v[3] = {1.0, 0.0, 0.0};
    double rnd[3] = {9.0, 9.0, 9.0};
    if (cpmdc_langevin_advance(1, 0.5, 1.0, 0.0, &mass, force, x, v, x, x, rnd) != 0) {
        return fail("friction zero advance rejected samples aliased to positions");
    }
    if (v[0] != 1.5 || x[0] != 0.75 || rnd[0] != 0.0 || v[1] != 0.0 || x[1] != 0.0) {
        return fail("aliased samples at zero friction are not velocity Verlet");
    }
    x[0] = 0.0;
    x[1] = 0.0;
    x[2] = 0.0;
    v[0] = 1.0;
    v[1] = 0.0;
    v[2] = 0.0;
    rnd[0] = 9.0;
    if (cpmdc_langevin_advance(1, 0.5, 0.0, 0.5, &mass, force, x, v, x, x, rnd) != 0) {
        return fail("zero kT advance rejected samples aliased to positions");
    }
    if (!close_to(v[0], 1.3515625) || !close_to(x[0], 0.67578125) || rnd[0] != 0.0 ||
        v[1] != 0.0 || x[1] != 0.0) {
        fprintf(stderr, "langevin: cold v %.17g x %.17g rnd %.17g\n", v[0], x[0], rnd[0]);
        return fail("zero kT with friction is not the deterministic step");
    }
    return 0;
}

int main(int argc, char **argv) {
    if (coefficients_reject() != 0 || coefficient_guards() != 0 || verlet_exact() != 0 ||
        unread_alias_and_cold_step() != 0 ||
        oracle_step() != 0 || advance_guards() != 0 || advance_dry_run() != 0 ||
        complete_guards() != 0 || complete_dry_run() != 0 || count_ceiling() != 0 ||
        overlap_rejected() != 0 || alias_rejected() != 0 || unread_nonfinite_accepted() != 0 ||
        new_overlap_rejected() != 0 ||
        stationary_variance() != 0 || decay() != 0) {
        return 1;
    }
    if (argc > 1 && library_has_no_symbol(argv[1]) != 0) {
        return 1;
    }
    return 0;
}
