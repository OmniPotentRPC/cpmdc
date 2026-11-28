#include "cpmdc_langevin.h"

#include <limits.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>

static int coeff_eval(double dt, double kT, double friction, double mass, double out[5]) {
    /* A finite dt whose square overflows is a non-finite result even when
       friction is zero, because dt*dt*friction is not finite. The check
       below returns -1 and leaves the outputs unwritten. */
    const double dt2 = dt * dt;
    const double c1 = dt / 2.0 - dt2 * friction / 8.0;
    const double c2 = dt * friction / 2.0 - dt2 * friction * friction / 8.0;
    double c3 = 0.0;
    double c4 = 0.0;
    double c5 = 0.0;
    if (friction != 0.0 && kT != 0.0) {
        const double sigma = sqrt(2.0 * kT * friction / mass);
        const double sdt = sqrt(dt);
        const double dt15 = dt * sdt;
        c3 = sdt * sigma / 2.0 - dt15 * friction * sigma / 8.0;
        c5 = dt15 * sigma / (2.0 * sqrt(3.0));
        c4 = friction / 2.0 * c5;
    }
    if (!isfinite(c1) || !isfinite(c2) || !isfinite(c3) || !isfinite(c4) ||
        !isfinite(c5)) {
        return -1;
    }
    out[0] = c1;
    out[1] = c2;
    out[2] = c3;
    out[3] = c4;
    out[4] = c5;
    return 0;
}

static int coefficients(double dt, double kT, double friction, double mass, double out[5]) {
    if (!isfinite(dt) || !isfinite(kT) || !isfinite(friction) || !isfinite(mass)) {
        return -1;
    }
    if (dt < 0.0 || kT < 0.0 || friction < 0.0 || !(mass > 0.0)) {
        return -1;
    }
    return coeff_eval(dt, kT, friction, mass, out);
}

int cpmdc_langevin_coefficients(double dt, double kT, double friction, double mass,
                                double *c1, double *c2, double *c3, double *c4,
                                double *c5) {
    if (c1 == NULL || c2 == NULL || c3 == NULL || c4 == NULL || c5 == NULL) {
        return -1;
    }
    double out[5];
    if (coefficients(dt, kT, friction, mass, out) != 0) {
        return -1;
    }
    *c1 = out[0];
    *c2 = out[1];
    *c3 = out[2];
    *c4 = out[3];
    *c5 = out[4];
    return 0;
}

static int finite_span(const double *values, size_t count) {
    for (size_t i = 0; i < count; ++i) {
        if (!isfinite(values[i])) {
            return -1;
        }
    }
    return 0;
}

static int masses_ok(const double *mass, int n) {
    for (int atom = 0; atom < n; ++atom) {
        if (!isfinite(mass[atom]) || !(mass[atom] > 0.0)) {
            return -1;
        }
    }
    return 0;
}

static int scalars_ok(double dt, double friction) {
    return dt >= 0.0 && friction >= 0.0;
}

static int count_ok(int n) {
    return n >= 1 && n <= INT_MAX / 3;
}

static int ranges_overlap(const void *left, size_t left_count, const void *right,
                          size_t right_count) {
    if (left == NULL || right == NULL || left_count == 0 || right_count == 0) {
        return 0;
    }
    const uintptr_t a = (uintptr_t)left;
    const uintptr_t b = (uintptr_t)right;
    if (left_count > (UINTPTR_MAX - a) / sizeof(double) ||
        right_count > (UINTPTR_MAX - b) / sizeof(double)) {
        return 1;
    }
    const uintptr_t a_end = a + left_count * sizeof(double);
    const uintptr_t b_end = b + right_count * sizeof(double);
    return a < b_end && b < a_end;
}

static int advance_one(double c1, double c2, double c3, double c4, double c5,
                       double dt, double mass, double force, double v, double x,
                       double xi, double eta, int use_noise, double *v_out,
                       double *x_out, double *rv_out) {
    double rv = 0.0;
    double rp = 0.0;
    if (use_noise) {
        rv = c3 * xi - c4 * eta;
        rp = c5 * eta;
    }
    const double v_new = v + c1 * force / mass - c2 * v + rv;
    const double x_new = x + dt * v_new + rp;
    /* Scans in the caller reject a non-finite input. This check rejects a
       non-finite result of finite inputs, and it does not write. */
    const int inputs_finite = isfinite(force) && isfinite(v) && isfinite(x) &&
                              isfinite(mass) &&
                              (!use_noise || (isfinite(xi) && isfinite(eta)));
    if (inputs_finite && (!isfinite(rv) || !isfinite(rp) || !isfinite(v_new) ||
                          !isfinite(x_new))) {
        return -1;
    }
    if (v_out != NULL) {
        *v_out = v_new;
    }
    if (x_out != NULL) {
        *x_out = x_new;
    }
    if (rv_out != NULL) {
        *rv_out = rv;
    }
    return 0;
}

static int advance_span(int n, double dt, double kT, double friction,
                        const double *mass, const double *force, const double *x,
                        const double *v, const double *xi, const double *eta,
                        int use_noise, int write, double *x_out, double *v_out,
                        double *rv_out) {
    for (int atom = 0; atom < n; ++atom) {
        double coeff[5];
        if (coeff_eval(dt, use_noise ? kT : 0.0, friction, mass[atom], coeff) != 0) {
            return -1;
        }
        for (int axis = 0; axis < 3; ++axis) {
            const size_t j = (size_t)atom * 3u + (size_t)axis;
            const double xi_j = use_noise ? xi[j] : 0.0;
            const double eta_j = use_noise ? eta[j] : 0.0;
            if (advance_one(coeff[0], coeff[1], coeff[2], coeff[3], coeff[4], dt,
                            mass[atom], force[j], v[j], x[j], xi_j, eta_j, use_noise,
                            write ? &v_out[j] : NULL, write ? &x_out[j] : NULL,
                            write ? &rv_out[j] : NULL) != 0) {
                return -1;
            }
        }
    }
    return 0;
}

int cpmdc_langevin_advance(int n, double dt, double kT, double friction,
                           const double *mass, const double *force, double *x,
                           double *v, const double *xi, const double *eta,
                           double *rnd_vel) {
    if (!count_ok(n) || !scalars_ok(dt, friction) || !isfinite(kT) || kT < 0.0) {
        return -1;
    }
    if (mass == NULL || force == NULL || x == NULL || v == NULL || rnd_vel == NULL) {
        return -1;
    }
    const int use_noise = friction != 0.0 && kT != 0.0;
    if (use_noise && (xi == NULL || eta == NULL)) {
        return -1;
    }
    const size_t n3 = (size_t)n * 3u;
    if (masses_ok(mass, n) != 0 || finite_span(force, n3) != 0 ||
        finite_span(x, n3) != 0 || finite_span(v, n3) != 0) {
        return -1;
    }
    if (use_noise && (finite_span(xi, n3) != 0 || finite_span(eta, n3) != 0)) {
        return -1;
    }
    /* Written buffers are x, v, and rnd_vel. Reject an overlap with any
       other buffer before either pass writes. xi and eta are buffers only
       when the call reads them; a friction of zero may pass a pointer that
       is not a 3n span. */
    if (ranges_overlap(x, n3, v, n3) || ranges_overlap(x, n3, rnd_vel, n3) ||
        ranges_overlap(v, n3, rnd_vel, n3) || ranges_overlap(force, n3, x, n3) ||
        ranges_overlap(force, n3, v, n3) || ranges_overlap(force, n3, rnd_vel, n3) ||
        ranges_overlap(mass, (size_t)n, x, n3) || ranges_overlap(mass, (size_t)n, v, n3) ||
        ranges_overlap(mass, (size_t)n, rnd_vel, n3)) {
        return -1;
    }
    if (use_noise && (ranges_overlap(xi, n3, x, n3) || ranges_overlap(xi, n3, v, n3) ||
                      ranges_overlap(xi, n3, rnd_vel, n3) || ranges_overlap(eta, n3, x, n3) ||
                      ranges_overlap(eta, n3, v, n3) || ranges_overlap(eta, n3, rnd_vel, n3))) {
        return -1;
    }
    if (advance_span(n, dt, kT, friction, mass, force, x, v, xi, eta, use_noise, 0,
                     x, v, rnd_vel) != 0) {
        return -1;
    }
    return advance_span(n, dt, kT, friction, mass, force, x, v, xi, eta, use_noise, 1,
                        x, v, rnd_vel);
}

static int complete_span(int n, double dt, double friction, const double *mass,
                         const double *force, const double *v, const double *rnd_vel,
                         int use_noise, int write, double *v_out) {
    for (int atom = 0; atom < n; ++atom) {
        double coeff[5];
        if (coeff_eval(dt, 0.0, friction, mass[atom], coeff) != 0) {
            return -1;
        }
        for (int axis = 0; axis < 3; ++axis) {
            const size_t j = (size_t)atom * 3u + (size_t)axis;
            const double rv = use_noise ? rnd_vel[j] : 0.0;
            const double v_new =
                v[j] + coeff[0] * force[j] / mass[atom] - coeff[1] * v[j] + rv;
            const int inputs_finite = isfinite(mass[atom]) && isfinite(force[j]) &&
                                      isfinite(v[j]) && isfinite(rv);
            if (inputs_finite && !isfinite(v_new)) {
                return -1;
            }
            if (write) {
                v_out[j] = v_new;
            }
        }
    }
    return 0;
}

int cpmdc_langevin_complete(int n, double dt, double friction, const double *mass,
                            const double *force, double *v, const double *rnd_vel) {
    if (!count_ok(n) || !scalars_ok(dt, friction)) {
        return -1;
    }
    if (mass == NULL || force == NULL || v == NULL) {
        return -1;
    }
    const int use_noise = friction != 0.0;
    if (use_noise && rnd_vel == NULL) {
        return -1;
    }
    const size_t n3 = (size_t)n * 3u;
    if (masses_ok(mass, n) != 0 || finite_span(force, n3) != 0 || finite_span(v, n3) != 0) {
        return -1;
    }
    if (use_noise && finite_span(rnd_vel, n3) != 0) {
        return -1;
    }
    if (ranges_overlap(force, n3, v, n3) || ranges_overlap(force, n3, rnd_vel, n3) ||
        ranges_overlap(v, n3, rnd_vel, n3) || ranges_overlap(mass, (size_t)n, v, n3)) {
        return -1;
    }
    if (complete_span(n, dt, friction, mass, force, v, rnd_vel, use_noise, 0, v) != 0) {
        return -1;
    }
    return complete_span(n, dt, friction, mass, force, v, rnd_vel, use_noise, 1, v);
}
