#include "cpmdc_baoab.h"

#include <limits.h>
#include <math.h>
#include <rgsafemath.h>
#include <stddef.h>
#include <stdint.h>

static int count_ok(int n) {
    return n >= 1 && n <= INT_MAX / 3;
}

static int scalars_ok(double dt, double kT, double friction) {
    return isfinite(dt) && isfinite(kT) && isfinite(friction) && dt >= 0.0 && kT >= 0.0 &&
           friction >= 0.0;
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

static int coeff_eval(double dt, double kT, double friction, double mass, double *decay,
                      double *noise) {
    const double decay_value = rgsafemath_exp_certified(-friction * dt);
    double noise_value = 0.0;
    if (friction != 0.0 && kT != 0.0) {
        const double var = -rgsafemath_expm1_certified(-2.0 * friction * dt);
        if (!isfinite(var) || var < 0.0) {
            return -1;
        }
        /* kT/mass overflows while the scale is still finite when the
           mass is tiny. Keep that product when it is finite so ordinary
           inputs keep their bits, and scale the square roots otherwise. */
        const double ratio = kT / mass;
        const double product = isfinite(ratio) ? ratio * var : INFINITY;
        if (isfinite(product)) {
            noise_value = sqrt(product);
        } else {
            noise_value = sqrt(kT) * sqrt(var) / sqrt(mass);
        }
    }
    if (!isfinite(decay_value) || !isfinite(noise_value)) {
        return -1;
    }
    *decay = decay_value;
    *noise = noise_value;
    return 0;
}

int cpmdc_baoab_coefficients(double dt, double kT, double friction, double mass, double *decay,
                             double *noise) {
    if (decay == NULL || noise == NULL || decay == noise) {
        return -1;
    }
    if (!scalars_ok(dt, kT, friction) || !isfinite(mass) || !(mass > 0.0)) {
        return -1;
    }
    double decay_value = 0.0;
    double noise_value = 0.0;
    if (coeff_eval(dt, kT, friction, mass, &decay_value, &noise_value) != 0) {
        return -1;
    }
    *decay = decay_value;
    *noise = noise_value;
    return 0;
}

static int advance_span(int n, double dt, double kT, double friction, const double *mass,
                        const double *force, const double *x, const double *v,
                        const double *normal, int use_noise, int write, double *x_out,
                        double *v_out) {
    for (int atom = 0; atom < n; ++atom) {
        double decay = 0.0;
        double noise = 0.0;
        if (coeff_eval(dt, use_noise ? kT : 0.0, friction, mass[atom], &decay, &noise) != 0) {
            return -1;
        }
        for (int axis = 0; axis < 3; ++axis) {
            const size_t j = (size_t)atom * 3u + (size_t)axis;
            const double v_kick = v[j] + 0.5 * dt * force[j] / mass[atom];
            const double x_half = x[j] + 0.5 * dt * v_kick;
            double v_ou = v_kick;
            if (use_noise) {
                v_ou = decay * v_kick + noise * normal[j];
            } else if (friction != 0.0) {
                v_ou = decay * v_kick;
            }
            const double x_new = x_half + 0.5 * dt * v_ou;
            if (!isfinite(v_kick) || !isfinite(x_half) || !isfinite(v_ou) || !isfinite(x_new)) {
                return -1;
            }
            if (write) {
                v_out[j] = v_ou;
                x_out[j] = x_new;
            }
        }
    }
    return 0;
}

int cpmdc_baoab_advance(int n, double dt, double kT, double friction, const double *mass,
                        const double *force, double *x, double *v, const double *normal) {
    if (!count_ok(n) || !scalars_ok(dt, kT, friction)) {
        return -1;
    }
    if (mass == NULL || force == NULL || x == NULL || v == NULL) {
        return -1;
    }
    const int use_noise = friction != 0.0 && kT != 0.0;
    if (use_noise && normal == NULL) {
        return -1;
    }
    const size_t n3 = (size_t)n * 3u;
    if (masses_ok(mass, n) != 0 || finite_span(force, n3) != 0 || finite_span(x, n3) != 0 ||
        finite_span(v, n3) != 0) {
        return -1;
    }
    if (use_noise && finite_span(normal, n3) != 0) {
        return -1;
    }
    if (ranges_overlap(x, n3, v, n3) || ranges_overlap(force, n3, x, n3) ||
        ranges_overlap(force, n3, v, n3) || ranges_overlap(mass, (size_t)n, x, n3) ||
        ranges_overlap(mass, (size_t)n, v, n3)) {
        return -1;
    }
    if (use_noise &&
        (ranges_overlap(normal, n3, x, n3) || ranges_overlap(normal, n3, v, n3))) {
        return -1;
    }
    if (advance_span(n, dt, kT, friction, mass, force, x, v, normal, use_noise, 0, x, v) !=
        0) {
        return -1;
    }
    return advance_span(n, dt, kT, friction, mass, force, x, v, normal, use_noise, 1, x, v);
}

static int complete_span(int n, double dt, const double *mass, const double *force,
                         const double *v, int write, double *v_out) {
    for (int atom = 0; atom < n; ++atom) {
        for (int axis = 0; axis < 3; ++axis) {
            const size_t j = (size_t)atom * 3u + (size_t)axis;
            const double v_new = v[j] + 0.5 * dt * force[j] / mass[atom];
            if (!isfinite(v_new)) {
                return -1;
            }
            if (write) {
                v_out[j] = v_new;
            }
        }
    }
    return 0;
}

int cpmdc_baoab_complete(int n, double dt, const double *mass, const double *force, double *v) {
    if (!count_ok(n) || !isfinite(dt) || dt < 0.0) {
        return -1;
    }
    if (mass == NULL || force == NULL || v == NULL) {
        return -1;
    }
    const size_t n3 = (size_t)n * 3u;
    if (masses_ok(mass, n) != 0 || finite_span(force, n3) != 0 || finite_span(v, n3) != 0) {
        return -1;
    }
    if (ranges_overlap(force, n3, v, n3) || ranges_overlap(mass, (size_t)n, v, n3)) {
        return -1;
    }
    if (complete_span(n, dt, mass, force, v, 0, v) != 0) {
        return -1;
    }
    return complete_span(n, dt, mass, force, v, 1, v);
}
