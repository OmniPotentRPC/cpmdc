#include "cpmdc_neb.h"

#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static int finite_span(const double *values, int n) {
    for (int i = 0; i < n; ++i) {
        if (!isfinite(values[i])) {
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

static int span_bytes(int count, size_t *bytes) {
    if ((size_t)count > SIZE_MAX / sizeof(double)) {
        return -1;
    }
    *bytes = (size_t)count * sizeof(double);
    return 0;
}

static int euclidean_norm(const double *values, int n, double *norm) {
    double max_abs = 0.0;
    for (int i = 0; i < n; ++i) {
        const double mag = fabs(values[i]);
        if (!isfinite(mag)) {
            return -1;
        }
        if (mag > max_abs) {
            max_abs = mag;
        }
    }
    if (max_abs == 0.0) {
        *norm = 0.0;
        return 0;
    }
    double sum = 0.0;
    for (int i = 0; i < n; ++i) {
        const double scaled = values[i] / max_abs;
        sum += scaled * scaled;
    }
    if (!isfinite(sum)) {
        return -1;
    }
    const double length = max_abs * sqrt(sum);
    if (!isfinite(length)) {
        return -1;
    }
    *norm = length;
    return 0;
}

static int build_tangent(int n, const double *r_prev, const double *r, const double *r_next,
                         double energy_prev, double energy, double energy_next, double *tangent,
                         double *length_prev, double *length_next) {
    size_t bytes = 0;
    if (span_bytes(n, &bytes) != 0) {
        return -1;
    }
    double *forward = malloc(bytes);
    double *backward = malloc(bytes);
    if (forward == NULL || backward == NULL) {
        free(forward);
        free(backward);
        return -1;
    }
    for (int i = 0; i < n; ++i) {
        backward[i] = r[i] - r_prev[i];
        forward[i] = r_next[i] - r[i];
        if (!isfinite(backward[i]) || !isfinite(forward[i])) {
            free(forward);
            free(backward);
            return -1;
        }
    }
    double back_len = 0.0;
    double fore_len = 0.0;
    if (euclidean_norm(backward, n, &back_len) != 0 || euclidean_norm(forward, n, &fore_len) != 0) {
        free(forward);
        free(backward);
        return -1;
    }
    if (energy_next > energy && energy > energy_prev) {
        memcpy(tangent, forward, bytes);
    } else if (energy_next < energy && energy < energy_prev) {
        memcpy(tangent, backward, bytes);
    } else {
        double rise = fabs(energy_next - energy);
        double fall = fabs(energy_prev - energy);
        const double weight_max = rise > fall ? rise : fall;
        const double weight_min = rise < fall ? rise : fall;
        if (!isfinite(weight_max) || !isfinite(weight_min)) {
            free(forward);
            free(backward);
            return -1;
        }
        if (energy_next > energy_prev) {
            for (int i = 0; i < n; ++i) {
                tangent[i] = forward[i] * weight_max + backward[i] * weight_min;
            }
        } else {
            for (int i = 0; i < n; ++i) {
                tangent[i] = forward[i] * weight_min + backward[i] * weight_max;
            }
        }
    }
    free(forward);
    free(backward);
    double norm = 0.0;
    if (euclidean_norm(tangent, n, &norm) != 0) {
        return -1;
    }
    if (norm > 0.0) {
        for (int i = 0; i < n; ++i) {
            tangent[i] /= norm;
            if (!isfinite(tangent[i])) {
                return -1;
            }
        }
    } else {
        for (int i = 0; i < n; ++i) {
            tangent[i] = 0.0;
        }
    }
    *length_prev = back_len;
    *length_next = fore_len;
    return 0;
}

int cpmdc_neb_tangent(int n, const double *r_prev, const double *r, const double *r_next,
                      double energy_prev, double energy, double energy_next, double *tangent) {
    if (n < 1 || r_prev == NULL || r == NULL || r_next == NULL || tangent == NULL) {
        return -1;
    }
    if (!isfinite(energy_prev) || !isfinite(energy) || !isfinite(energy_next)) {
        return -1;
    }
    size_t bytes = 0;
    if (span_bytes(n, &bytes) != 0) {
        return -1;
    }
    const size_t count = (size_t)n;
    if (ranges_overlap(tangent, count, r_prev, count) || ranges_overlap(tangent, count, r, count) ||
        ranges_overlap(tangent, count, r_next, count)) {
        return -1;
    }
    if (finite_span(r_prev, n) != 0 || finite_span(r, n) != 0 || finite_span(r_next, n) != 0) {
        return -1;
    }
    double *tmp = malloc(bytes);
    if (tmp == NULL) {
        return -1;
    }
    double length_prev = 0.0;
    double length_next = 0.0;
    if (build_tangent(n, r_prev, r, r_next, energy_prev, energy, energy_next, tmp, &length_prev,
                      &length_next) != 0) {
        free(tmp);
        return -1;
    }
    memcpy(tangent, tmp, bytes);
    free(tmp);
    return 0;
}

int cpmdc_neb_force(int n, const double *r_prev, const double *r, const double *r_next,
                    double energy_prev, double energy, double energy_next, const double *force,
                    double k_prev, double k_next, int climbing, double *neb_force,
                    double *tangent) {
    if (n < 1 || r_prev == NULL || r == NULL || r_next == NULL || force == NULL ||
        neb_force == NULL) {
        return -1;
    }
    if (climbing != 0 && climbing != 1) {
        return -1;
    }
    if (!isfinite(energy_prev) || !isfinite(energy) || !isfinite(energy_next)) {
        return -1;
    }
    if (climbing == 0 && (!isfinite(k_prev) || !isfinite(k_next) || k_prev < 0.0 || k_next < 0.0)) {
        return -1;
    }
    size_t bytes = 0;
    if (span_bytes(n, &bytes) != 0) {
        return -1;
    }
    const size_t count = (size_t)n;
    if (ranges_overlap(neb_force, count, r_prev, count) || ranges_overlap(neb_force, count, r, count) ||
        ranges_overlap(neb_force, count, r_next, count) ||
        ranges_overlap(neb_force, count, force, count)) {
        return -1;
    }
    if (tangent != NULL &&
        (tangent == neb_force || ranges_overlap(tangent, count, neb_force, count) ||
         ranges_overlap(tangent, count, r_prev, count) || ranges_overlap(tangent, count, r, count) ||
         ranges_overlap(tangent, count, r_next, count) ||
         ranges_overlap(tangent, count, force, count))) {
        return -1;
    }
    if (finite_span(r_prev, n) != 0 || finite_span(r, n) != 0 || finite_span(r_next, n) != 0 ||
        finite_span(force, n) != 0) {
        return -1;
    }
    double *unit = malloc(bytes);
    double *out = malloc(bytes);
    if (unit == NULL || out == NULL) {
        free(unit);
        free(out);
        return -1;
    }
    double length_prev = 0.0;
    double length_next = 0.0;
    if (build_tangent(n, r_prev, r, r_next, energy_prev, energy, energy_next, unit, &length_prev,
                      &length_next) != 0) {
        free(unit);
        free(out);
        return -1;
    }
    double dot = 0.0;
    for (int i = 0; i < n; ++i) {
        dot += force[i] * unit[i];
    }
    if (!isfinite(dot)) {
        free(unit);
        free(out);
        return -1;
    }
    double coeff = 0.0;
    if (climbing) {
        coeff = 2.0 * dot;
    } else {
        const double spring = length_next * k_next - length_prev * k_prev;
        if (!isfinite(spring)) {
            free(unit);
            free(out);
            return -1;
        }
        coeff = dot - spring;
    }
    if (!isfinite(coeff)) {
        free(unit);
        free(out);
        return -1;
    }
    for (int i = 0; i < n; ++i) {
        out[i] = force[i] - coeff * unit[i];
        if (!isfinite(out[i])) {
            free(unit);
            free(out);
            return -1;
        }
    }
    memcpy(neb_force, out, bytes);
    if (tangent != NULL) {
        memcpy(tangent, unit, bytes);
    }
    free(unit);
    free(out);
    return 0;
}
