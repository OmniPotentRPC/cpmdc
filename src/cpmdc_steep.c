#include "cpmdc_steep.h"

#include <limits.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <string.h>

static int count_ok(int n) {
    return n >= 1 && n <= INT_MAX / 3;
}

static int finite_span(const double *values, size_t count) {
    for (size_t i = 0; i < count; ++i) {
        if (!isfinite(values[i])) {
            return -1;
        }
    }
    return 0;
}

static int bytes_overlap(const void *left, size_t left_bytes, const void *right,
                         size_t right_bytes) {
    if (left == NULL || right == NULL || left_bytes == 0 || right_bytes == 0) {
        return 0;
    }
    const uintptr_t a = (uintptr_t)left;
    const uintptr_t b = (uintptr_t)right;
    if (left_bytes > UINTPTR_MAX - a || right_bytes > UINTPTR_MAX - b) {
        return 1;
    }
    return a < b + right_bytes && b < a + left_bytes;
}

static int span_bytes(size_t count, size_t *bytes) {
    if (count > SIZE_MAX / sizeof(double)) {
        return -1;
    }
    *bytes = count * sizeof(double);
    return 0;
}

static int positive_finite(double value) {
    return isfinite(value) && value > 0.0;
}

int cpmdc_steep_displace(int n, const double *x, const double *force, double max_step,
                         double *x_trial) {
    if (!count_ok(n) || x == NULL || force == NULL || x_trial == NULL ||
        !positive_finite(max_step)) {
        return -1;
    }
    const size_t n3 = (size_t)n * 3u;
    size_t vector_bytes = 0;
    if (span_bytes(n3, &vector_bytes) != 0) {
        return -1;
    }
    if (bytes_overlap(x, vector_bytes, force, vector_bytes) != 0 ||
        bytes_overlap(x, vector_bytes, x_trial, vector_bytes) != 0 ||
        bytes_overlap(force, vector_bytes, x_trial, vector_bytes) != 0) {
        return -1;
    }
    if (finite_span(x, n3) != 0 || finite_span(force, n3) != 0) {
        return -1;
    }

    double fmax2 = 0.0;
    for (int atom = 0; atom < n; ++atom) {
        double sum = 0.0;
        for (int axis = 0; axis < 3; ++axis) {
            const double component = force[(size_t)atom * 3u + (size_t)axis];
            const double square = component * component;
            if (!isfinite(square)) {
                return -1;
            }
            sum += square;
        }
        if (!isfinite(sum)) {
            return -1;
        }
        if (sum > fmax2) {
            fmax2 = sum;
        }
    }
    if (!(fmax2 > 0.0) || !isfinite(fmax2)) {
        return -1;
    }
    const double fmax = sqrt(fmax2);
    const double scale = max_step / fmax;
    if (!isfinite(fmax) || !positive_finite(scale)) {
        return -1;
    }

    for (size_t i = 0; i < n3; ++i) {
        const double trial = x[i] + scale * force[i];
        if (!isfinite(trial)) {
            return -1;
        }
    }
    for (size_t i = 0; i < n3; ++i) {
        x_trial[i] = x[i] + scale * force[i];
    }
    return 0;
}

int cpmdc_steep_resize(double *max_step, double energy, double energy_trial, double grow,
                       double shrink, int *accepted) {
    if (max_step == NULL || accepted == NULL) {
        return -1;
    }
    if (bytes_overlap(max_step, sizeof(double), accepted, sizeof(int)) != 0) {
        return -1;
    }
    if (!positive_finite(*max_step) || !isfinite(energy) || !isfinite(energy_trial) ||
        !positive_finite(grow) || !positive_finite(shrink)) {
        return -1;
    }
    const double factor = energy_trial < energy ? grow : shrink;
    const double resized = *max_step * factor;
    if (!positive_finite(resized)) {
        return -1;
    }
    *max_step = resized;
    *accepted = energy_trial < energy ? 1 : 0;
    return 0;
}
