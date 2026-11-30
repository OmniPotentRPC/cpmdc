#ifndef CPMDC_SPAN_H
#define CPMDC_SPAN_H

#include <limits.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>

/* 0, and -1 when left * right does not fit in size_t. */
static inline int size_mul(size_t left, size_t right, size_t *out) {
    if (left != 0 && right > SIZE_MAX / left) {
        return -1;
    }
    *out = left * right;
    return 0;
}

static inline int count_ok(int n) {
    return n >= 1 && n <= INT_MAX / 3;
}

static inline int finite_span(const double *values, size_t count) {
    for (size_t i = 0; i < count; ++i) {
        if (!isfinite(values[i])) {
            return -1;
        }
    }
    return 0;
}

static inline int bytes_overlap(const void *left, size_t left_bytes, const void *right,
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

static inline int span_bytes(size_t count, size_t *bytes) {
    return size_mul(count, sizeof(double), bytes);
}

#endif
