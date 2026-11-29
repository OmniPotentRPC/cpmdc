#include "cpmdc_cg.h"

#include <limits.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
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

static int buffers_overlap(int n3, double *x, const double *force, double *direction,
                           double *force_prev, int *ready) {
    size_t vector_bytes = 0;
    if (span_bytes((size_t)n3, &vector_bytes) != 0) {
        return 1;
    }
    const void *parts[4] = {x, force, direction, force_prev};
    for (int i = 0; i < 4; ++i) {
        for (int j = i + 1; j < 4; ++j) {
            if (bytes_overlap(parts[i], vector_bytes, parts[j], vector_bytes) != 0) {
                return 1;
            }
        }
        if (bytes_overlap(ready, sizeof(int), parts[i], vector_bytes) != 0) {
            return 1;
        }
    }
    return 0;
}

/* beta = max(0, ((F - Fprev) dot F) / (Fprev dot Fprev)), which is
 * max(0, ((g - gprev) dot g) / (gprev dot gprev)) for g = -F. */
static int polak_ribiere(int n3, const double *force, const double *force_prev, double *beta) {
    double numer = 0.0;
    double denom = 0.0;
    for (int i = 0; i < n3; ++i) {
        const double diff = force[i] - force_prev[i];
        const double nterm = diff * force[i];
        const double dterm = force_prev[i] * force_prev[i];
        if (!isfinite(diff) || !isfinite(nterm) || !isfinite(dterm)) {
            return -1;
        }
        numer += nterm;
        denom += dterm;
    }
    if (!isfinite(numer) || !isfinite(denom)) {
        return -1;
    }
    if (denom == 0.0) {
        *beta = 0.0;
        return 0;
    }
    const double quot = numer / denom;
    if (!isfinite(quot)) {
        return -1;
    }
    *beta = quot > 0.0 ? quot : 0.0;
    return 0;
}

static int atom_lengths(int n, const double *step, double *longest) {
    double peak = 0.0;
    for (int atom = 0; atom < n; ++atom) {
        const double *part = step + (size_t)atom * 3u;
        double local = 0.0;
        for (int axis = 0; axis < 3; ++axis) {
            const double mag = fabs(part[axis]);
            if (mag > local) {
                local = mag;
            }
        }
        double norm = 0.0;
        if (local > 0.0) {
            double sum = 0.0;
            for (int axis = 0; axis < 3; ++axis) {
                const double scaled = part[axis] / local;
                sum += scaled * scaled;
            }
            const double root = sqrt(sum);
            norm = local * root;
            if (!isfinite(root) || !isfinite(norm)) {
                return -1;
            }
        }
        if (norm > peak) {
            peak = norm;
        }
    }
    *longest = peak;
    return 0;
}

int cpmdc_cg_step(int n, double *x, const double *force, double *direction, double *force_prev,
                  int *ready, double alpha, double max_step) {
    if (x == NULL || force == NULL || direction == NULL || force_prev == NULL || ready == NULL) {
        return -1;
    }
    if (!count_ok(n)) {
        return -1;
    }
    const int n3 = n * 3;
    if (buffers_overlap(n3, x, force, direction, force_prev, ready) != 0) {
        return -1;
    }
    if (*ready != 0 && *ready != 1) {
        return -1;
    }
    if (!(alpha > 0.0) || !isfinite(alpha) || !(max_step > 0.0) || !isfinite(max_step)) {
        return -1;
    }
    if (finite_span(force, (size_t)n3) != 0 || finite_span(x, (size_t)n3) != 0) {
        return -1;
    }
    if (*ready == 1 &&
        (finite_span(direction, (size_t)n3) != 0 || finite_span(force_prev, (size_t)n3) != 0)) {
        return -1;
    }
    if ((size_t)n3 > SIZE_MAX / 2u) {
        return -1;
    }
    double *block = malloc((size_t)n3 * 2u * sizeof(double));
    if (block == NULL) {
        return -1;
    }
    double *new_dir = block;
    double *moved = block + n3;
    int status = 0;
    double beta = 0.0;
    if (*ready == 0) {
        for (int i = 0; i < n3; ++i) {
            new_dir[i] = force[i];
        }
    } else if (polak_ribiere(n3, force, force_prev, &beta) != 0) {
        status = -1;
    } else {
        for (int i = 0; i < n3; ++i) {
            const double value = force[i] + beta * direction[i];
            if (!isfinite(value)) {
                status = -1;
                break;
            }
            new_dir[i] = value;
        }
    }
    if (status == 0) {
        for (int i = 0; i < n3; ++i) {
            const double value = new_dir[i] / alpha;
            if (!isfinite(value)) {
                status = -1;
                break;
            }
            moved[i] = value;
        }
    }
    double longest = 0.0;
    if (status == 0 && atom_lengths(n, moved, &longest) != 0) {
        status = -1;
    }
    if (status == 0 && longest >= max_step) {
        const double scale = max_step / longest;
        if (!isfinite(scale)) {
            status = -1;
        } else {
            for (int i = 0; i < n3; ++i) {
                const double scaled = moved[i] * scale;
                if (!isfinite(scaled)) {
                    status = -1;
                    break;
                }
                moved[i] = scaled;
            }
        }
    }
    if (status == 0) {
        for (int i = 0; i < n3; ++i) {
            if (!isfinite(x[i] + moved[i])) {
                status = -1;
                break;
            }
        }
    }
    if (status == 0) {
        memcpy(direction, new_dir, (size_t)n3 * sizeof(double));
        memcpy(force_prev, force, (size_t)n3 * sizeof(double));
        for (int i = 0; i < n3; ++i) {
            x[i] += moved[i];
        }
        *ready = 1;
    }
    free(block);
    return status;
}
