#include "cpmdc_bfgs.h"

#include <limits.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* 1e-7 is the largest absolute component of the move in ASE
 * BFGSMethod.update, not a Euclidean length. */
static const double same_configuration = 1e-7;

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

static size_t at(int n3, int row, int col) {
    return (size_t)row * (size_t)n3 + (size_t)col;
}

static int buffers_overlap(int n3, double *x, const double *force, double *hessian,
                           double *x_prev, double *force_prev, int *ready) {
    size_t vector_bytes = 0;
    if ((size_t)n3 > SIZE_MAX / (size_t)n3) {
        return 1;
    }
    size_t matrix_count = (size_t)n3 * (size_t)n3;
    size_t matrix_bytes = 0;
    if (span_bytes((size_t)n3, &vector_bytes) != 0 || span_bytes(matrix_count, &matrix_bytes) != 0) {
        return 1;
    }
    const void *parts[5] = {x, force, hessian, x_prev, force_prev};
    const size_t sizes[5] = {vector_bytes, vector_bytes, matrix_bytes, vector_bytes, vector_bytes};
    for (int i = 0; i < 5; ++i) {
        for (int j = i + 1; j < 5; ++j) {
            if (bytes_overlap(parts[i], sizes[i], parts[j], sizes[j]) != 0) {
                return 1;
            }
        }
        if (bytes_overlap(ready, sizeof(int), parts[i], sizes[i]) != 0) {
            return 1;
        }
    }
    return 0;
}

static int dot(int n, const double *left, const double *right, double *out) {
    double sum = 0.0;
    for (int i = 0; i < n; ++i) {
        const double term = left[i] * right[i];
        if (!isfinite(term)) {
            return -1;
        }
        sum += term;
    }
    if (!isfinite(sum)) {
        return -1;
    }
    *out = sum;
    return 0;
}

static int matvec(int n, const double *matrix, const double *vector, double *out) {
    for (int row = 0; row < n; ++row) {
        double sum = 0.0;
        for (int col = 0; col < n; ++col) {
            const double term = matrix[at(n, row, col)] * vector[col];
            if (!isfinite(term)) {
                return -1;
            }
            sum += term;
        }
        if (!isfinite(sum)) {
            return -1;
        }
        out[row] = sum;
    }
    return 0;
}

static int average_triangles(int n, const double *input, double *matrix) {
    for (int row = 0; row < n; ++row) {
        for (int col = 0; col < n; ++col) {
            const double left = input[at(n, row, col)];
            const double right = input[at(n, col, row)];
            const double value = left == right ? left : 0.5 * (left + right);
            if (!isfinite(value)) {
                return -1;
            }
            matrix[at(n, row, col)] = value;
        }
    }
    return 0;
}

static int rank_two(int n, double *matrix, const double *s, const double *y, const double *dg) {
    double a = 0.0;
    double b = 0.0;
    if (dot(n, s, y, &a) != 0 || dot(n, s, dg, &b) != 0) {
        return -1;
    }
    if (!(a != 0.0) || !(b != 0.0)) {
        return -1;
    }
    for (int row = 0; row < n; ++row) {
        for (int col = 0; col < n; ++col) {
            const double add = y[row] * y[col] / a;
            const double sub = dg[row] * dg[col] / b;
            const double value = matrix[at(n, row, col)] + add - sub;
            if (!isfinite(add) || !isfinite(sub) || !isfinite(value)) {
                return -1;
            }
            matrix[at(n, row, col)] = value;
        }
    }
    return 0;
}

static void rotate_pair(int n, double *matrix, double *vectors, int p, int q, double c,
                        double s) {
    for (int i = 0; i < n; ++i) {
        if (i == p || i == q) {
            continue;
        }
        const double mip = matrix[at(n, i, p)];
        const double miq = matrix[at(n, i, q)];
        const double nip = c * mip - s * miq;
        const double niq = s * mip + c * miq;
        matrix[at(n, i, p)] = nip;
        matrix[at(n, p, i)] = nip;
        matrix[at(n, i, q)] = niq;
        matrix[at(n, q, i)] = niq;
    }
    for (int i = 0; i < n; ++i) {
        const double vip = vectors[at(n, i, p)];
        const double viq = vectors[at(n, i, q)];
        vectors[at(n, i, p)] = c * vip - s * viq;
        vectors[at(n, i, q)] = s * vip + c * viq;
    }
}

static int jacobi(int n, double *matrix, double *vectors, double *omega) {
    double scale = 0.0;
    for (int row = 0; row < n; ++row) {
        for (int col = 0; col < n; ++col) {
            const double value = matrix[at(n, row, col)];
            if (!isfinite(value)) {
                return -1;
            }
            vectors[at(n, row, col)] = row == col ? 1.0 : 0.0;
            const double mag = fabs(value);
            if (mag > scale) {
                scale = mag;
            }
        }
    }
    /* An all-zero matrix has a zero eigenvalue. A positive scale makes the
     * off-diagonal tolerance relative to the max-abs norm. */
    if (!(scale > 0.0) || !isfinite(scale)) {
        return -1;
    }
    const double tol = scale * 1e-15;
    for (int sweep = 0; sweep < 80; ++sweep) {
        double off = 0.0;
        for (int p = 0; p < n; ++p) {
            for (int q = p + 1; q < n; ++q) {
                const double mag = fabs(matrix[at(n, p, q)]);
                if (mag > off) {
                    off = mag;
                }
            }
        }
        if (off <= tol) {
            for (int i = 0; i < n; ++i) {
                omega[i] = matrix[at(n, i, i)];
                if (!isfinite(omega[i])) {
                    return -1;
                }
            }
            return 0;
        }
        for (int p = 0; p < n; ++p) {
            for (int q = p + 1; q < n; ++q) {
                const double apq = matrix[at(n, p, q)];
                if (apq == 0.0) {
                    continue;
                }
                const double app = matrix[at(n, p, p)];
                const double aqq = matrix[at(n, q, q)];
                const double diag = fabs(app) > fabs(aqq) ? fabs(app) : fabs(aqq);
                if (fabs(apq) <= diag * 1e-16) {
                    matrix[at(n, p, q)] = 0.0;
                    matrix[at(n, q, p)] = 0.0;
                    continue;
                }
                const double tau = (aqq - app) / (2.0 * apq);
                if (!isfinite(tau)) {
                    return -1;
                }
                const double root = hypot(1.0, tau);
                const double t = tau >= 0.0 ? 1.0 / (tau + root) : -1.0 / (-tau + root);
                const double c = 1.0 / hypot(1.0, t);
                const double sine = t * c;
                if (!isfinite(t) || !isfinite(c) || !isfinite(sine)) {
                    return -1;
                }
                matrix[at(n, p, p)] = app - t * apq;
                matrix[at(n, q, q)] = aqq + t * apq;
                matrix[at(n, p, q)] = 0.0;
                matrix[at(n, q, p)] = 0.0;
                if (!isfinite(matrix[at(n, p, p)]) || !isfinite(matrix[at(n, q, q)])) {
                    return -1;
                }
                rotate_pair(n, matrix, vectors, p, q, c, sine);
            }
        }
    }
    return -1;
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

static int solve_step(int n3, const double *hessian, const double *force, double *work,
                      double *vectors, double *omega, double *step) {
    if ((size_t)n3 > SIZE_MAX / (size_t)n3) {
        return -1;
    }
    const size_t copied = (size_t)n3 * (size_t)n3;
    if (copied > SIZE_MAX / sizeof(double)) {
        return -1;
    }
    memcpy(work, hessian, copied * sizeof(double));
    if (jacobi(n3, work, vectors, omega) != 0) {
        return -1;
    }
    for (int col = 0; col < n3; ++col) {
        if (!(fabs(omega[col]) > 0.0)) {
            return -1;
        }
        double dot_g = 0.0;
        for (int row = 0; row < n3; ++row) {
            dot_g += vectors[at(n3, row, col)] * (-force[row]);
        }
        if (!isfinite(dot_g)) {
            return -1;
        }
        omega[col] = dot_g / fabs(omega[col]);
        if (!isfinite(omega[col])) {
            return -1;
        }
    }
    for (int row = 0; row < n3; ++row) {
        double sum = 0.0;
        for (int col = 0; col < n3; ++col) {
            sum -= vectors[at(n3, row, col)] * omega[col];
        }
        if (!isfinite(sum)) {
            return -1;
        }
        step[row] = sum;
    }
    return 0;
}

int cpmdc_bfgs_step(int n, double *x, const double *force, double *hessian, double *x_prev,
                    double *force_prev, int *ready, double alpha, double max_step) {
    if (x == NULL || force == NULL || hessian == NULL || x_prev == NULL || force_prev == NULL ||
        ready == NULL) {
        return -1;
    }
    if (!count_ok(n)) {
        return -1;
    }
    const int n3 = n * 3;
    if ((size_t)n3 > SIZE_MAX / (size_t)n3) {
        return -1;
    }
    if (buffers_overlap(n3, x, force, hessian, x_prev, force_prev, ready) != 0) {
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
    if (*ready == 1 && (finite_span(x_prev, (size_t)n3) != 0 || finite_span(force_prev, (size_t)n3) != 0 ||
                        finite_span(hessian, (size_t)n3 * (size_t)n3) != 0)) {
        return -1;
    }
    const size_t nn = (size_t)n3 * (size_t)n3;
    if (nn > SIZE_MAX / 3u || (size_t)n3 > (SIZE_MAX - nn * 3u) / 5u) {
        return -1;
    }
    const size_t words = nn * 3u + (size_t)n3 * 5u;
    if (words > SIZE_MAX / sizeof(double) || nn > SIZE_MAX / sizeof(double) ||
        (size_t)n3 > SIZE_MAX / sizeof(double)) {
        return -1;
    }
    double *block = malloc(words * sizeof(double));
    if (block == NULL) {
        return -1;
    }
    double *matrix = block;
    double *jacobi_matrix = matrix + nn;
    double *vectors = jacobi_matrix + nn;
    double *coeff = vectors + nn;
    double *displacement = coeff + (size_t)n3;
    double *gradient_change = displacement + (size_t)n3;
    double *hessian_step = gradient_change + (size_t)n3;
    double *moved = hessian_step + (size_t)n3;
    int status = -1;
    if (*ready == 0) {
        for (int row = 0; row < n3; ++row) {
            for (int col = 0; col < n3; ++col) {
                matrix[at(n3, row, col)] = row == col ? alpha : 0.0;
            }
        }
        status = 0;
    } else if (average_triangles(n3, hessian, matrix) == 0) {
        double peak = 0.0;
        status = 0;
        for (int i = 0; i < n3; ++i) {
            displacement[i] = x[i] - x_prev[i];
            if (!isfinite(displacement[i])) {
                status = -1;
                break;
            }
            const double mag = fabs(displacement[i]);
            if (mag > peak) {
                peak = mag;
            }
        }
        if (status == 0 && peak >= same_configuration) {
            for (int i = 0; i < n3; ++i) {
                gradient_change[i] = force_prev[i] - force[i];
            }
            if (matvec(n3, matrix, displacement, hessian_step) != 0 ||
                rank_two(n3, matrix, displacement, gradient_change, hessian_step) != 0) {
                status = -1;
            }
        }
    }
    if (status == 0 && solve_step(n3, matrix, force, jacobi_matrix, vectors, coeff, moved) != 0) {
        status = -1;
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
                if (!isfinite(scaled) || !isfinite(x[i] + scaled)) {
                    status = -1;
                    break;
                }
                moved[i] = scaled;
            }
        }
    } else if (status == 0) {
        for (int i = 0; i < n3; ++i) {
            if (!isfinite(x[i] + moved[i])) {
                status = -1;
                break;
            }
        }
    }
    if (status == 0) {
        memcpy(hessian, matrix, nn * sizeof(double));
        memcpy(x_prev, x, (size_t)n3 * sizeof(double));
        memcpy(force_prev, force, (size_t)n3 * sizeof(double));
        for (int i = 0; i < n3; ++i) {
            x[i] += moved[i];
        }
        *ready = 1;
    }
    free(block);
    return status;
}
