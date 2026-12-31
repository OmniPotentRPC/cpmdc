#include "cpmdc_lbfgs.h"

#include <float.h>
#include <limits.h>
#include <math.h>
#include <rgsafemath.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static int finite_span(const double *values, int count) {
    for (int i = 0; i < count; ++i) {
        if (!isfinite(values[i])) {
            return -1;
        }
    }
    return 0;
}

static int count_ok(int n) {
    return n >= 1 && n <= INT_MAX / 3;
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

static int span_bytes(int count, size_t *bytes) {
    if (count < 0 || (size_t)count > SIZE_MAX / sizeof(double)) {
        return -1;
    }
    *bytes = (size_t)count * sizeof(double);
    return 0;
}

static int dot_product(int count, const double *left, const double *right, double *out) {
    for (int i = 0; i < count; ++i) {
        const double term = left[i] * right[i];
        if (!isfinite(term)) {
            return -1;
        }
    }
    const double sum = rgsafemath_dot2(left, right, (size_t)count);
    if (!isfinite(sum)) {
        return -1;
    }
    *out = sum;
    return 0;
}

static int binary128_is_positive_finite(rgsafemath_binary128_t x) {
    const uint64_t sign = x.hi >> 63;
    const uint64_t exp = (x.hi >> 48) & 0x7fffULL;
    const int nonzero = ((x.hi & 0x7fffffffffffffffULL) != 0ULL) || (x.lo != 0ULL);
    return sign == 0ULL && exp != 0x7fffULL && nonzero;
}

static int exact_dot(int count, const double *left, const double *right, double *out) {
    if (count < 0) {
        return -1;
    }
    const double v = rgsafemath_repro_dot(left, right, (size_t)count);
    if (!isfinite(v)) {
        return -1;
    }
    *out = v;
    return 0;
}

static int exact_quotient(int count, const double *s_pair, const double *y_pair, double *scale) {
    if (count <= 0 || (size_t)count > SIZE_MAX / (2u * sizeof(rgsafemath_binary128_t))) {
        return -1;
    }
    const size_t n = (size_t)count;
    rgsafemath_binary128_t *buf = malloc(2u * n * sizeof(*buf));
    if (buf == NULL) {
        return -1;
    }
    rgsafemath_binary128_t *sb = buf;
    rgsafemath_binary128_t *yb = buf + n;
    for (size_t i = 0; i < n; ++i) {
        if (rgsafemath_binary128_from_f64(s_pair[i], &sb[i]) != RGSAFEMATH_OK ||
            rgsafemath_binary128_from_f64(y_pair[i], &yb[i]) != RGSAFEMATH_OK) {
            free(buf);
            return -1;
        }
    }
    const rgsafemath_binary128_opts_t repro_opts = {0u, 2u, 0u, 1u, 0u, 0u, 0u, 0u};
    rgsafemath_binary128_t sy128;
    rgsafemath_binary128_t yy128;
    rgsafemath_binary128_t q128;
    double quot = 0.0;
    const int ok =
        rgsafemath_binary128_dot(sb, yb, n, &repro_opts, &sy128) == RGSAFEMATH_OK &&
        rgsafemath_binary128_dot(yb, yb, n, &repro_opts, &yy128) == RGSAFEMATH_OK &&
        binary128_is_positive_finite(sy128) && binary128_is_positive_finite(yy128) &&
        rgsafemath_binary128_div(&sy128, &yy128, &q128) == RGSAFEMATH_OK &&
        rgsafemath_binary128_to_f64(&q128, &quot) == RGSAFEMATH_OK &&
        isfinite(quot) && quot > 0.0;
    free(buf);
    if (!ok) {
        return -1;
    }
    *scale = quot;
    return 0;
}

/* Scale (s.y) / (y.y). The plain double division is kept when both dots and
 * that quotient are finite and the quotient is positive. Otherwise the
 * quotient is the correctly rounded value of the exact dots, so a positive
 * finite result is accepted when components span the exponent range or large
 * products cancel. */
static int pair_scale(int count, const double *s_pair, const double *y_pair, double *scale) {
    double sy = 0.0;
    double yy = 0.0;
    if (dot_product(count, s_pair, y_pair, &sy) == 0 &&
        dot_product(count, y_pair, y_pair, &yy) == 0 && yy > 0.0) {
        const double plain = sy / yy;
        if (isfinite(plain) && plain > 0.0) {
            *scale = plain;
            return 0;
        }
    }
    return exact_quotient(count, s_pair, y_pair, scale);
}

static const double *hist_vec(int logical, int n3, int accept, int stored, int memory,
                              const double *base, const double *fresh) {
    if (accept && stored == memory) {
        if (logical == memory - 1) {
            return fresh;
        }
        return base + (size_t)(logical + 1) * (size_t)n3;
    }
    if (accept && logical == stored) {
        return fresh;
    }
    return base + (size_t)logical * (size_t)n3;
}

static double hist_rho(int logical, int accept, int stored, int memory, const double *rho,
                       double rho_new) {
    if (accept && stored == memory) {
        if (logical == memory - 1) {
            return rho_new;
        }
        return rho[logical + 1];
    }
    if (accept && logical == stored) {
        return rho_new;
    }
    return rho[logical];
}

static int buffers_overlap(int n3, int memory, const double *force, double *x, double *s,
                           double *y, double *rho, double *x_prev, double *g_prev, int *stored,
                           int *have_prev) {
    size_t coord = 0;
    size_t hist = 0;
    size_t rhob = 0;
    if (span_bytes(n3, &coord) != 0 || span_bytes(memory * n3, &hist) != 0 ||
        span_bytes(memory, &rhob) != 0) {
        return 1;
    }
    const void *blocks[7] = {force, x, s, y, rho, x_prev, g_prev};
    const size_t sizes[7] = {coord, coord, hist, hist, rhob, coord, coord};
    for (int i = 0; i < 7; ++i) {
        for (int j = i + 1; j < 7; ++j) {
            if (bytes_overlap(blocks[i], sizes[i], blocks[j], sizes[j])) {
                return 1;
            }
        }
        if (bytes_overlap(blocks[i], sizes[i], stored, sizeof(int)) ||
            bytes_overlap(blocks[i], sizes[i], have_prev, sizeof(int))) {
            return 1;
        }
    }
    return bytes_overlap(stored, sizeof(int), have_prev, sizeof(int));
}

static int clip_step(int n3, const double *direction, double max_step, double *step,
                     int unrepresentable) {
    double peak = 0.0;
    for (int i = 0; i < n3; ++i) {
        const double mag = fabs(direction[i]);
        if (mag > peak) {
            peak = mag;
        }
    }
    if (peak == 0.0) {
        for (int i = 0; i < n3; ++i) {
            step[i] = 0.0;
        }
        return 0;
    }
    double sum = 0.0;
    for (int i = 0; i < n3; ++i) {
        const double scaled = direction[i] / peak;
        sum += scaled * scaled;
    }
    if (!isfinite(sum) || !(sum > 0.0)) {
        return -1;
    }
    const double root = sqrt(sum);
    if (!isfinite(root) || !(root > 0.0)) {
        return -1;
    }
    const double norm = peak * root;
    /* A component that does not fit in a double has a true length above
     * every finite limit. The stored direction keeps that component's
     * sign and its size relative to the largest absolute entry, so the
     * same scale reaches the limit. */
    int clip = unrepresentable;
    if (!clip) {
        if (isfinite(norm)) {
            clip = norm > max_step;
        } else {
            clip = 1;
        }
    }
    for (int i = 0; i < n3; ++i) {
        const double value = clip ? (max_step / root) * (direction[i] / peak) : direction[i];
        if (!isfinite(value)) {
            return -1;
        }
        step[i] = value;
    }
    return 0;
}

typedef struct {
    double m;
    int e;
} sc;

static int exp_add(int left, int right, int *out) {
    if (right > 0 && left > INT_MAX - right) {
        return -1;
    }
    if (right < 0 && left < INT_MIN - right) {
        return -1;
    }
    *out = left + right;
    return 0;
}

static sc sc_from_double(double value) {
    sc out = {0.0, 0};
    if (value == 0.0 || !isfinite(value)) {
        if (!isfinite(value)) {
            out.m = NAN;
        }
        return out;
    }
    out.m = frexp(value, &out.e);
    return out;
}

static sc sc_mul_doubles(double left, double right) {
    sc out = {0.0, 0};
    if (left == 0.0 || right == 0.0) {
        return out;
    }
    if (!isfinite(left) || !isfinite(right)) {
        out.m = NAN;
        return out;
    }
    int left_e = 0;
    int right_e = 0;
    const double left_m = frexp(left, &left_e);
    const double right_m = frexp(right, &right_e);
    double mant = left_m * right_m;
    int shift = 0;
    mant = frexp(mant, &shift);
    int exp = 0;
    if (exp_add(left_e, right_e, &exp) != 0 || exp_add(exp, shift, &exp) != 0) {
        out.m = NAN;
        return out;
    }
    out.m = mant;
    out.e = exp;
    return out;
}

static sc sc_mul(sc value, double factor) {
    if (value.m == 0.0 || factor == 0.0) {
        return (sc){0.0, 0};
    }
    sc product = sc_mul_doubles(value.m, factor);
    if (!isfinite(product.m)) {
        return product;
    }
    int exp = 0;
    if (exp_add(product.e, value.e, &exp) != 0) {
        product.m = NAN;
        return product;
    }
    product.e = exp;
    return product;
}

static sc sc_add(sc left, sc right) {
    if (!isfinite(left.m) || !isfinite(right.m)) {
        return (sc){NAN, 0};
    }
    if (left.m == 0.0) {
        return right;
    }
    if (right.m == 0.0) {
        return left;
    }
    if (left.e < right.e) {
        const sc swap = left;
        left = right;
        right = swap;
    }
    const long long gap_l = (long long)left.e - (long long)right.e;
    if (gap_l > 2048) {
        return left;
    }
    const int gap = (int)gap_l;
    const double mant = left.m + ldexp(right.m, -gap);
    if (mant == 0.0) {
        return (sc){0.0, 0};
    }
    if (!isfinite(mant)) {
        return (sc){NAN, 0};
    }
    sc out = {0.0, 0};
    int shift = 0;
    out.m = frexp(mant, &shift);
    if (exp_add(left.e, shift, &out.e) != 0) {
        out.m = NAN;
    }
    return out;
}

static int sc_dot(int count, const sc *left, const double *right, sc *out) {
    sc acc = {0.0, 0};
    for (int i = 0; i < count; ++i) {
        if (left[i].m == 0.0 || right[i] == 0.0) {
            continue;
        }
        const sc term = sc_mul(left[i], right[i]);
        if (!isfinite(term.m)) {
            return -1;
        }
        acc = sc_add(acc, term);
        if (!isfinite(acc.m)) {
            return -1;
        }
    }
    *out = acc;
    return 0;
}

static int materialize_direction(int count, const sc *value, double *out, int *unrepresentable) {
    *unrepresentable = 0;
    int fits = 1;
    for (int i = 0; i < count; ++i) {
        if (value[i].m == 0.0) {
            out[i] = 0.0;
            continue;
        }
        const double finite = ldexp(value[i].m, value[i].e);
        if (!isfinite(finite)) {
            fits = 0;
            break;
        }
        out[i] = finite;
    }
    if (fits) {
        return 0;
    }
    *unrepresentable = 1;
    int max_e = 0;
    int any = 0;
    for (int i = 0; i < count; ++i) {
        if (value[i].m == 0.0) {
            continue;
        }
        if (!any || value[i].e > max_e) {
            max_e = value[i].e;
            any = 1;
        }
    }
    if (!any) {
        for (int i = 0; i < count; ++i) {
            out[i] = 0.0;
        }
        return 0;
    }
    for (int i = 0; i < count; ++i) {
        double scaled = 0.0;
        if (value[i].m != 0.0) {
            const long long gap_l = (long long)max_e - (long long)value[i].e;
            if (gap_l <= 2048) {
                scaled = ldexp(value[i].m, -(int)gap_l);
            }
        }
        if (!isfinite(scaled)) {
            return -1;
        }
        out[i] = scaled * DBL_MAX;
        if (!isfinite(out[i])) {
            return -1;
        }
    }
    return 0;
}

/* Forward loop when a double product does not fit. q and each alpha are
 * finite. scale times q may itself be finite. Each component keeps a
 * mantissa and a binary exponent. The values written to r are finite.
 * *unrepresentable is 1 when the true direction does not fit in a double. */
static int scaled_direction(int n3, double scale, const double *q, int stored_new, int accept,
                            int stored_now, int memory, const double *s, const double *y,
                            const double *rho, const double *s_new, const double *y_new,
                            double rho_new, const double *alpha, double *r, int *unrepresentable) {
    if ((size_t)n3 > SIZE_MAX / sizeof(sc)) {
        return -1;
    }
    sc *wide = malloc((size_t)n3 * sizeof(*wide));
    if (wide == NULL) {
        return -1;
    }
    for (int i = 0; i < n3; ++i) {
        wide[i] = sc_mul_doubles(scale, q[i]);
        if (!isfinite(wide[i].m)) {
            free(wide);
            return -1;
        }
    }
    for (int logical = 0; logical < stored_new; ++logical) {
        const double *s_pair = hist_vec(logical, n3, accept, stored_now, memory, s, s_new);
        const double *y_pair = hist_vec(logical, n3, accept, stored_now, memory, y, y_new);
        const double rho_pair = hist_rho(logical, accept, stored_now, memory, rho, rho_new);
        sc projection = {0.0, 0};
        if (sc_dot(n3, wide, y_pair, &projection) != 0) {
            free(wide);
            return -1;
        }
        const sc beta = sc_mul(projection, rho_pair);
        const sc delta = sc_add(sc_from_double(alpha[logical]), (sc){-beta.m, beta.e});
        if (!isfinite(beta.m) || !isfinite(delta.m)) {
            free(wide);
            return -1;
        }
        for (int i = 0; i < n3; ++i) {
            if (s_pair[i] == 0.0 || delta.m == 0.0) {
                continue;
            }
            const sc term = sc_mul(delta, s_pair[i]);
            if (!isfinite(term.m)) {
                free(wide);
                return -1;
            }
            wide[i] = sc_add(wide[i], term);
            if (!isfinite(wide[i].m)) {
                free(wide);
                return -1;
            }
        }
    }
    const int status = materialize_direction(n3, wide, r, unrepresentable);
    free(wide);
    return status;
}

/* Both loops, used when a backward product does not fit in a double.
 * The gradient, the pair scale, and the stored pairs are finite. A
 * non-finite dot product, coefficient, or update is carried with a wider
 * exponent. The values written to r are finite. *unrepresentable is 1
 * when the true direction does not fit in a double. */
static int wide_two_loop(int n3, const double *g, double scale, int stored_new, int accept,
                         int stored_now, int memory, const double *s, const double *y,
                         const double *rho, const double *s_new, const double *y_new,
                         double rho_new, double *r, int *unrepresentable) {
    if (stored_new < 1 || !isfinite(scale)) {
        return -1;
    }
    if ((size_t)n3 > SIZE_MAX / sizeof(sc)) {
        return -1;
    }
    if ((size_t)stored_new > SIZE_MAX / sizeof(sc) - (size_t)n3) {
        return -1;
    }
    sc *block = malloc(((size_t)n3 + (size_t)stored_new) * sizeof(*block));
    if (block == NULL) {
        return -1;
    }
    sc *wide = block;
    sc *alpha = block + n3;
    for (int i = 0; i < n3; ++i) {
        wide[i] = sc_from_double(g[i]);
        if (!isfinite(wide[i].m)) {
            free(block);
            return -1;
        }
    }
    for (int logical = stored_new - 1; logical >= 0; --logical) {
        const double *s_pair = hist_vec(logical, n3, accept, stored_now, memory, s, s_new);
        const double *y_pair = hist_vec(logical, n3, accept, stored_now, memory, y, y_new);
        const double rho_pair = hist_rho(logical, accept, stored_now, memory, rho, rho_new);
        sc projection = {0.0, 0};
        if (sc_dot(n3, wide, s_pair, &projection) != 0) {
            free(block);
            return -1;
        }
        alpha[logical] = sc_mul(projection, rho_pair);
        if (!isfinite(alpha[logical].m)) {
            free(block);
            return -1;
        }
        const sc down = (sc){-alpha[logical].m, alpha[logical].e};
        for (int i = 0; i < n3; ++i) {
            if (y_pair[i] == 0.0 || down.m == 0.0) {
                continue;
            }
            const sc term = sc_mul(down, y_pair[i]);
            if (!isfinite(term.m)) {
                free(block);
                return -1;
            }
            wide[i] = sc_add(wide[i], term);
            if (!isfinite(wide[i].m)) {
                free(block);
                return -1;
            }
        }
    }
    for (int i = 0; i < n3; ++i) {
        wide[i] = sc_mul(wide[i], scale);
        if (!isfinite(wide[i].m)) {
            free(block);
            return -1;
        }
    }
    for (int logical = 0; logical < stored_new; ++logical) {
        const double *s_pair = hist_vec(logical, n3, accept, stored_now, memory, s, s_new);
        const double *y_pair = hist_vec(logical, n3, accept, stored_now, memory, y, y_new);
        const double rho_pair = hist_rho(logical, accept, stored_now, memory, rho, rho_new);
        sc projection = {0.0, 0};
        if (sc_dot(n3, wide, y_pair, &projection) != 0) {
            free(block);
            return -1;
        }
        const sc beta = sc_mul(projection, rho_pair);
        const sc delta = sc_add(alpha[logical], (sc){-beta.m, beta.e});
        if (!isfinite(beta.m) || !isfinite(delta.m)) {
            free(block);
            return -1;
        }
        for (int i = 0; i < n3; ++i) {
            if (s_pair[i] == 0.0 || delta.m == 0.0) {
                continue;
            }
            const sc term = sc_mul(delta, s_pair[i]);
            if (!isfinite(term.m)) {
                free(block);
                return -1;
            }
            wide[i] = sc_add(wide[i], term);
            if (!isfinite(wide[i].m)) {
                free(block);
                return -1;
            }
        }
    }
    const int status = materialize_direction(n3, wide, r, unrepresentable);
    free(block);
    return status;
}

int cpmdc_lbfgs_step(int n, int memory, const double *force, double *x, double *s, double *y,
                     double *rho, int *stored, double *x_prev, double *g_prev, int *have_prev,
                     double max_step, double h0) {
    if (force == NULL || x == NULL || s == NULL || y == NULL || rho == NULL || stored == NULL ||
        x_prev == NULL || g_prev == NULL || have_prev == NULL) {
        return -1;
    }
    if (!count_ok(n) || memory < 1) {
        return -1;
    }
    const int n3 = n * 3;
    if (memory > INT_MAX / n3) {
        return -1;
    }
    if (*stored < 0 || *stored > memory || (*have_prev != 0 && *have_prev != 1)) {
        return -1;
    }
    if (!(max_step > 0.0) || !isfinite(max_step) || !(h0 > 0.0) || !isfinite(h0)) {
        return -1;
    }
    if (buffers_overlap(n3, memory, force, x, s, y, rho, x_prev, g_prev, stored, have_prev) !=
        0) {
        return -1;
    }
    if (finite_span(force, n3) != 0 || finite_span(x, n3) != 0) {
        return -1;
    }
    if (*have_prev == 1 && (finite_span(x_prev, n3) != 0 || finite_span(g_prev, n3) != 0)) {
        return -1;
    }
    for (int pair = 0; pair < *stored; ++pair) {
        if (finite_span(s + (size_t)pair * (size_t)n3, n3) != 0 ||
            finite_span(y + (size_t)pair * (size_t)n3, n3) != 0 || !isfinite(rho[pair]) ||
            !(rho[pair] > 0.0)) {
            return -1;
        }
    }
    if ((size_t)n3 > SIZE_MAX / 4u) {
        return -1;
    }
    const size_t four_n3 = 4u * (size_t)n3;
    if ((size_t)memory > SIZE_MAX - four_n3) {
        return -1;
    }
    const size_t block_doubles = four_n3 + (size_t)memory;
    if (block_doubles > SIZE_MAX / sizeof(double)) {
        return -1;
    }
    double *block = malloc(block_doubles * sizeof(double));
    if (block == NULL) {
        return -1;
    }
    double *g = block;
    double *s_new = block + (size_t)n3;
    double *y_new = block + 2u * (size_t)n3;
    double *step = block + 3u * (size_t)n3;
    double *alpha = block + 4u * (size_t)n3;
    for (int i = 0; i < n3; ++i) {
        g[i] = -force[i];
    }
    int accept = 0;
    double rho_new = 0.0;
    if (*have_prev == 1) {
        int finite_pair = 1;
        for (int i = 0; i < n3; ++i) {
            s_new[i] = x[i] - x_prev[i];
            y_new[i] = g[i] - g_prev[i];
            if (!isfinite(s_new[i]) || !isfinite(y_new[i])) {
                finite_pair = 0;
            }
        }
        if (finite_pair) {
            double ys = 0.0;
            int plain = dot_product(n3, y_new, s_new, &ys) == 0 && ys > 0.0;
            if (plain) {
                rho_new = 1.0 / ys;
                if (!(isfinite(rho_new) && rho_new > 0.0)) {
                    plain = 0;
                }
            }
            if (!plain && exact_dot(n3, y_new, s_new, &ys) == 0 && ys > 0.0) {
                rho_new = 1.0 / ys;
                plain = isfinite(rho_new) && rho_new > 0.0;
            }
            if (plain) {
                accept = 1;
            }
        }
    }
    const int stored_now = *stored;
    const int stored_new = accept ? (stored_now < memory ? stored_now + 1 : memory) : stored_now;
    if ((size_t)n3 > SIZE_MAX / 2u) {
        free(block);
        return -1;
    }
    const size_t pair_doubles = (size_t)n3 * 2u;
    if (pair_doubles > SIZE_MAX / sizeof(double)) {
        free(block);
        return -1;
    }
    double *q = malloc(pair_doubles * sizeof(double));
    if (q == NULL) {
        free(block);
        return -1;
    }
    double *r = q + n3;
    memcpy(q, g, (size_t)n3 * sizeof(double));
    int failed = 0;
    int backward_overflow = 0;
    for (int logical = stored_new - 1; logical >= 0; --logical) {
        const double *s_pair = hist_vec(logical, n3, accept, stored_now, memory, s, s_new);
        const double *y_pair = hist_vec(logical, n3, accept, stored_now, memory, y, y_new);
        const double rho_pair = hist_rho(logical, accept, stored_now, memory, rho, rho_new);
        double projection = 0.0;
        if (dot_product(n3, s_pair, q, &projection) != 0) {
            backward_overflow = 1;
            break;
        }
        alpha[logical] = rho_pair * projection;
        if (!isfinite(alpha[logical])) {
            backward_overflow = 1;
            break;
        }
        for (int i = 0; i < n3; ++i) {
            q[i] -= alpha[logical] * y_pair[i];
            if (!isfinite(q[i])) {
                backward_overflow = 1;
                break;
            }
        }
        if (backward_overflow) {
            break;
        }
    }
    double scale = h0;
    if (stored_new > 0) {
        const int newest = stored_new - 1;
        const double *s_pair = hist_vec(newest, n3, accept, stored_now, memory, s, s_new);
        const double *y_pair = hist_vec(newest, n3, accept, stored_now, memory, y, y_new);
        if (pair_scale(n3, s_pair, y_pair, &scale) != 0) {
            failed = 1;
        }
    }
    int unrepresentable = 0;
    if (!failed && backward_overflow) {
        /* A backward product overflowed. q is incomplete, so both loops
         * run again with a wider exponent. The pair scale above is finite. */
        if (wide_two_loop(n3, g, scale, stored_new, accept, stored_now, memory, s, y, rho, s_new,
                          y_new, rho_new, r, &unrepresentable) != 0) {
            failed = 1;
        }
    } else if (!failed) {
        int forward_overflow = 0;
        for (int i = 0; i < n3; ++i) {
            if (!isfinite(scale * q[i])) {
                forward_overflow = 1;
                break;
            }
        }
        if (!forward_overflow) {
            for (int i = 0; i < n3; ++i) {
                r[i] = scale * q[i];
            }
            for (int logical = 0; logical < stored_new; ++logical) {
                const double *s_pair = hist_vec(logical, n3, accept, stored_now, memory, s, s_new);
                const double *y_pair = hist_vec(logical, n3, accept, stored_now, memory, y, y_new);
                const double rho_pair = hist_rho(logical, accept, stored_now, memory, rho, rho_new);
                double projection = 0.0;
                if (dot_product(n3, y_pair, r, &projection) != 0) {
                    forward_overflow = 1;
                    break;
                }
                const double beta = rho_pair * projection;
                if (!isfinite(beta) || !isfinite(alpha[logical] - beta)) {
                    forward_overflow = 1;
                    break;
                }
                for (int i = 0; i < n3; ++i) {
                    r[i] += s_pair[i] * (alpha[logical] - beta);
                    if (!isfinite(r[i])) {
                        forward_overflow = 1;
                        break;
                    }
                }
                if (forward_overflow) {
                    break;
                }
            }
        }
        if (forward_overflow &&
            scaled_direction(n3, scale, q, stored_new, accept, stored_now, memory, s, y, rho, s_new,
                             y_new, rho_new, alpha, r, &unrepresentable) != 0) {
            failed = 1;
        }
    }
    if (!failed) {
        for (int i = 0; i < n3; ++i) {
            q[i] = -r[i];
        }
        if (clip_step(n3, q, max_step, step, unrepresentable) != 0) {
            failed = 1;
        }
    }
    if (!failed) {
        for (int i = 0; i < n3; ++i) {
            if (!isfinite(x[i] + step[i])) {
                failed = 1;
                break;
            }
        }
    }
    if (failed) {
        free(q);
        free(block);
        return -1;
    }
    if (accept && stored_now == memory) {
        for (int slot = 0; slot < memory - 1; ++slot) {
            for (int i = 0; i < n3; ++i) {
                const size_t dest = (size_t)slot * (size_t)n3 + (size_t)i;
                const size_t src = (size_t)(slot + 1) * (size_t)n3 + (size_t)i;
                s[dest] = s[src];
                y[dest] = y[src];
            }
            rho[slot] = rho[slot + 1];
        }
        for (int i = 0; i < n3; ++i) {
            const size_t dest = (size_t)(memory - 1) * (size_t)n3 + (size_t)i;
            s[dest] = s_new[i];
            y[dest] = y_new[i];
        }
        rho[memory - 1] = rho_new;
    } else if (accept) {
        for (int i = 0; i < n3; ++i) {
            const size_t dest = (size_t)stored_now * (size_t)n3 + (size_t)i;
            s[dest] = s_new[i];
            y[dest] = y_new[i];
        }
        rho[stored_now] = rho_new;
    }
    for (int i = 0; i < n3; ++i) {
        x_prev[i] = x[i];
        g_prev[i] = g[i];
        x[i] = x[i] + step[i];
    }
    *stored = stored_new;
    *have_prev = 1;
    free(q);
    free(block);
    return 0;
}
