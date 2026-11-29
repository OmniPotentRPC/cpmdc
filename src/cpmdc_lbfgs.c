#include "cpmdc_lbfgs.h"

#include <float.h>
#include <limits.h>
#include <math.h>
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
    double sum = 0.0;
    for (int i = 0; i < count; ++i) {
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

/* Bit 0 has weight 2^ACC_LOW. That is the least significant bit of a product
 * of two smallest subnormals, so every finite product lands inside the
 * limbs. The top of the array has room for a sum of INT_MAX such products. */
enum { ACC_LIMBS = 80, ACC_LOW = -2252, ACC_WIDE = 176 };

static int highest_bit(const uint64_t *limb, int nlimbs) {
    for (int i = nlimbs - 1; i >= 0; --i) {
        uint64_t v = limb[i];
        if (v == 0) {
            continue;
        }
        int b = 0;
        if (v > 0xffffffffULL) {
            v >>= 32;
            b += 32;
        }
        if (v > 0xffffULL) {
            v >>= 16;
            b += 16;
        }
        if (v > 0xffULL) {
            v >>= 8;
            b += 8;
        }
        if (v > 0xfULL) {
            v >>= 4;
            b += 4;
        }
        if (v > 0x3ULL) {
            v >>= 2;
            b += 2;
        }
        if (v > 0x1ULL) {
            b += 1;
        }
        return i * 64 + b;
    }
    return -1;
}

static int bit_at(const uint64_t *limb, int nlimbs, int bit) {
    if (bit < 0) {
        return 0;
    }
    const int i = bit >> 6;
    if (i >= nlimbs) {
        return 0;
    }
    return (int)((limb[i] >> (bit & 63)) & 1ULL);
}

static void set_bit(uint64_t *limb, int bit) {
    limb[bit >> 6] |= 1ULL << (bit & 63);
}

static int any_below(const uint64_t *limb, int nlimbs, int bit) {
    if (bit <= 0) {
        return 0;
    }
    int lim = bit >> 6;
    const int rem = bit & 63;
    if (lim > nlimbs) {
        lim = nlimbs;
    }
    for (int i = 0; i < lim; ++i) {
        if (limb[i] != 0) {
            return 1;
        }
    }
    if (lim < nlimbs && rem != 0 && (limb[lim] & ((1ULL << rem) - 1ULL)) != 0) {
        return 1;
    }
    return 0;
}

static int cmp_limbs(const uint64_t *left, const uint64_t *right, int nlimbs) {
    for (int i = nlimbs - 1; i >= 0; --i) {
        if (left[i] != right[i]) {
            return left[i] > right[i] ? 1 : -1;
        }
    }
    return 0;
}

static void sub_limbs(uint64_t *left, const uint64_t *right, int nlimbs) {
    uint64_t borrow = 0;
    for (int i = 0; i < nlimbs; ++i) {
        const uint64_t ai = left[i];
        const uint64_t d = ai - right[i];
        const uint64_t b1 = ai < right[i];
        const uint64_t d2 = d - borrow;
        const uint64_t b2 = d < borrow;
        left[i] = d2;
        borrow = b1 | b2;
    }
}

static int add_mag_at(uint64_t *limb, uint64_t lo, uint64_t hi, int bit) {
    if (bit < 0) {
        return -1;
    }
    const int ls = bit >> 6;
    const int bs = bit & 63;
    uint64_t c0 = lo;
    uint64_t c1 = hi;
    uint64_t c2 = 0;
    if (bs != 0) {
        c2 = c1 >> (64 - bs);
        c1 = (c1 << bs) | (c0 >> (64 - bs));
        c0 <<= bs;
    }
    if (ls >= ACC_LIMBS) {
        return -1;
    }
    uint64_t parts[3] = {c0, c1, c2};
    uint64_t carry = 0;
    for (int k = 0; k < 3; ++k) {
        const int i = ls + k;
        if (i >= ACC_LIMBS) {
            if (parts[k] != 0 || carry != 0) {
                return -1;
            }
            return 0;
        }
        const uint64_t sum = limb[i] + parts[k];
        uint64_t next = sum < limb[i];
        const uint64_t sum2 = sum + carry;
        next += sum2 < sum;
        limb[i] = sum2;
        carry = next;
    }
    for (int i = ls + 3; carry != 0 && i < ACC_LIMBS; ++i) {
        const uint64_t sum = limb[i] + carry;
        carry = sum < limb[i];
        limb[i] = sum;
    }
    return carry == 0 ? 0 : -1;
}

/* Exact product of two finite doubles, added into the positive or negative
 * limb array. The 53-bit significands multiply to at most 106 bits. */
static int acc_add_product(uint64_t *pos, uint64_t *neg, double left, double right) {
    if (left == 0.0 || right == 0.0) {
        return 0;
    }
    int ea = 0;
    int eb = 0;
    const double ma = frexp(left, &ea);
    const double mb = frexp(right, &eb);
    const int64_t sa = (int64_t)ldexp(ma, 53);
    const int64_t sb = (int64_t)ldexp(mb, 53);
    const int neg_term = (sa < 0) ^ (sb < 0);
    const uint64_t ua = (uint64_t)(sa < 0 ? -sa : sa);
    const uint64_t ub = (uint64_t)(sb < 0 ? -sb : sb);
    const uint64_t a0 = ua & 0xffffffffULL;
    const uint64_t a1 = ua >> 32;
    const uint64_t b0 = ub & 0xffffffffULL;
    const uint64_t b1 = ub >> 32;
    const uint64_t p00 = a0 * b0;
    const uint64_t p01 = a0 * b1;
    const uint64_t p10 = a1 * b0;
    const uint64_t p11 = a1 * b1;
    const uint64_t mid = (p00 >> 32) + (p01 & 0xffffffffULL) + (p10 & 0xffffffffULL);
    const uint64_t lo = (p00 & 0xffffffffULL) | (mid << 32);
    const uint64_t hi = p11 + (p01 >> 32) + (p10 >> 32) + (mid >> 32);
    const int bit = ea + eb - 106 - ACC_LOW;
    if (neg_term) {
        return add_mag_at(neg, lo, hi, bit);
    }
    return add_mag_at(pos, lo, hi, bit);
}

static void resolve_acc(const uint64_t *pos, const uint64_t *neg, uint64_t *mag, int *neg_out) {
    const int order = cmp_limbs(pos, neg, ACC_LIMBS);
    memset(mag, 0, ACC_LIMBS * sizeof(uint64_t));
    if (order == 0) {
        *neg_out = 0;
        return;
    }
    if (order > 0) {
        memcpy(mag, pos, ACC_LIMBS * sizeof(uint64_t));
        sub_limbs(mag, neg, ACC_LIMBS);
        *neg_out = 0;
        return;
    }
    memcpy(mag, neg, ACC_LIMBS * sizeof(uint64_t));
    sub_limbs(mag, pos, ACC_LIMBS);
    *neg_out = 1;
}

static int limbs_to_double(const uint64_t *limb, int neg, double *out) {
    const int lead = highest_bit(limb, ACC_LIMBS);
    if (lead < 0) {
        *out = 0.0;
        return 0;
    }
    int lead_exp = ACC_LOW + lead;
    if (lead_exp >= -1022) {
        uint64_t mant = 0;
        for (int i = 0; i < 53; ++i) {
            mant = (mant << 1) | (uint64_t)bit_at(limb, ACC_LIMBS, lead - i);
        }
        const int round_bit = bit_at(limb, ACC_LIMBS, lead - 53);
        const int sticky = any_below(limb, ACC_LIMBS, lead - 53);
        if (round_bit && (sticky || (mant & 1ULL) != 0)) {
            mant += 1ULL;
            if (mant == (1ULL << 53)) {
                mant = 1ULL << 52;
                lead_exp += 1;
            }
        }
        if (lead_exp > 1023) {
            return -1;
        }
        const double value = ldexp((double)mant, lead_exp - 52);
        if (!isfinite(value)) {
            return -1;
        }
        *out = neg ? -value : value;
        return 0;
    }
    const int unit = -1074 - ACC_LOW;
    uint64_t m = 0;
    if (lead >= unit) {
        for (int b = lead; b >= unit; --b) {
            m = (m << 1) | (uint64_t)bit_at(limb, ACC_LIMBS, b);
        }
    }
    const int round_bit = bit_at(limb, ACC_LIMBS, unit - 1);
    const int sticky = any_below(limb, ACC_LIMBS, unit - 1);
    if (round_bit && (sticky || (m & 1ULL) != 0)) {
        m += 1ULL;
    }
    if (m == 0) {
        *out = 0.0;
        return 0;
    }
    const double value = ldexp((double)m, -1074);
    if (!isfinite(value)) {
        return -1;
    }
    *out = neg ? -value : value;
    return 0;
}

static int shl_into(uint64_t *dst, int dst_n, const uint64_t *src, int src_n, int shift) {
    memset(dst, 0, (size_t)dst_n * sizeof(uint64_t));
    if (shift < 0) {
        return -1;
    }
    const int lead = highest_bit(src, src_n);
    if (lead < 0) {
        return 0;
    }
    if (shift > INT_MAX - lead || lead + shift >= dst_n * 64) {
        return -1;
    }
    const int ls = shift >> 6;
    const int bs = shift & 63;
    for (int i = 0; i < src_n; ++i) {
        if (src[i] == 0) {
            continue;
        }
        const int d = i + ls;
        if (d >= dst_n) {
            return -1;
        }
        dst[d] |= src[i] << bs;
        if (bs != 0) {
            const uint64_t hi = src[i] >> (64 - bs);
            if (hi != 0) {
                if (d + 1 >= dst_n) {
                    return -1;
                }
                dst[d + 1] |= hi;
            }
        }
    }
    return 0;
}

/* Correctly rounded num/den. Both limb arrays share ACC_LOW, so the ratio of
 * the integers is the real quotient. */
static int quot_double(const uint64_t *num, const uint64_t *den, double *out) {
    const int lead_n = highest_bit(num, ACC_LIMBS);
    const int lead_d = highest_bit(den, ACC_LIMBS);
    if (lead_d < 0) {
        return -1;
    }
    if (lead_n < 0) {
        *out = 0.0;
        return 0;
    }
    const int shift_k = 60 + lead_d - lead_n;
    uint64_t wide_n[ACC_WIDE];
    uint64_t wide_d[ACC_WIDE];
    uint64_t shifted[ACC_WIDE];
    if (shift_k >= 0) {
        if (shl_into(wide_n, ACC_WIDE, num, ACC_LIMBS, shift_k) != 0 ||
            shl_into(wide_d, ACC_WIDE, den, ACC_LIMBS, 0) != 0) {
            return -1;
        }
    } else if (shl_into(wide_n, ACC_WIDE, num, ACC_LIMBS, 0) != 0 ||
               shl_into(wide_d, ACC_WIDE, den, ACC_LIMBS, -shift_k) != 0) {
        return -1;
    }
    const int hw = highest_bit(wide_n, ACC_WIDE);
    const int hd = highest_bit(wide_d, ACC_WIDE);
    if (hd < 0 || hw < 0) {
        return -1;
    }
    const int qbits = hw - hd;
    if (qbits < 0 || qbits > 63) {
        return -1;
    }
    uint64_t q = 0;
    for (int b = qbits; b >= 0; --b) {
        if (shl_into(shifted, ACC_WIDE, wide_d, ACC_WIDE, b) != 0) {
            return -1;
        }
        if (cmp_limbs(wide_n, shifted, ACC_WIDE) >= 0) {
            sub_limbs(wide_n, shifted, ACC_WIDE);
            q |= 1ULL << b;
        }
    }
    const int sticky = highest_bit(wide_n, ACC_WIDE) >= 0;
    uint64_t placed[ACC_LIMBS];
    memset(placed, 0, sizeof placed);
    const int bit0 = -shift_k - ACC_LOW;
    for (int t = 0; t <= qbits; ++t) {
        if ((q & (1ULL << t)) == 0) {
            continue;
        }
        const int idx = bit0 + t;
        if (idx >= ACC_LIMBS * 64) {
            return -1;
        }
        if (idx >= 0) {
            set_bit(placed, idx);
        }
    }
    if (sticky) {
        const int idx = bit0 - 1;
        if (idx >= 0 && idx < ACC_LIMBS * 64) {
            set_bit(placed, idx);
        }
    }
    return limbs_to_double(placed, 0, out);
}

static int exact_dot(int count, const double *left, const double *right, double *out) {
    uint64_t pos[ACC_LIMBS];
    uint64_t neg[ACC_LIMBS];
    uint64_t mag[ACC_LIMBS];
    memset(pos, 0, sizeof pos);
    memset(neg, 0, sizeof neg);
    for (int i = 0; i < count; ++i) {
        if (acc_add_product(pos, neg, left[i], right[i]) != 0) {
            return -1;
        }
    }
    int neg_flag = 0;
    resolve_acc(pos, neg, mag, &neg_flag);
    return limbs_to_double(mag, neg_flag, out);
}

static int exact_quotient(int count, const double *s_pair, const double *y_pair, double *scale) {
    uint64_t sy_pos[ACC_LIMBS];
    uint64_t sy_neg[ACC_LIMBS];
    uint64_t yy_pos[ACC_LIMBS];
    uint64_t yy_neg[ACC_LIMBS];
    uint64_t sy_mag[ACC_LIMBS];
    uint64_t yy_mag[ACC_LIMBS];
    memset(sy_pos, 0, sizeof sy_pos);
    memset(sy_neg, 0, sizeof sy_neg);
    memset(yy_pos, 0, sizeof yy_pos);
    memset(yy_neg, 0, sizeof yy_neg);
    for (int i = 0; i < count; ++i) {
        if (acc_add_product(sy_pos, sy_neg, s_pair[i], y_pair[i]) != 0 ||
            acc_add_product(yy_pos, yy_neg, y_pair[i], y_pair[i]) != 0) {
            return -1;
        }
    }
    int sy_sign = 0;
    int yy_sign = 0;
    resolve_acc(sy_pos, sy_neg, sy_mag, &sy_sign);
    resolve_acc(yy_pos, yy_neg, yy_mag, &yy_sign);
    if (yy_sign || highest_bit(yy_mag, ACC_LIMBS) < 0 || sy_sign ||
        highest_bit(sy_mag, ACC_LIMBS) < 0) {
        return -1;
    }
    double quot = 0.0;
    if (quot_double(sy_mag, yy_mag, &quot) != 0 || !(quot > 0.0)) {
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
