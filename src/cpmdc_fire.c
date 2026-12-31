#include "cpmdc_fire.h"

#include <limits.h>
#include <math.h>
#include <rgsafemath.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>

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
    if ((size_t)count > SIZE_MAX / sizeof(double)) {
        return -1;
    }
    *bytes = (size_t)count * sizeof(double);
    return 0;
}

static int unit_interval(double value) {
    return isfinite(value) && value >= 0.0 && value <= 1.0;
}

static int control_overlaps(int n3, const double *force, double *x, double *v,
                            double *dt, double *alpha, int *n_pos, int *primed,
                            int *refresh) {
    size_t nbytes = 0;
    if (span_bytes(n3, &nbytes) != 0) {
        return 1;
    }
    const size_t one = sizeof(double);
    const size_t ione = sizeof(int);
    if (bytes_overlap(x, nbytes, v, nbytes) || bytes_overlap(x, nbytes, force, nbytes) ||
        bytes_overlap(v, nbytes, force, nbytes)) {
        return 1;
    }
    if (bytes_overlap(dt, one, alpha, one) || bytes_overlap(dt, one, x, nbytes) ||
        bytes_overlap(dt, one, v, nbytes) || bytes_overlap(dt, one, force, nbytes) ||
        bytes_overlap(alpha, one, x, nbytes) || bytes_overlap(alpha, one, v, nbytes) ||
        bytes_overlap(alpha, one, force, nbytes)) {
        return 1;
    }
    const void *counters[3] = {n_pos, primed, refresh};
    for (int i = 0; i < 3; ++i) {
        if (bytes_overlap(counters[i], ione, x, nbytes) ||
            bytes_overlap(counters[i], ione, v, nbytes) ||
            bytes_overlap(counters[i], ione, force, nbytes) ||
            bytes_overlap(counters[i], ione, dt, one) ||
            bytes_overlap(counters[i], ione, alpha, one)) {
            return 1;
        }
        for (int j = i + 1; j < 3; ++j) {
            if (bytes_overlap(counters[i], ione, counters[j], ione)) {
                return 1;
            }
        }
    }
    return 0;
}

static int parameters_ok(double dt, double dt_max, double dt_min, double alpha,
                         double alpha_start, double f_inc, double f_dec,
                         double f_alpha, int n_delay, int n_pos, int primed) {
    if (!(dt > 0.0) || !isfinite(dt) || !(dt_max > 0.0) || !isfinite(dt_max)) {
        return -1;
    }
    if (dt_min < 0.0 || !isfinite(dt_min) || dt_max < dt_min) {
        return -1;
    }
    if (!unit_interval(alpha) || !unit_interval(alpha_start)) {
        return -1;
    }
    if (!isfinite(f_inc) || f_inc < 1.0) {
        return -1;
    }
    if (!isfinite(f_dec) || !(f_dec > 0.0) || f_dec > 1.0) {
        return -1;
    }
    if (!isfinite(f_alpha) || !(f_alpha > 0.0) || f_alpha > 1.0) {
        return -1;
    }
    if (n_delay < 0 || n_pos < 0 || (primed != 0 && primed != 1)) {
        return -1;
    }
    return 0;
}

int cpmdc_fire_control(int n, const double *force, double *x, double *v, double *dt,
                       double dt_max, double dt_min, double *alpha, double alpha_start,
                       double f_inc, double f_dec, double f_alpha, int n_delay, int *n_pos,
                       int *primed, int *refresh) {
    if (force == NULL || x == NULL || v == NULL || dt == NULL || alpha == NULL ||
        n_pos == NULL || primed == NULL || refresh == NULL) {
        return -1;
    }
    if (!count_ok(n)) {
        return -1;
    }
    const int n3 = n * 3;
    if (control_overlaps(n3, force, x, v, dt, alpha, n_pos, primed, refresh) != 0) {
        return -1;
    }
    if (finite_span(force, n3) != 0 || finite_span(x, n3) != 0 || finite_span(v, n3) != 0) {
        return -1;
    }
    if (parameters_ok(*dt, dt_max, dt_min, *alpha, alpha_start, f_inc, f_dec, f_alpha,
                      n_delay, *n_pos, *primed) != 0) {
        return -1;
    }
    if (*primed == 0) {
        *primed = 1;
        *refresh = 0;
        return 0;
    }
    for (int i = 0; i < n3; ++i) {
        const double term = force[i] * v[i];
        if (!isfinite(term)) {
            return -1;
        }
    }
    const double dot = rgsafemath_dot2(force, v, (size_t)n3);
    if (!isfinite(dot)) {
        return -1;
    }
    if (dot > 0.0) {
        if (*n_pos == INT_MAX) {
            return -1;
        }
        const int n_new = *n_pos + 1;
        double dt_new = *dt;
        double alpha_new = *alpha;
        if (n_new > n_delay) {
            const double grown = *dt * f_inc;
            if (!isfinite(grown) || grown > dt_max) {
                dt_new = dt_max;
            } else {
                dt_new = grown;
            }
            alpha_new = *alpha * f_alpha;
        }
        if (!isfinite(dt_new) || !(dt_new > 0.0) || !unit_interval(alpha_new)) {
            return -1;
        }
        *dt = dt_new;
        *alpha = alpha_new;
        *n_pos = n_new;
        *refresh = 0;
        return 0;
    }
    double dt_new = *dt * f_dec;
    if (!isfinite(dt_new)) {
        return -1;
    }
    if (dt_new < dt_min) {
        dt_new = dt_min;
    }
    if (!isfinite(dt_new) || !(dt_new > 0.0)) {
        return -1;
    }
    const double half = 0.5 * dt_new;
    if (!isfinite(half)) {
        return -1;
    }
    int moved = 0;
    for (int i = 0; i < n3; ++i) {
        const double x_new = x[i] - half * v[i];
        if (!isfinite(x_new)) {
            return -1;
        }
        if (x_new != x[i]) {
            moved = 1;
        }
    }
    for (int i = 0; i < n3; ++i) {
        x[i] = x[i] - half * v[i];
    }
    for (int i = 0; i < n3; ++i) {
        v[i] = 0.0;
    }
    *dt = dt_new;
    *alpha = alpha_start;
    *n_pos = 0;
    *refresh = moved;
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

static int integrate_overlaps(int n, int n3, const double *mass, const double *force,
                              double *x, double *v) {
    size_t nbytes = 0;
    size_t mbytes = 0;
    if (span_bytes(n3, &nbytes) != 0 || span_bytes(n, &mbytes) != 0) {
        return 1;
    }
    if (bytes_overlap(x, nbytes, v, nbytes) || bytes_overlap(x, nbytes, force, nbytes) ||
        bytes_overlap(x, nbytes, mass, mbytes) || bytes_overlap(v, nbytes, force, nbytes) ||
        bytes_overlap(v, nbytes, mass, mbytes)) {
        return 1;
    }
    return 0;
}

static int integrate_velocity(int n3, const double *mass, const double *force, double *x,
                              double *v, double *vm, double dt, double alpha, double max_step);

int cpmdc_fire_integrate(int n, const double *mass, const double *force, double *x,
                         double *v, double dt, double alpha, double max_step) {
    if (mass == NULL || force == NULL || x == NULL || v == NULL) {
        return -1;
    }
    if (!count_ok(n)) {
        return -1;
    }
    const int n3 = n * 3;
    if (integrate_overlaps(n, n3, mass, force, x, v) != 0) {
        return -1;
    }
    if (!(dt > 0.0) || !isfinite(dt) || !unit_interval(alpha) || !(max_step > 0.0) ||
        !isfinite(max_step)) {
        return -1;
    }
    if (masses_ok(mass, n) != 0 || finite_span(force, n3) != 0 || finite_span(x, n3) != 0 ||
        finite_span(v, n3) != 0) {
        return -1;
    }
    double *vm = malloc((size_t)n3 * sizeof(*vm));
    if (vm == NULL) {
        return -1;
    }
    const int status = integrate_velocity(n3, mass, force, x, v, vm, dt, alpha, max_step);
    free(vm);
    return status;
}

static int scaled_sumsq(int count, const double *values, double *scale, double *sumsq) {
    double peak = 0.0;
    for (int i = 0; i < count; ++i) {
        const double mag = fabs(values[i]);
        if (!isfinite(mag)) {
            return -1;
        }
        if (mag > peak) {
            peak = mag;
        }
    }
    *scale = peak;
    if (peak == 0.0) {
        *sumsq = 0.0;
        return 0;
    }
    double sum = 0.0;
    for (int i = 0; i < count; ++i) {
        const double scaled = values[i] / peak;
        sum += scaled * scaled;
    }
    if (!isfinite(sum) || !(sum > 0.0)) {
        return -1;
    }
    *sumsq = sum;
    return 0;
}

static int integrate_velocity(int n3, const double *mass, const double *force, double *x,
                              double *v, double *vm, double dt, double alpha,
                              double max_step) {
    const double keep = 1.0 - alpha;
    for (int i = 0; i < n3; ++i) {
        const double accel = force[i] / mass[i / 3];
        if (!isfinite(accel)) {
            return -1;
        }
        vm[i] = v[i] + dt * accel;
        if (!isfinite(vm[i])) {
            return -1;
        }
    }
    double fscale = 0.0;
    double fsum = 0.0;
    double vscale = 0.0;
    double vsum = 0.0;
    if (scaled_sumsq(n3, force, &fscale, &fsum) != 0 ||
        scaled_sumsq(n3, vm, &vscale, &vsum) != 0) {
        return -1;
    }
    if (fscale == 0.0) {
        for (int i = 0; i < n3; ++i) {
            const double mixed = keep * vm[i];
            if (!isfinite(mixed)) {
                return -1;
            }
            vm[i] = mixed;
        }
    } else {
        const double froot = sqrt(fsum);
        const double vroot = sqrt(vsum);
        const double fnorm = fscale * froot;
        const double vnorm = vscale * vroot;
        if (!isfinite(froot) || !(froot > 0.0) || !isfinite(vroot)) {
            return -1;
        }
        if (isfinite(fnorm) && isfinite(vnorm)) {
            const double coeff = alpha * vnorm;
            if (!isfinite(coeff)) {
                return -1;
            }
            for (int i = 0; i < n3; ++i) {
                double mixed = keep * vm[i];
                const double unit = force[i] / fnorm;
                if (!isfinite(unit)) {
                    return -1;
                }
                mixed += coeff * unit;
                if (!isfinite(mixed)) {
                    return -1;
                }
                vm[i] = mixed;
            }
        } else if (vscale == 0.0) {
            for (int i = 0; i < n3; ++i) {
                vm[i] = 0.0;
            }
        } else {
            for (int i = 0; i < n3; ++i) {
                const double unit = (force[i] / fscale) / froot;
                const double inner = keep * (vm[i] / vscale) + (alpha * vroot) * unit;
                const double mixed = vscale * inner;
                if (!isfinite(unit) || !isfinite(inner) || !isfinite(mixed)) {
                    return -1;
                }
                vm[i] = mixed;
            }
        }
    }
    double peak = 0.0;
    for (int i = 0; i < n3; ++i) {
        const double dr = dt * vm[i];
        if (!isfinite(dr)) {
            return -1;
        }
        const double mag = fabs(dr);
        if (mag > peak) {
            peak = mag;
        }
    }
    int clip = 0;
    double root = 1.0;
    if (peak > 0.0) {
        double sum = 0.0;
        for (int i = 0; i < n3; ++i) {
            const double scaled = (dt * vm[i]) / peak;
            sum += scaled * scaled;
        }
        root = sqrt(sum);
        if (peak > max_step / root) {
            clip = 1;
        }
    }
    for (int i = 0; i < n3; ++i) {
        const double dr = dt * vm[i];
        const double step = clip ? (max_step / root) * (dr / peak) : dr;
        if (!isfinite(x[i] + step)) {
            return -1;
        }
    }
    for (int i = 0; i < n3; ++i) {
        const double dr = dt * vm[i];
        const double step = clip ? (max_step / root) * (dr / peak) : dr;
        x[i] = x[i] + step;
        v[i] = vm[i];
    }
    return 0;
}
