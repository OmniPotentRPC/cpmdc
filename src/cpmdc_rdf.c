#include "cpmdc_rdf.h"

#include <limits.h>
#include <math.h>
#include <rgsafemath.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

enum { k_max_bins = 1048576 };

struct cell_geom {
    double a[3];
    double b[3];
    double c[3];
    double bxc[3];
    double cxa[3];
    double axb[3];
    double det;
    double volume;
    double min_height;
};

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

static int span_bytes(size_t count, size_t elem, size_t *bytes) {
    if (elem != 0 && count > SIZE_MAX / elem) {
        return -1;
    }
    *bytes = count * elem;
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

static void cross(const double *u, const double *v, double *out) {
    out[0] = u[1] * v[2] - u[2] * v[1];
    out[1] = u[2] * v[0] - u[0] * v[2];
    out[2] = u[0] * v[1] - u[1] * v[0];
}

static double dot3(const double *u, const double *v) {
    return rgsafemath_dot2(u, v, 3u);
}

static int cell_setup(const double *cell, struct cell_geom *geom) {
    for (int axis = 0; axis < 3; ++axis) {
        geom->a[axis] = cell[axis];
        geom->b[axis] = cell[3 + axis];
        geom->c[axis] = cell[6 + axis];
    }
    cross(geom->b, geom->c, geom->bxc);
    cross(geom->c, geom->a, geom->cxa);
    cross(geom->a, geom->b, geom->axb);
    geom->det = dot3(geom->a, geom->bxc);
    if (!isfinite(geom->det) || geom->det == 0.0) {
        return -1;
    }
    geom->volume = fabs(geom->det);
    const double area_a =
        rgsafemath_hypot_certified(geom->bxc[0], rgsafemath_hypot_certified(geom->bxc[1], geom->bxc[2]));
    const double area_b =
        rgsafemath_hypot_certified(geom->cxa[0], rgsafemath_hypot_certified(geom->cxa[1], geom->cxa[2]));
    const double area_c =
        rgsafemath_hypot_certified(geom->axb[0], rgsafemath_hypot_certified(geom->axb[1], geom->axb[2]));
    if (!(area_a > 0.0) || !(area_b > 0.0) || !(area_c > 0.0)) {
        return -1;
    }
    const double height_a = geom->volume / area_a;
    const double height_b = geom->volume / area_b;
    const double height_c = geom->volume / area_c;
    if (!isfinite(height_a) || !isfinite(height_b) || !isfinite(height_c)) {
        return -1;
    }
    geom->min_height = height_a < height_b ? height_a : height_b;
    if (height_c < geom->min_height) {
        geom->min_height = height_c;
    }
    return 0;
}

static int minimum_image(const struct cell_geom *geom, const double *origin,
                         const double *image, double *delta) {
    const double raw[3] = {image[0] - origin[0], image[1] - origin[1], image[2] - origin[2]};
    double frac[3] = {dot3(raw, geom->bxc) / geom->det, dot3(raw, geom->cxa) / geom->det,
                      dot3(raw, geom->axb) / geom->det};
    for (int axis = 0; axis < 3; ++axis) {
        if (!isfinite(frac[axis])) {
            return -1;
        }
        frac[axis] -= floor(frac[axis] + 0.5);
    }
    delta[0] = frac[0] * geom->a[0] + frac[1] * geom->b[0] + frac[2] * geom->c[0];
    delta[1] = frac[0] * geom->a[1] + frac[1] * geom->b[1] + frac[2] * geom->c[1];
    delta[2] = frac[0] * geom->a[2] + frac[1] * geom->b[2] + frac[2] * geom->c[2];
    return isfinite(delta[0]) && isfinite(delta[1]) && isfinite(delta[2]) ? 0 : -1;
}

static int indices_ok(int n_pos, int n_index, const int *index, unsigned char *mark,
                      unsigned char bit, int *duplicates) {
    for (int item = 0; item < n_index; ++item) {
        const int atom = index[item];
        if (atom < 0 || atom >= n_pos || (mark[atom] & bit) != 0) {
            return -1;
        }
        if ((mark[atom] & 1u) != 0 && bit != 1u) {
            *duplicates += 1;
        }
        mark[atom] = (unsigned char)(mark[atom] | bit);
    }
    return 0;
}

static int outputs_overlap(size_t bin_bytes, double *radius, double *gr, double *coordination,
                           double *counts) {
    if (bytes_overlap(radius, bin_bytes, gr, bin_bytes) ||
        bytes_overlap(radius, bin_bytes, coordination, bin_bytes) ||
        bytes_overlap(gr, bin_bytes, coordination, bin_bytes)) {
        return 1;
    }
    if (counts != NULL && (bytes_overlap(counts, bin_bytes, radius, bin_bytes) ||
                           bytes_overlap(counts, bin_bytes, gr, bin_bytes) ||
                           bytes_overlap(counts, bin_bytes, coordination, bin_bytes))) {
        return 1;
    }
    return 0;
}

static int input_overlaps_output(const void *input, size_t input_bytes, size_t bin_bytes,
                                 double *radius, double *gr, double *coordination,
                                 double *counts) {
    if (bytes_overlap(input, input_bytes, radius, bin_bytes) ||
        bytes_overlap(input, input_bytes, gr, bin_bytes) ||
        bytes_overlap(input, input_bytes, coordination, bin_bytes)) {
        return 1;
    }
    return counts != NULL && bytes_overlap(input, input_bytes, counts, bin_bytes);
}

int cpmdc_rdf(int n_pos, const double *positions, int n_center, const int *center, int n_other,
              const int *other, const double *cell, double volume, double cutoff, int n_bins,
              double *radius, double *gr, double *coordination, double *counts) {
    if (!count_ok(n_pos) || n_center < 1 || n_center > n_pos || n_bins < 1 || n_bins > k_max_bins) {
        return -1;
    }
    if (positions == NULL || center == NULL || radius == NULL || gr == NULL || coordination == NULL) {
        return -1;
    }
    if (other != NULL && (n_other < 1 || n_other > n_pos)) {
        return -1;
    }
    if (!isfinite(cutoff) || !(cutoff > 0.0)) {
        return -1;
    }
    const double dr = cutoff / (double)n_bins;
    const double delrinv = (double)n_bins / cutoff;
    if (!isfinite(dr) || !(dr > 0.0) || !isfinite(delrinv)) {
        return -1;
    }

    struct cell_geom geom = {0};
    double volume_use = volume;
    if (cell != NULL) {
        if (finite_span(cell, 9) != 0 || cell_setup(cell, &geom) != 0) {
            return -1;
        }
        if (!(geom.min_height >= cutoff * 2.0) || !isfinite(geom.volume) || !(geom.volume > 0.0)) {
            return -1;
        }
        volume_use = geom.volume;
    } else if (!isfinite(volume) || !(volume > 0.0)) {
        return -1;
    }

    size_t bin_bytes = 0;
    size_t position_bytes = 0;
    size_t center_bytes = 0;
    size_t other_bytes = 0;
    if (span_bytes((size_t)n_bins, sizeof(double), &bin_bytes) != 0 ||
        span_bytes((size_t)n_pos, 3u * sizeof(double), &position_bytes) != 0 ||
        span_bytes((size_t)n_center, sizeof(int), &center_bytes) != 0) {
        return -1;
    }
    if (other != NULL && span_bytes((size_t)n_other, sizeof(int), &other_bytes) != 0) {
        return -1;
    }
    if (outputs_overlap(bin_bytes, radius, gr, coordination, counts) ||
        input_overlaps_output(positions, position_bytes, bin_bytes, radius, gr, coordination,
                              counts) ||
        input_overlaps_output(center, center_bytes, bin_bytes, radius, gr, coordination, counts)) {
        return -1;
    }
    if (other != NULL &&
        input_overlaps_output(other, other_bytes, bin_bytes, radius, gr, coordination, counts)) {
        return -1;
    }
    if (cell != NULL &&
        input_overlaps_output(cell, 9u * sizeof(double), bin_bytes, radius, gr, coordination,
                              counts)) {
        return -1;
    }

    unsigned char *mark = calloc((size_t)n_pos, 1u);
    if (mark == NULL) {
        return -1;
    }
    int duplicates = 0;
    if (indices_ok(n_pos, n_center, center, mark, 1u, &duplicates) != 0) {
        free(mark);
        return -1;
    }
    const int *other_use = center;
    int n_other_use = n_center;
    if (other == NULL) {
        duplicates = n_center;
    } else {
        other_use = other;
        n_other_use = n_other;
        if (indices_ok(n_pos, n_other, other, mark, 2u, &duplicates) != 0) {
            free(mark);
            return -1;
        }
    }
    free(mark);

    for (int item = 0; item < n_center; ++item) {
        if (finite_span(positions + 3 * center[item], 3) != 0) {
            return -1;
        }
    }
    if (other != NULL) {
        for (int item = 0; item < n_other; ++item) {
            if (finite_span(positions + 3 * other[item], 3) != 0) {
                return -1;
            }
        }
    }

    double *hist = calloc((size_t)n_bins, sizeof(double));
    double *out_radius = malloc(bin_bytes);
    double *out_gr = malloc(bin_bytes);
    double *out_coord = malloc(bin_bytes);
    if (hist == NULL || out_radius == NULL || out_gr == NULL || out_coord == NULL) {
        free(hist);
        free(out_radius);
        free(out_gr);
        free(out_coord);
        return -1;
    }

    for (int ic = 0; ic < n_center; ++ic) {
        const double *origin = positions + 3 * center[ic];
        for (int jc = 0; jc < n_other_use; ++jc) {
            const int other_index = other_use[jc];
            if (center[ic] == other_index) {
                continue;
            }
            const double *image = positions + 3 * other_index;
            double delta[3];
            if (cell != NULL) {
                if (minimum_image(&geom, origin, image, delta) != 0) {
                    free(hist);
                    free(out_radius);
                    free(out_gr);
                    free(out_coord);
                    return -1;
                }
            } else {
                delta[0] = image[0] - origin[0];
                delta[1] = image[1] - origin[1];
                delta[2] = image[2] - origin[2];
            }
            const double distance =
                rgsafemath_hypot_certified(delta[0], rgsafemath_hypot_certified(delta[1], delta[2]));
            if (!isfinite(distance)) {
                free(hist);
                free(out_radius);
                free(out_gr);
                free(out_coord);
                return -1;
            }
            if (!(distance < cutoff)) {
                continue;
            }
            const double scaled = distance * delrinv;
            if (!isfinite(scaled) || !(scaled >= 0.0) || !(scaled < (double)n_bins)) {
                continue;
            }
            hist[(int)scaled] += 1.0;
        }
    }

    const double pi = rgsafemath_acos_certified(-1.0);
    const double n_center_real = (double)n_center;
    const double normfac = (double)n_other_use - (double)duplicates / n_center_real;
    int finite = isfinite(pi) && isfinite(volume_use) && isfinite(normfac) && normfac >= 0.0;
    double running = 0.0;
    for (int bin = 0; finite && bin < n_bins; ++bin) {
        const double rlower = (double)bin * dr;
        const double rupper = rlower + dr;
        const double shell =
            (4.0 / 3.0) * pi * (rupper * rupper * rupper - rlower * rlower * rlower);
        const double vfrac = shell / volume_use;
        const double denom = vfrac * normfac * n_center_real;
        double distribution = 0.0;
        if (denom != 0.0) {
            distribution = hist[bin] / denom;
        }
        running += hist[bin] / n_center_real;
        const double center_radius = ((double)bin + 0.5) * dr;
        if (!isfinite(distribution) || !isfinite(running) || !isfinite(center_radius) ||
            !isfinite(hist[bin])) {
            finite = 0;
            break;
        }
        out_radius[bin] = center_radius;
        out_gr[bin] = distribution;
        out_coord[bin] = running;
    }
    if (!finite) {
        free(hist);
        free(out_radius);
        free(out_gr);
        free(out_coord);
        return -1;
    }
    memcpy(radius, out_radius, bin_bytes);
    memcpy(gr, out_gr, bin_bytes);
    memcpy(coordination, out_coord, bin_bytes);
    if (counts != NULL) {
        memcpy(counts, hist, bin_bytes);
    }
    free(hist);
    free(out_radius);
    free(out_gr);
    free(out_coord);
    return 0;
}
