#include "cpmdc_nlist.h"

#include <limits.h>
#include <linkcell.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static int count_ok(int n) {
    return n >= 1 && n <= INT_MAX / 3;
}

/* Any non-positive diagonal is rejected, including a near-diagonal cell.
 * minimage treats off-diagonals up to 1e-12 times the face widths as
 * orthorhombic and replaces a negative diagonal with its absolute value. */
static int diagonal_nonpositive(const double *cell) {
    return !(cell[0] > 0.0) || !(cell[4] > 0.0) || !(cell[8] > 0.0);
}

static int finite_span(const double *values, size_t count) {
    for (size_t i = 0; i < count; ++i) {
        if (!isfinite(values[i])) {
            return -1;
        }
    }
    return 0;
}

static int bytes_overlap(const void *left, size_t left_n, const void *right, size_t right_n) {
    if (left == NULL || right == NULL || left_n == 0 || right_n == 0) {
        return 0;
    }
    const uintptr_t a = (uintptr_t)left;
    const uintptr_t b = (uintptr_t)right;
    if (left_n > UINTPTR_MAX - a || right_n > UINTPTR_MAX - b) {
        return 1;
    }
    return a < b + right_n && b < a + left_n;
}

static int regions_overlap(int n, const double *x, const double *cell, const int *index_i,
                           const int *index_j, const int *shift, const double *dist2,
                           size_t count) {
    if (count == 0) {
        return 0;
    }
    const size_t index_n = count * sizeof(int);
    const size_t shift_n = count * 3u * sizeof(int);
    const size_t dist_n = count * sizeof(double);
    const size_t x_n = (size_t)n * 3u * sizeof(double);
    const size_t cell_n = cell == NULL ? 0u : 9u * sizeof(double);
    const void *parts[4] = {index_i, index_j, shift, dist2};
    const size_t sizes[4] = {index_n, index_n, shift_n, dist_n};
    for (int i = 0; i < 4; ++i) {
        if (bytes_overlap(parts[i], sizes[i], x, x_n) ||
            bytes_overlap(parts[i], sizes[i], cell, cell_n)) {
            return 1;
        }
        for (int j = i + 1; j < 4; ++j) {
            if (bytes_overlap(parts[i], sizes[i], parts[j], sizes[j])) {
                return 1;
            }
        }
    }
    return 0;
}

static int count_fits(size_t count) {
    return count <= (size_t)INT_MAX && count <= SIZE_MAX / (3u * sizeof(int)) &&
           count <= SIZE_MAX / sizeof(double) && count <= SIZE_MAX / sizeof(lc_pair);
}

static void load_cell(const double *rows, lc_cell *cell) {
    memset(cell, 0, sizeof(*cell));
    cell->ax = rows[0];
    cell->ay = rows[1];
    cell->az = rows[2];
    cell->bx = rows[3];
    cell->by = rows[4];
    cell->bz = rows[5];
    cell->cx = rows[6];
    cell->cy = rows[7];
    cell->cz = rows[8];
}

static int periodic_call(int n, const double *x, const double *cell, double cutoff, int half,
                         int *index_i, int *index_j, int *shift, double *dist2, size_t cap,
                         size_t *got) {
    lc_cell box;
    load_cell(cell, &box);
    return lc_pairs_within(x, (size_t)n, &box, cutoff, NULL, 0.0, half, index_i, index_j, shift,
                           dist2, cap, got);
}

static int fill_periodic(int n, const double *x, const double *cell, double cutoff, int half,
                         int *index_i, int *index_j, int *shift, double *dist2, int capacity,
                         int *npairs) {
    const size_t cap = (size_t)capacity;
    if (regions_overlap(n, x, cell, index_i, index_j, shift, dist2, cap)) {
        return -1;
    }
    size_t got = 0;
    if (periodic_call(n, x, cell, cutoff, half, index_i, index_j, shift, dist2, cap, &got) != 0 ||
        !count_fits(got) || got > cap) {
        return -1;
    }
    *npairs = (int)got;
    return 0;
}

static void copy_rows(const lc_pair *rows, size_t count, int *index_i, int *index_j, int *shift,
                      double *dist2) {
    for (size_t row = 0; row < count; ++row) {
        index_i[row] = rows[row].i;
        index_j[row] = rows[row].j;
        shift[3u * row] = rows[row].shift[0];
        shift[3u * row + 1u] = rows[row].shift[1];
        shift[3u * row + 2u] = rows[row].shift[2];
        dist2[row] = rows[row].dist2;
    }
}

static int fill_open(int n, const double *x, double cutoff, int *index_i, int *index_j, int *shift,
                     double *dist2, int capacity, int *npairs) {
    const size_t cap = (size_t)capacity;
    if (regions_overlap(n, x, NULL, index_i, index_j, shift, dist2, cap)) {
        return -1;
    }
    size_t got = 0;
    if (lc_pairs_open(x, (size_t)n, cutoff, 0.0, NULL, 0, &got) != 0 || !count_fits(got) ||
        got > cap) {
        return -1;
    }
    if (got == 0) {
        lc_pair row;
        size_t wrote = 1;
        /* A null output parks an empty list. Capacity 0 with a non-NULL
         * buffer takes that park and does not store it again. */
        if (lc_pairs_open(x, (size_t)n, cutoff, 0.0, &row, 0, &wrote) != 0 || wrote != 0) {
            return -1;
        }
        *npairs = 0;
        return 0;
    }
    lc_pair *rows = malloc(got * sizeof(lc_pair));
    if (rows == NULL) {
        return -1;
    }
    size_t wrote = 0;
    const int status = lc_pairs_open(x, (size_t)n, cutoff, 0.0, rows, got, &wrote);
    if (status != 0 || wrote != got) {
        free(rows);
        return -1;
    }
    copy_rows(rows, wrote, index_i, index_j, shift, dist2);
    free(rows);
    *npairs = (int)wrote;
    return 0;
}

int cpmdc_nlist_pairs(int n, const double *x, const double *cell, double cutoff, int half,
                      int *index_i, int *index_j, int *shift, double *dist2, int capacity,
                      int *npairs) {
    if (!count_ok(n) || x == NULL || npairs == NULL) {
        return -1;
    }
    if (half != 0 && half != 1) {
        return -1;
    }
    if (cell == NULL && half != 1) {
        return -1;
    }
    if (!isfinite(cutoff) || !(cutoff > 0.0)) {
        return -1;
    }
    if ((size_t)n > SIZE_MAX / (3u * sizeof(double))) {
        return -1;
    }
    if (finite_span(x, (size_t)n * 3u) != 0) {
        return -1;
    }
    if (cell != NULL && finite_span(cell, 9u) != 0) {
        return -1;
    }
    if (cell != NULL && diagonal_nonpositive(cell)) {
        return -1;
    }
    const int query = index_i == NULL && index_j == NULL && shift == NULL && dist2 == NULL;
    const int fill = index_i != NULL && index_j != NULL && shift != NULL && dist2 != NULL;
    if (!query && !fill) {
        return -1;
    }
    if (fill && capacity < 0) {
        return -1;
    }
    if (query) {
        size_t count = 0;
        int status;
        if (cell == NULL) {
            status = lc_pairs_open(x, (size_t)n, cutoff, 0.0, NULL, 0, &count);
        } else {
            status = periodic_call(n, x, cell, cutoff, half, NULL, NULL, NULL, NULL, 0, &count);
        }
        if (status != 0 || !count_fits(count)) {
            return -1;
        }
        *npairs = (int)count;
        return 0;
    }
    if (cell == NULL) {
        return fill_open(n, x, cutoff, index_i, index_j, shift, dist2, capacity, npairs);
    }
    return fill_periodic(n, x, cell, cutoff, half, index_i, index_j, shift, dist2, capacity,
                         npairs);
}
