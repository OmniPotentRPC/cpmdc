#include "cpmdc_nlist.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int g_failed = 0;

static void fail(const char *message) {
    fprintf(stderr, "nlist: %s\n", message);
    g_failed = 1;
}

static void pack_out(unsigned char *dst, const int *index_i, const int *index_j, const int *shift,
                     const double *dist2, size_t ii, size_t jj, size_t sh, size_t d2) {
    memcpy(dst, index_i, ii);
    memcpy(dst + ii, index_j, jj);
    memcpy(dst + ii + jj, shift, sh);
    memcpy(dst + ii + jj + sh, dist2, d2);
}

static int reject_cell(const double *x, const double *cell) {
    int index_i[4], index_j[4], shift[12], npairs = 7;
    double dist2[4];
    unsigned char before[sizeof(index_i) + sizeof(index_j) + sizeof(shift) + sizeof(dist2)];
    unsigned char after[sizeof(before)];
    memset(index_i, 0x5a, sizeof(index_i));
    memset(index_j, 0x5a, sizeof(index_j));
    memset(shift, 0x5a, sizeof(shift));
    memset(dist2, 0x5a, sizeof(dist2));
    pack_out(before, index_i, index_j, shift, dist2, sizeof(index_i), sizeof(index_j),
             sizeof(shift), sizeof(dist2));
    int status = cpmdc_nlist_pairs(2, x, cell, 1.0, 1, index_i, index_j, shift, dist2, 4, &npairs);
    pack_out(after, index_i, index_j, shift, dist2, sizeof(index_i), sizeof(index_j), sizeof(shift),
             sizeof(dist2));
    if (status != -1 || npairs != 7 || memcmp(before, after, sizeof(before)) != 0) {
        return -1;
    }
    npairs = 7;
    return cpmdc_nlist_pairs(2, x, cell, 1.0, 1, NULL, NULL, NULL, NULL, -3, &npairs) == -1 &&
                   npairs == 7
               ? 0
               : -1;
}

static int negative_diagonal_rejected(void) {
    const double x[6] = {0.2, 0.0, 0.0, 9.4, 0.0, 0.0};
    const double near[9] = {-10.0, 1e-14, 0.0, 0.0, 10.0, 0.0, 0.0, 0.0, 10.0};
    const double exact[9] = {-10.0, 0.0, 0.0, 0.0, 10.0, 0.0, 0.0, 0.0, 10.0};
    const double y[6] = {0.2, 0.0, 0.0, 3.5, 0.1, 0.0};
    const double restricted[9] = {-4.0, 0.0, 0.0, 1e-14, 5.0, 0.0, 0.0, 0.0, 6.0};
    if (reject_cell(x, near) != 0 || reject_cell(x, exact) != 0 ||
        reject_cell(y, restricted) != 0) {
        fail("negative diagonal wrote");
        return -1;
    }
    return 0;
}

typedef struct {
    int i;
    int j;
    int shift[3];
    double dist2;
} pair_row;

static int pair_row_cmp(const void *left, const void *right) {
    const pair_row *a = left;
    const pair_row *b = right;
    if (a->i != b->i) {
        return (a->i > b->i) - (a->i < b->i);
    }
    if (a->j != b->j) {
        return (a->j > b->j) - (a->j < b->j);
    }
    for (int axis = 0; axis < 3; ++axis) {
        if (a->shift[axis] != b->shift[axis]) {
            return (a->shift[axis] > b->shift[axis]) - (a->shift[axis] < b->shift[axis]);
        }
    }
    return 0;
}

static int keep_image(int half, int i, int j, const int shift[3]) {
    if (i == j && shift[0] == 0 && shift[1] == 0 && shift[2] == 0) {
        return 0;
    }
    if (half == 0 || i != j) {
        return half == 0 || i < j;
    }
    for (int axis = 0; axis < 3; ++axis) {
        if (shift[axis] != 0) {
            return shift[axis] < 0;
        }
    }
    return 1;
}

static int sheared_matches_brute(void) {
    const double cell[9] = {3.0, 0.0, 0.0, 1.2, 2.6, 0.0, -0.3, 0.5, 3.2};
    const double frac[3][3] = {{0.12, 0.18, 0.22}, {0.88, 0.30, 0.16}, {0.40, 0.72, 0.81}};
    double x[9];
    for (int point = 0; point < 3; ++point) {
        for (int axis = 0; axis < 3; ++axis) {
            x[3 * point + axis] = frac[point][0] * cell[axis] + frac[point][1] * cell[3 + axis] +
                                  frac[point][2] * cell[6 + axis];
        }
    }
    pair_row *brute = calloc(64, sizeof(pair_row));
    pair_row *lib = calloc(64, sizeof(pair_row));
    int *index_i = calloc(64, sizeof(int));
    int *index_j = calloc(64, sizeof(int));
    int *shift = calloc(64 * 3u, sizeof(int));
    double *dist2 = calloc(64, sizeof(double));
    int status = -1;
    if (brute == NULL || lib == NULL || index_i == NULL || index_j == NULL || shift == NULL ||
        dist2 == NULL) {
        fail("shear alloc");
        goto done;
    }
    const double cutoff = 2.8;
    const double cut2 = cutoff * cutoff;
    for (int half = 0; half <= 1; ++half) {
        int got = -1;
        size_t n_brute = 0;
        int nonzero = 0;
        if (cpmdc_nlist_pairs(3, x, cell, cutoff, half, NULL, NULL, NULL, NULL, -3, &got) != 0 ||
            got < 1 || got > 64) {
            fail("shear fill");
            goto done;
        }
        int cap = got;
        if (cpmdc_nlist_pairs(3, x, cell, cutoff, half, index_i, index_j, shift, dist2, cap,
                              &got) != 0) {
            fail("shear fill");
            goto done;
        }
        for (int row = 0; row < got; ++row) {
            lib[row].i = index_i[row];
            lib[row].j = index_j[row];
            lib[row].shift[0] = shift[3 * row];
            lib[row].shift[1] = shift[3 * row + 1];
            lib[row].shift[2] = shift[3 * row + 2];
            lib[row].dist2 = dist2[row];
        }
        for (int na = -4; na <= 4; ++na) {
            for (int nb = -4; nb <= 4; ++nb) {
                for (int nc = -4; nc <= 4; ++nc) {
                    const int image[3] = {na, nb, nc};
                    for (int i = 0; i < 3; ++i) {
                        for (int j = 0; j < 3; ++j) {
                            double r2 = 0.0;
                            if (!keep_image(half, i, j, image)) {
                                continue;
                            }
                            for (int axis = 0; axis < 3; ++axis) {
                                double delta = x[3 * j + axis] - x[3 * i + axis];
                                delta += (double)image[0] * cell[axis];
                                delta += (double)image[1] * cell[3 + axis];
                                delta += (double)image[2] * cell[6 + axis];
                                r2 += delta * delta;
                            }
                            if (!(r2 < cut2) || n_brute >= 64) {
                                continue;
                            }
                            brute[n_brute].i = i;
                            brute[n_brute].j = j;
                            brute[n_brute].shift[0] = image[0];
                            brute[n_brute].shift[1] = image[1];
                            brute[n_brute].shift[2] = image[2];
                            brute[n_brute].dist2 = r2;
                            n_brute += 1;
                        }
                    }
                }
            }
        }
        printf("nlist-shear half=%d lib=%d brute=%zu\n", half, got, n_brute);
        int bad = (size_t)got != n_brute;
        if (!bad) {
            qsort(lib, (size_t)got, sizeof(pair_row), pair_row_cmp);
            qsort(brute, n_brute, sizeof(pair_row), pair_row_cmp);
            for (int row = 0; row < got; ++row) {
                bad |= lib[row].i != brute[row].i || lib[row].j != brute[row].j ||
                       lib[row].shift[0] != brute[row].shift[0] ||
                       lib[row].shift[1] != brute[row].shift[1] ||
                       lib[row].shift[2] != brute[row].shift[2] ||
                       fabs(lib[row].dist2 - brute[row].dist2) > 1e-9;
                nonzero |= lib[row].shift[0] || lib[row].shift[1] || lib[row].shift[2];
            }
        }
        if (bad || !nonzero) {
            fail("shear rows");
            goto done;
        }
    }
    status = 0;
done:
    free(brute);
    free(lib);
    free(index_i);
    free(index_j);
    free(shift);
    free(dist2);
    return status;
}

static int basic_rows_and_guards(void) {
    const double x[6] = {0.2, 0.0, 0.0, 9.4, 0.0, 0.0};
    const double cell[9] = {10.0, 0.0, 0.0, 0.0, 10.0, 0.0, 0.0, 0.0, 10.0};
    int index_i[4], index_j[4], shift[12], npairs = -1;
    double dist2[4];
    if (cpmdc_nlist_pairs(2, x, cell, 1.0, 1, NULL, NULL, NULL, NULL, -3, &npairs) != 0 ||
        npairs != 1 ||
        cpmdc_nlist_pairs(2, x, cell, 1.0, 1, index_i, index_j, shift, dist2, 4, &npairs) != 0 ||
        npairs != 1 || index_i[0] != 0 || index_j[0] != 1 || shift[0] != -1 || shift[1] != 0 ||
        shift[2] != 0 || fabs(dist2[0] - 0.64) > 1e-12) {
        fail("periodic row");
        return -1;
    }
    const double open_x[6] = {0.0, 0.0, 0.0, 0.5, 0.0, 0.0};
    if (cpmdc_nlist_pairs(2, open_x, NULL, 1.0, 1, index_i, index_j, shift, dist2, 2, &npairs) !=
            0 ||
        npairs != 1 || index_i[0] != 0 || index_j[0] != 1 || shift[0] != 0 || shift[1] != 0 ||
        shift[2] != 0 || fabs(dist2[0] - 0.25) > 1e-15) {
        fail("open row");
        return -1;
    }
    memset(index_i, 0x5a, sizeof(index_i));
    memset(index_j, 0x5a, sizeof(index_j));
    memset(shift, 0x5a, sizeof(shift));
    memset(dist2, 0x5a, sizeof(dist2));
    unsigned char saved[sizeof(index_i) + sizeof(index_j) + sizeof(shift) + sizeof(dist2)];
    unsigned char now[sizeof(saved)];
    pack_out(saved, index_i, index_j, shift, dist2, sizeof(index_i), sizeof(index_j),
             sizeof(shift), sizeof(dist2));
    npairs = 7;
    int bad = 0;
    bad |= cpmdc_nlist_pairs(0, x, cell, 1.0, 1, index_i, index_j, shift, dist2, 4, &npairs) != -1;
    bad |= cpmdc_nlist_pairs(2, NULL, cell, 1.0, 1, index_i, index_j, shift, dist2, 4, &npairs) !=
           -1;
    bad |= cpmdc_nlist_pairs(2, x, cell, 0.0, 1, index_i, index_j, shift, dist2, 4, &npairs) != -1;
    bad |= cpmdc_nlist_pairs(2, x, NULL, 1.0, 0, index_i, index_j, shift, dist2, 4, &npairs) != -1;
    bad |= cpmdc_nlist_pairs(2, x, cell, 1.0, 1, index_i, NULL, shift, dist2, 4, &npairs) != -1;
    bad |= cpmdc_nlist_pairs(2, x, cell, 1.0, 1, index_i, index_j, shift, dist2, 0, &npairs) != -1;
    int overlap[4] = {3, 4, 5, 6};
    int overlap_pairs = 9;
    bad |= cpmdc_nlist_pairs(2, x, cell, 1.0, 1, overlap, overlap, shift, dist2, 4,
                             &overlap_pairs) != -1 ||
           overlap_pairs != 9 || overlap[0] != 3;
    pack_out(now, index_i, index_j, shift, dist2, sizeof(index_i), sizeof(index_j), sizeof(shift),
             sizeof(dist2));
    if (bad || npairs != 7 || memcmp(saved, now, sizeof(saved)) != 0) {
        fail("guard wrote");
        return -1;
    }
    return 0;
}

static int open_more(void) {
    enum { n = 21, slots = 32 };
    double x[n * 3];
    pair_row lib[slots];
    int index_i[slots], index_j[slots], shift[slots * 3], npairs = -1, query_n = -1;
    double dist2[slots];
    const double cutoff = 1.5;
    const double cut2 = cutoff * cutoff;
    for (int i = 0; i < n - 1; ++i) {
        x[3 * i] = (double)i;
        x[3 * i + 1] = x[3 * i + 2] = 0.0;
    }
    x[3 * (n - 1)] = x[3 * (n - 1) + 2] = 0.0;
    x[3 * (n - 1) + 1] = cutoff;
    if (cpmdc_nlist_pairs(n, x, NULL, cutoff, 1, NULL, NULL, NULL, NULL, -3, &query_n) != 0 ||
        cpmdc_nlist_pairs(n, x, NULL, cutoff, 1, index_i, index_j, shift, dist2, slots, &npairs) !=
            0 ||
        query_n != npairs || npairs < 1) {
        fail("open query");
        return -1;
    }
    for (int row = 0; row < npairs; ++row) {
        lib[row] = (pair_row){index_i[row], index_j[row],
                              {shift[3 * row], shift[3 * row + 1], shift[3 * row + 2]},
                              dist2[row]};
    }
    qsort(lib, (size_t)npairs, sizeof(pair_row), pair_row_cmp);
    int cursor = 0;
    int bad = 0;
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            double dx = x[3 * j] - x[3 * i];
            double dy = x[3 * j + 1] - x[3 * i + 1];
            double dz = x[3 * j + 2] - x[3 * i + 2];
            double r2 = dx * dx + dy * dy + dz * dz;
            if (!(r2 < cut2)) {
                continue;
            }
            bad |= cursor >= npairs || lib[cursor].i != i || lib[cursor].j != j ||
                   lib[cursor].shift[0] || lib[cursor].shift[1] || lib[cursor].shift[2] ||
                   fabs(lib[cursor].dist2 - r2) > 1e-9;
            cursor += 1;
        }
    }
    if (bad || cursor != npairs) {
        fail("open rows");
        return -1;
    }
    memset(index_i, 0x5a, sizeof(index_i));
    memset(index_j, 0x5a, sizeof(index_j));
    memset(shift, 0x5a, sizeof(shift));
    memset(dist2, 0x5a, sizeof(dist2));
    unsigned char before[sizeof(index_i) + sizeof(index_j) + sizeof(shift) + sizeof(dist2)];
    unsigned char after[sizeof(before)];
    pack_out(before, index_i, index_j, shift, dist2, sizeof(index_i), sizeof(index_j),
             sizeof(shift), sizeof(dist2));
    const double far[6] = {0.0, 0.0, 0.0, 5.0, 0.0, 0.0};
    int z_n = 4;
    int overlap[slots];
    int overlap_n = 9;
    overlap[0] = 3;
    if (cpmdc_nlist_pairs(2, far, NULL, 1.0, 1, index_i, index_j, shift, dist2, 2, &z_n) != 0 ||
        z_n != 0) {
        fail("open zero");
        return -1;
    }
    npairs = 7;
    bad = cpmdc_nlist_pairs(n, x, NULL, cutoff, 1, index_i, index_j, shift, dist2, 0, &npairs) !=
          -1;
    bad |= cpmdc_nlist_pairs(n, x, NULL, cutoff, 1, overlap, overlap, shift, dist2, slots,
                             &overlap_n) != -1 ||
           overlap_n != 9 || overlap[0] != 3;
    pack_out(after, index_i, index_j, shift, dist2, sizeof(index_i), sizeof(index_j),
             sizeof(shift), sizeof(dist2));
    if (bad || npairs != 7 || memcmp(before, after, sizeof(before)) != 0) {
        fail("open guard");
        return -1;
    }
    printf("nlist-open brute=%d\n", cursor);
    return 0;
}

int main(void) {
    negative_diagonal_rejected();
    sheared_matches_brute();
    basic_rows_and_guards();
    open_more();
    if (g_failed) {
        return 1;
    }
    printf("nlist ok\n");
    return 0;
}
