#include "cpmdc_d3.h"

#include "cpmdc_d3_data.h"

#include <limits.h>
#include <math.h>
#include <rgsafemath.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

enum { k_max_index = 100, k_max_images = 100000, k_ref_stride = 5 };

static const double k_angstrom_to_bohr = 1.8897261259077824;
static const double k_cn = 16.0;
static const double k_cn_r2 = 1e-12;
static const double k_pair_r2 = 1e-14;

struct d3_buf {
    int *slot;
    double *rcov;
    double *qq;
    double *images;
    double *cn;
    double *weight;
    double *gweight;
    double *dedcn;
    double *grad;
};

struct d3_work {
    int n;
    int nimg;
    const double *xyz;
    double cutoff;
    double width;
    double s6;
    double s8;
    double a1;
    double a2;
    double energy;
    double sigma[9];
    struct d3_buf buf;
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

static void buf_free(struct d3_buf *buf) {
    free(buf->slot);
    free(buf->rcov);
    free(buf->qq);
    free(buf->images);
    free(buf->cn);
    free(buf->weight);
    free(buf->gweight);
    free(buf->dedcn);
    free(buf->grad);
    memset(buf, 0, sizeof(*buf));
}

static int slot_of(int atomic_number) {
    for (int slot = 0; slot < 4; ++slot) {
        if (cpmdc_d3_z[slot] == atomic_number) {
            return slot;
        }
    }
    return -1;
}

static double c6_of(int slot_i, int ref_i, int slot_j, int ref_j) {
    const int stride = cpmdc_d3_nref[slot_j];
    return cpmdc_d3_c6[cpmdc_d3_c6_off[slot_i][slot_j] + ref_i * stride + ref_j];
}

static double cell_det(const double *cell) {
    return cell[0] * (cell[4] * cell[8] - cell[5] * cell[7]) -
           cell[1] * (cell[3] * cell[8] - cell[5] * cell[6]) +
           cell[2] * (cell[3] * cell[7] - cell[4] * cell[6]);
}

static double face_norm(const double *cell, int axis) {
    const double *a = cell + 3 * ((axis + 1) % 3);
    const double *b = cell + 3 * ((axis + 2) % 3);
    const double cross_vec[3] = {
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    };
    return rgsafemath_blue_norm2(cross_vec, 3u);
}

static int build_images(const double *cell, double cutoff, struct d3_buf *buf, int *nimg) {
    if (cell == NULL) {
        buf->images = calloc(3, sizeof(double));
        if (buf->images == NULL) {
            return -1;
        }
        *nimg = 1;
        return 0;
    }
    const double volume = fabs(cell_det(cell));
    if (!(volume > 0.0) || !isfinite(volume)) {
        return -1;
    }
    int nmax[3];
    long long count = 1;
    for (int axis = 0; axis < 3; ++axis) {
        const double height = volume / face_norm(cell, axis);
        if (!(height > 0.0) || !isfinite(height)) {
            return -1;
        }
        const double ratio = cutoff / height;
        if (!isfinite(ratio) || ratio > (double)k_max_index) {
            return -1;
        }
        nmax[axis] = (int)ceil(ratio) + 1;
        if (nmax[axis] > k_max_index) {
            return -1;
        }
        count *= (long long)(2 * nmax[axis] + 1);
        if (count > k_max_images) {
            return -1;
        }
    }
    buf->images = malloc((size_t)count * 3u * sizeof(double));
    if (buf->images == NULL) {
        return -1;
    }
    int image = 0;
    for (int ia = -nmax[0]; ia <= nmax[0]; ++ia) {
        for (int ib = -nmax[1]; ib <= nmax[1]; ++ib) {
            for (int ic = -nmax[2]; ic <= nmax[2]; ++ic) {
                double *out = buf->images + (size_t)image * 3u;
                for (int axis = 0; axis < 3; ++axis) {
                    out[axis] = (double)ia * cell[axis] + (double)ib * cell[3 + axis] +
                                (double)ic * cell[6 + axis];
                }
                image += 1;
            }
        }
    }
    *nimg = image;
    return 0;
}

static void pair_vector(const struct d3_work *work, int i, int j, int image, double *vec,
                        double *r2) {
    const double *shift = work->buf.images + (size_t)image * 3u;
    double sum = 0.0;
    for (int axis = 0; axis < 3; ++axis) {
        vec[axis] = work->xyz[3 * i + axis] - (work->xyz[3 * j + axis] + shift[axis]);
        sum += vec[axis] * vec[axis];
    }
    *r2 = sum;
}

static void switch_weight(double r, double cutoff, double width, double *sw, double *dswdr) {
    if (!(width > 0.0) || !(width < cutoff) || r <= cutoff - width) {
        *sw = 1.0;
        *dswdr = 0.0;
        return;
    }
    if (r >= cutoff) {
        *sw = 0.0;
        *dswdr = 0.0;
        return;
    }
    const double x = (cutoff - r) / width;
    *sw = x * x * x * (10.0 + x * (-15.0 + 6.0 * x));
    *dswdr = -30.0 * x * x * (1.0 - x) * (1.0 - x) / width;
}

static int coordination(struct d3_work *work) {
    const double cut2 = work->cutoff * work->cutoff;
    for (int atom = 0; atom < work->n; ++atom) {
        work->buf.cn[atom] = 0.0;
    }
    for (int i = 0; i < work->n; ++i) {
        for (int j = 0; j <= i; ++j) {
            const double rcsum = work->buf.rcov[i] + work->buf.rcov[j];
            for (int image = 0; image < work->nimg; ++image) {
                double r2 = 0.0;
                const double *shift = work->buf.images + (size_t)image * 3u;
                for (int axis = 0; axis < 3; ++axis) {
                    const double delta =
                        work->xyz[3 * i + axis] - (work->xyz[3 * j + axis] + shift[axis]);
                    r2 += delta * delta;
                }
                if (r2 > cut2 || r2 < k_cn_r2) {
                    continue;
                }
                const double r = sqrt(r2);
                const double cf = rgsafemath_sigmoid_certified(k_cn * (rcsum / r - 1.0));
                work->buf.cn[i] += cf;
                if (i != j) {
                    work->buf.cn[j] += cf;
                }
            }
        }
    }
    for (int atom = 0; atom < work->n; ++atom) {
        if (!isfinite(work->buf.cn[atom])) {
            return -1;
        }
        const int slot = work->buf.slot[atom];
        const int nref = cpmdc_d3_nref[slot];
        const double *refs = cpmdc_d3_cn + cpmdc_d3_cn_off[slot];
        double dcn[k_ref_stride];
        double dmin = INFINITY;
        for (int ref = 0; ref < nref; ++ref) {
            dcn[ref] = refs[ref] - work->buf.cn[atom];
            const double d2 = dcn[ref] * dcn[ref];
            if (d2 < dmin) {
                dmin = d2;
            }
        }
        double sum = 0.0;
        double u[k_ref_stride];
        for (int ref = 0; ref < nref; ++ref) {
            u[ref] = rgsafemath_exp_certified(-4.0 * (dcn[ref] * dcn[ref] - dmin));
            sum += u[ref];
        }
        if (!(sum > 0.0) || !isfinite(sum)) {
            return -1;
        }
        double *weight = work->buf.weight + (size_t)atom * k_ref_stride;
        double *gweight = work->buf.gweight + (size_t)atom * k_ref_stride;
        double dot = 0.0;
        for (int ref = 0; ref < nref; ++ref) {
            weight[ref] = u[ref] / sum;
            const double slope = 8.0 * dcn[ref];
            gweight[ref] = slope;
            dot += weight[ref] * slope;
        }
        for (int ref = 0; ref < nref; ++ref) {
            gweight[ref] = weight[ref] * (gweight[ref] - dot);
            if (!isfinite(weight[ref]) || !isfinite(gweight[ref])) {
                return -1;
            }
        }
    }
    return 0;
}

static void add_outer(double *sigma, const double *left, const double *right, double scale) {
    for (int row = 0; row < 3; ++row) {
        for (int col = 0; col < 3; ++col) {
            sigma[3 * row + col] += scale * left[row] * right[col];
        }
    }
}

static int pair_energy(struct d3_work *work) {
    const double cut2 = work->cutoff * work->cutoff;
    const int n3 = work->n * 3;
    work->energy = 0.0;
    memset(work->sigma, 0, sizeof(work->sigma));
    memset(work->buf.grad, 0, (size_t)n3 * sizeof(double));
    memset(work->buf.dedcn, 0, (size_t)work->n * sizeof(double));
    for (int i = 0; i < work->n; ++i) {
        for (int j = 0; j <= i; ++j) {
            const int slot_i = work->buf.slot[i];
            const int slot_j = work->buf.slot[j];
            const double *wi = work->buf.weight + (size_t)i * k_ref_stride;
            const double *wj = work->buf.weight + (size_t)j * k_ref_stride;
            const double *gi = work->buf.gweight + (size_t)i * k_ref_stride;
            const double *gj = work->buf.gweight + (size_t)j * k_ref_stride;
            double c6 = 0.0;
            double dci = 0.0;
            double dcj = 0.0;
            for (int ref_i = 0; ref_i < cpmdc_d3_nref[slot_i]; ++ref_i) {
                for (int ref_j = 0; ref_j < cpmdc_d3_nref[slot_j]; ++ref_j) {
                    const double ref = c6_of(slot_i, ref_i, slot_j, ref_j);
                    c6 += wi[ref_i] * wj[ref_j] * ref;
                    dci += gi[ref_i] * wj[ref_j] * ref;
                    dcj += wi[ref_i] * gj[ref_j] * ref;
                }
            }
            const double rrij = 3.0 * work->buf.qq[i] * work->buf.qq[j];
            const double r0 = work->a1 * sqrt(rrij) + work->a2;
            const double r02 = r0 * r0;
            const double r06 = r02 * r02 * r02;
            if (!isfinite(c6) || !isfinite(dci) || !isfinite(dcj) || !isfinite(r06)) {
                return -1;
            }
            for (int image = 0; image < work->nimg; ++image) {
                double vec[3];
                double r2 = 0.0;
                pair_vector(work, i, j, image, vec, &r2);
                if (r2 > cut2 || r2 < k_pair_r2) {
                    continue;
                }
                const double r = sqrt(r2);
                double sw = 0.0;
                double dswdr = 0.0;
                switch_weight(r, work->cutoff, work->width, &sw, &dswdr);
                const double r4 = r2 * r2;
                const double r6 = r4 * r2;
                const double r8 = r4 * r4;
                const double denom6 = r6 + r06;
                const double denom8 = r8 + r06 * r02;
                if (!(denom6 > 0.0) || !(denom8 > 0.0)) {
                    return -1;
                }
                const double t6 = 1.0 / denom6;
                const double t8 = 1.0 / denom8;
                const double edisp0 = work->s6 * t6 + work->s8 * rrij * t8;
                const double edisp = sw * edisp0;
                const double half = i == j ? 0.5 : 1.0;
                work->energy += -c6 * edisp * half;
                const double d6 = -6.0 * r4 * t6 * t6;
                const double d8 = -8.0 * r6 * t8 * t8;
                const double gdisp = sw * (work->s6 * d6 + work->s8 * rrij * d8) + dswdr * edisp0 / r;
                double dG[3];
                for (int axis = 0; axis < 3; ++axis) {
                    dG[axis] = -c6 * gdisp * vec[axis];
                }
                if (i != j) {
                    for (int axis = 0; axis < 3; ++axis) {
                        work->buf.grad[3 * i + axis] += dG[axis];
                        work->buf.grad[3 * j + axis] -= dG[axis];
                    }
                    add_outer(work->sigma, dG, vec, 1.0);
                    work->buf.dedcn[i] += -dci * edisp;
                    work->buf.dedcn[j] += -dcj * edisp;
                } else {
                    add_outer(work->sigma, dG, vec, 0.5);
                    work->buf.dedcn[i] += -dci * edisp;
                }
            }
        }
    }
    return isfinite(work->energy) ? 0 : -1;
}

static int cn_forces(struct d3_work *work) {
    const double cut2 = work->cutoff * work->cutoff;
    for (int i = 0; i < work->n; ++i) {
        for (int j = 0; j <= i; ++j) {
            const double rcsum = work->buf.rcov[i] + work->buf.rcov[j];
            for (int image = 0; image < work->nimg; ++image) {
                double vec[3];
                double r2 = 0.0;
                pair_vector(work, i, j, image, vec, &r2);
                if (r2 > cut2 || r2 < k_cn_r2) {
                    continue;
                }
                const double r = sqrt(r2);
                const double cf = rgsafemath_sigmoid_certified(k_cn * (rcsum / r - 1.0));
                const double dcf = -cf * (1.0 - cf) * k_cn * rcsum / r2;
                double countd[3];
                for (int axis = 0; axis < 3; ++axis) {
                    countd[axis] = dcf * vec[axis] / r;
                }
                const double factor =
                    i == j ? work->buf.dedcn[i] : work->buf.dedcn[i] + work->buf.dedcn[j];
                for (int axis = 0; axis < 3; ++axis) {
                    work->buf.grad[3 * i + axis] += countd[axis] * factor;
                }
                if (i != j) {
                    for (int axis = 0; axis < 3; ++axis) {
                        work->buf.grad[3 * j + axis] -= countd[axis] * factor;
                    }
                }
                add_outer(work->sigma, vec, countd, factor);
            }
        }
    }
    return 0;
}

static int results_finite(const struct d3_work *work) {
    if (!isfinite(work->energy) || finite_span(work->sigma, 9) != 0) {
        return -1;
    }
    return finite_span(work->buf.grad, (size_t)work->n * 3u);
}

int cpmdc_d3_bj_pbe(cpmdc_d3_bj *out) {
    if (out == NULL) {
        return -1;
    }
    out->s6 = 1.0;
    out->s8 = 0.7875;
    out->a1 = 0.4289;
    out->a2 = 4.4407;
    return 0;
}

int cpmdc_d3_bj_pbe0(cpmdc_d3_bj *out) {
    if (out == NULL) {
        return -1;
    }
    out->s6 = 1.0;
    out->s8 = 1.2177;
    out->a1 = 0.4145;
    out->a2 = 4.8593;
    return 0;
}

int cpmdc_d3_evaluate(int n, const double *positions_bohr, const int *atomic_numbers,
                      const double *cell_bohr, double cutoff_bohr, double width_bohr,
                      const cpmdc_d3_bj *damp, double *energy_hartree,
                      double *forces_hartree_per_bohr, double *virial_hartree) {
    if (!count_ok(n) || positions_bohr == NULL || atomic_numbers == NULL || damp == NULL ||
        energy_hartree == NULL || !isfinite(cutoff_bohr) || !(cutoff_bohr > 0.0) ||
        !isfinite(width_bohr) || width_bohr < 0.0 || !isfinite(damp->s6) || !isfinite(damp->s8) ||
        !isfinite(damp->a1) || !isfinite(damp->a2)) {
        return -1;
    }
    if (finite_span(positions_bohr, (size_t)n * 3u) != 0) {
        return -1;
    }
    if (cell_bohr != NULL && finite_span(cell_bohr, 9) != 0) {
        return -1;
    }
    const size_t pos_bytes = (size_t)n * 3u * sizeof(double);
    const size_t z_bytes = (size_t)n * sizeof(int);
    const size_t cell_bytes = cell_bohr == NULL ? 0u : 9u * sizeof(double);
    const size_t force_bytes = forces_hartree_per_bohr == NULL ? 0u : pos_bytes;
    const size_t virial_bytes = virial_hartree == NULL ? 0u : 9u * sizeof(double);
    const size_t energy_bytes = sizeof(double);
    const size_t damp_bytes = sizeof(*damp);
    const void *outputs[3] = {energy_hartree, forces_hartree_per_bohr, virial_hartree};
    const size_t output_bytes[3] = {energy_bytes, force_bytes, virial_bytes};
    for (int left = 0; left < 3; ++left) {
        for (int right = left + 1; right < 3; ++right) {
            if (bytes_overlap(outputs[left], output_bytes[left], outputs[right],
                              output_bytes[right])) {
                return -1;
            }
        }
        if (bytes_overlap(outputs[left], output_bytes[left], positions_bohr, pos_bytes) ||
            bytes_overlap(outputs[left], output_bytes[left], atomic_numbers, z_bytes) ||
            bytes_overlap(outputs[left], output_bytes[left], cell_bohr, cell_bytes) ||
            bytes_overlap(outputs[left], output_bytes[left], damp, damp_bytes)) {
            return -1;
        }
    }
    struct d3_work work;
    memset(&work, 0, sizeof(work));
    work.n = n;
    work.xyz = positions_bohr;
    work.cutoff = cutoff_bohr;
    work.width = width_bohr;
    work.s6 = damp->s6;
    work.s8 = damp->s8;
    work.a1 = damp->a1;
    work.a2 = damp->a2;
    work.buf.slot = malloc((size_t)n * sizeof(int));
    work.buf.rcov = malloc((size_t)n * sizeof(double));
    work.buf.qq = malloc((size_t)n * sizeof(double));
    work.buf.cn = calloc((size_t)n, sizeof(double));
    work.buf.weight = calloc((size_t)n * k_ref_stride, sizeof(double));
    work.buf.gweight = calloc((size_t)n * k_ref_stride, sizeof(double));
    work.buf.dedcn = calloc((size_t)n, sizeof(double));
    work.buf.grad = calloc((size_t)n * 3u, sizeof(double));
    if (work.buf.slot == NULL || work.buf.rcov == NULL || work.buf.qq == NULL ||
        work.buf.cn == NULL || work.buf.weight == NULL || work.buf.gweight == NULL ||
        work.buf.dedcn == NULL || work.buf.grad == NULL) {
        buf_free(&work.buf);
        return -1;
    }
    for (int atom = 0; atom < n; ++atom) {
        const int slot = slot_of(atomic_numbers[atom]);
        if (slot < 0) {
            buf_free(&work.buf);
            return -1;
        }
        work.buf.slot[atom] = slot;
        const double atomic_number = (double)cpmdc_d3_z[slot];
        work.buf.rcov[atom] = (4.0 / 3.0) * cpmdc_d3_angstrom[slot] * k_angstrom_to_bohr;
        work.buf.qq[atom] = sqrt(0.5 * cpmdc_d3_r4r2[slot] * sqrt(atomic_number));
        if (!isfinite(work.buf.rcov[atom]) || !isfinite(work.buf.qq[atom])) {
            buf_free(&work.buf);
            return -1;
        }
    }
    if (build_images(cell_bohr, cutoff_bohr, &work.buf, &work.nimg) != 0 ||
        coordination(&work) != 0 || pair_energy(&work) != 0 || cn_forces(&work) != 0 ||
        results_finite(&work) != 0) {
        buf_free(&work.buf);
        return -1;
    }
    *energy_hartree = work.energy;
    if (forces_hartree_per_bohr != NULL) {
        for (int i = 0; i < n * 3; ++i) {
            forces_hartree_per_bohr[i] = -work.buf.grad[i];
        }
    }
    if (virial_hartree != NULL) {
        for (int i = 0; i < 9; ++i) {
            virial_hartree[i] = -work.sigma[i];
        }
    }
    buf_free(&work.buf);
    return 0;
}
