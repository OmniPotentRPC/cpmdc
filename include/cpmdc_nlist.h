#ifndef CPMDC_NLIST_H
#define CPMDC_NLIST_H

#ifdef __cplusplus
extern "C" {
#endif

/**
 * Cutoff pairs of one point set.
 *
 * n is the point count. x holds 3n coordinates in xyz order, in the
 * caller's length. cell is nine row-major lattice components, the rows
 * of vectors a, b, and c, in that length, or NULL for an open cluster.
 * The origin of the cell is zero. A cell is rejected when any diagonal
 * entry is not positive, whether or not an off-diagonal entry is zero.
 * cutoff is a length in that same unit. half is 0 or 1. On a periodic
 * cell, half 1 keeps one side of (i, j, S) and (j, i, -S). An open
 * cluster requires half 1. Each open row has i < j and shift (0, 0, 0).
 * dist2 is the square of r_j - r_i + S H, and it is strictly below
 * cutoff squared.
 * index_i and index_j hold one index per row. shift holds three
 * integers per row, the lattice steps (na, nb, nc). capacity is the
 * row capacity of those four buffers. npairs receives the row count.
 *
 * Passing NULL for all four row buffers queries npairs. capacity is not
 * read on a query. Passing all four buffers fills them and then writes
 * npairs. The bytes those buffers reserve, sized by capacity, must not
 * overlap each other, x, or cell. A count query or a short buffer on
 * the open path parks its rows and a coordinate copy in the open slot.
 * The next open call on that thread that reaches the pair search
 * releases that slot. A periodic query or short buffer parks in the
 * periodic slot, and the next periodic call on that thread that
 * reaches the pair search releases it. A call rejected by argument
 * checks leaves the park held. A successful fill does not park.
 * The row order is the search order. The same inputs write the same
 * rows. The call does not choose a bin edge. Returns 0, or -1 when n is
 * below 1 or greater than INT_MAX/3, a required pointer is NULL, the
 * row buffers are a mix of NULL and non-NULL, half is not 0 or 1, an
 * open cluster is asked for with half 0, a value the call reads is not
 * finite, cutoff is not positive, a diagonal entry is not positive, a
 * fill has a negative capacity or fewer rows than the result, those
 * buffers overlap, or the pair search rejects the input. A failure
 * writes nothing.
 */
int cpmdc_nlist_pairs(int n, const double *x, const double *cell, double cutoff, int half,
                      int *index_i, int *index_j, int *shift, double *dist2, int capacity,
                      int *npairs);

#ifdef __cplusplus
}
#endif

#endif
