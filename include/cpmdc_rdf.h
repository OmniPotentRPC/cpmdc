#ifndef CPMDC_RDF_H
#define CPMDC_RDF_H

#ifdef __cplusplus
extern "C" {
#endif

/**
 * Histogram of pair distances, g(r), and the running coordination number.
 *
 * n_pos is the number of positions. positions has 3 * n_pos entries in xyz
 * order. center has n_center indices into positions. other is NULL or has
 * n_other indices. A NULL other list means the other set is the center set,
 * and n_other is not read. cell is NULL or nine row-major entries, each row
 * one cell edge. A NULL cell is an open boundary and reads volume. A cell
 * does not read volume. cutoff and n_bins set uniform bins from 0 to cutoff.
 * radius, gr, and coordination each receive n_bins entries. counts is NULL
 * or receives the ordered pair count of each bin. Returns 0 and writes those
 * arrays. Returns -1 when an argument is unusable, a buffer overlaps, the
 * cell is singular, the cutoff does not fit in the cell, or a result is not
 * finite. A failure writes nothing.
 */
int cpmdc_rdf(int n_pos, const double *positions, int n_center, const int *center,
              int n_other, const int *other, const double *cell, double volume,
              double cutoff, int n_bins, double *radius, double *gr,
              double *coordination, double *counts);

#ifdef __cplusplus
}
#endif

#endif
