#ifndef CPMDC_D3_H
#define CPMDC_D3_H

#ifdef __cplusplus
extern "C" {
#endif

/**
 * Becke-Johnson damping coefficients of a two-body DFT-D3 term.
 *
 * s6 multiplies the r^-6 term and s8 multiplies the r^-8 term. Both are
 * dimensionless. a1 is dimensionless. a2 is a length in Bohr. The
 * three-body ATM term is not part of this correction.
 */
typedef struct cpmdc_d3_bj {
    double s6;
    double s8;
    double a1;
    double a2;
} cpmdc_d3_bj;

/**
 * Write the published PBE Becke-Johnson coefficients.
 *
 * s6 is 1, s8 is 0.7875, a1 is 0.4289, and a2 is 4.4407 Bohr. Returns 0.
 * Returns -1 when out is NULL and writes nothing.
 */
int cpmdc_d3_bj_pbe(cpmdc_d3_bj *out);

/**
 * Write the published PBE0 Becke-Johnson coefficients.
 *
 * s6 is 1, s8 is 1.2177, a1 is 0.4145, and a2 is 4.8593 Bohr. Returns 0.
 * Returns -1 when out is NULL and writes nothing.
 */
int cpmdc_d3_bj_pbe0(cpmdc_d3_bj *out);

/**
 * Two-body DFT-D3 energy, forces, and virial for H, C, N, and O.
 *
 * n is the atom count. positions_bohr has 3n entries in xyz order, in Bohr.
 * atomic_numbers has n entries. cell_bohr is NULL for a cluster, or nine
 * Bohr entries, row-major, one lattice vector per row. cutoff_bohr is the
 * real-space cutoff in Bohr for pairs and for coordination numbers.
 * width_bohr is the polynomial switch width in Bohr. A width of 0, or a
 * width greater than or equal to the cutoff, leaves the switch off inside
 * the cutoff. damp supplies s6, s8, a1, and a2. energy_hartree is the
 * two-body energy in Hartree. forces_hartree_per_bohr is NULL or 3n
 * entries, the negative Cartesian derivative, in Hartree per Bohr.
 * virial_hartree is NULL or nine entries, row-major, minus the strain
 * derivative of the energy, in Hartree. Returns 0. Returns -1 when n is
 * below 1 or greater than INT_MAX/3, a required pointer is NULL, a value
 * that is read is not finite, cutoff_bohr is not positive, width_bohr is
 * negative, an atomic number is not 1, 6, 7, or 8, the cell volume is not
 * positive, a lattice direction would need a translation index above 100,
 * the image count would exceed 100000, an output buffer overlaps an input
 * or another output, or a result is not finite. A failure writes nothing.
 */
int cpmdc_d3_evaluate(int n, const double *positions_bohr, const int *atomic_numbers,
                      const double *cell_bohr, double cutoff_bohr, double width_bohr,
                      const cpmdc_d3_bj *damp, double *energy_hartree,
                      double *forces_hartree_per_bohr, double *virial_hartree);

#ifdef __cplusplus
}
#endif

#endif
