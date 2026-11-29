/* SPDX-License-Identifier: MIT */
#ifndef CPMDC_GLE_H
#define CPMDC_GLE_H

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @file cpmdc_gle.h
 * @brief Opt-in generalized Langevin propagator.
 *
 * Nothing in a session evaluation calls these functions, and libcpmdc does
 * not export them. A host that already integrates the force calls them on
 * the free-particle half steps. Omitting the call leaves the momenta
 * unchanged.
 *
 * The map is the exact finite-time propagator of the Markovian
 * generalized Langevin equation. drift = exp(-dt * a). diffuse is the
 * symmetric principal square root of
 * covariance_sym - drift * covariance_sym * drift^T,
 * where covariance_sym is 0.5 * (covariance + covariance^T).
 * The library builds that symmetric factor in every case. It
 * symmetrizes the matrix, returns a zero factor when every entry is
 * zero, and otherwise returns the symmetric principal square root from
 * the eigendecomposition. It does not build a triangular factor. That
 * factor is symmetric and positive semidefinite, so its product with
 * its transpose is the integrated covariance. A square root that is
 * not symmetric can square to the same matrix and still have a
 * different product with its transpose. When the integrated covariance
 * is diagonal, a lower-triangular factor is that same diagonal matrix,
 * so the same normal vector is unchanged. When the integrated
 * covariance is not diagonal, a lower-triangular factor is a different
 * matrix and the same normal vector draws a different sample.
 *
 * The checked matrices are the symmetric part of the covariance and
 * the integrated covariance. The scale of a checked matrix is its
 * largest absolute entry. An eigenvalue more negative than 1e-12 times
 * that scale is rejected. An eigenvalue that is negative but no more
 * negative than that cutoff is treated as zero. A checked matrix whose
 * every entry is zero is positive semidefinite and is accepted without
 * that comparison.
 *
 * drift and diffuse must not overlap. When work is not null it must
 * not overlap momentum. Either overlap returns -1 and writes nothing.
 *
 * The extended vector is (physical, auxiliary...). Its first entry is
 * the mass-scaled physical momentum. The library does not multiply by a
 * Boltzmann constant, does not divide by a mass, and does not move
 * coordinates. In atomic units the Boltzmann constant is 1, so a
 * covariance stored as a temperature is the covariance of those
 * mass-scaled momenta. A velocity-Verlet split passes dt/2 on each
 * half step. The host supplies the standard normal samples.
 *
 * Matrices are row-major, one row of n entries. n is at most
 * CPMDC_GLE_MAX. A return of 0 writes every output. A return of -1
 * writes nothing. The functions do not call cpmdc_last_error. They
 * keep no process state.
 */

/** Largest extended dimension, counting the physical momentum. */
#define CPMDC_GLE_MAX 16

/**
 * Drift and symmetric noise factor for one time step.
 * a and covariance are n by n. On success drift and diffuse are n by n.
 * Those two outputs must not overlap. dt is in the inverse unit of a.
 * dt 0 stores an identity drift and a zero noise factor when the
 * symmetric part of covariance is positive semidefinite under the scale
 * rule above.
 */
int cpmdc_gle_propagator(int n, const double *a, const double *covariance,
                         double dt, double *drift, double *diffuse);

/**
 * Apply one free-particle step to ndof extended momenta.
 * momentum and noise hold ndof contiguous vectors of length n.
 * momentum[dof * n] is the mass-scaled physical momentum.
 * On success each vector is drift * p + diffuse * noise.
 * work, when not null, receives the sum over degrees of
 * 0.5 * (p_old^2 - p_new^2) for that physical entry, which is the
 * kinetic energy removed from mass-scaled momenta. Add it to the
 * conserved energy. The sum is formed even when work is null. A finite
 * sum updates the momenta, and a null work pointer then skips the
 * store. A sum that is not finite returns -1 and writes nothing,
 * whether or not work is null. A work pointer that overlaps momentum
 * returns -1 and writes nothing. ndof greater than SIZE_MAX divided
 * by the product of n and the size of a double returns -1 before any
 * write.
 */
int cpmdc_gle_apply(int n, const double *drift, const double *diffuse,
                    int ndof, double *momentum, const double *noise,
                    double *work);

#ifdef __cplusplus
}
#endif

#endif
