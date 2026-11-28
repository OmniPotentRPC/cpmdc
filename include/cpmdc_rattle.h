/* SPDX-License-Identifier: MIT */
#ifndef CPMDC_RATTLE_H
#define CPMDC_RATTLE_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @file cpmdc_rattle.h
 * @brief Opt-in RATTLE step for distance constraints.
 *
 * Nothing in a session evaluation calls these functions, and libcpmdc does
 * not export them. A host that integrates ions with velocity Verlet calls
 * them between force evaluations. Omitting the call leaves positions and
 * velocities unchanged. The CPMD deck keyword RATTLE sets an
 * orthogonalization limit and is not read here.
 *
 * The step is Andersen's RATTLE iteration, Journal of Computational
 * Physics 52, 24 (1983), for constraints that fix the distance between
 * two atoms. cpmdc_rattle_positions is the coordinate half, Appendix C,
 * and also adds the matching change to the half-step velocity.
 * cpmdc_rattle_velocities removes the relative velocity along each
 * constrained separation. The host passes one consistent unit system.
 * A return of 0 writes every output. A return of -1 writes nothing.
 * The functions do not call cpmdc_last_error. They keep no process state.
 */

/**
 * Move positions onto the distance constraints and correct the half-step
 * velocity by the same displacement over dt.
 *
 * n_atoms is the number of atoms. mass has n_atoms entries. x_prev and x
 * and v each have 3 * n_atoms doubles, atom-major x, y, z. x_prev is the
 * constrained geometry at the start of the step and is not modified. x and
 * v enter as the unconstrained velocity-Verlet half step and, on success,
 * satisfy the distances. atom_i and atom_j and distance each have n_bonds
 * entries. Indices are 0-based. dt is the time step. tolerance is the
 * largest allowed absolute error of a squared distance. max_iter is the
 * largest number of passes over the bond list.
 *
 * n_bonds of 0 returns 0, writes nothing, and does not read the arrays.
 * iterations may be NULL. On success a non-NULL iterations receives the
 * number of passes, or 0 when every bond was already inside tolerance.
 * Returns -1 for a missing pointer, a negative count, a time step that is
 * not finite and positive, a tolerance that is not finite and
 * non-negative, max_iter below 1, a non-finite or non-positive mass, a
 * non-finite coordinate, an index that is out of range or repeated, a
 * distance that is not finite and positive, a pass that cannot form a
 * finite multiplier, an allocation failure, or a list that is still
 * outside tolerance after max_iter passes.
 */
int cpmdc_rattle_positions(int n_atoms, const double *mass, const double *x_prev,
                           double *x, double *v, const int32_t *atom_i,
                           const int32_t *atom_j, const double *distance,
                           int n_bonds, double dt, double tolerance, int max_iter,
                           int *iterations);

/**
 * Remove the relative velocity along each constrained separation.
 *
 * x is the constrained geometry and is not modified. v is updated in
 * place. The arguments that also belong to cpmdc_rattle_positions have
 * the same meaning. tolerance is the largest allowed absolute value of
 * the separation dotted with the relative velocity. There is no time
 * step: the projection does not depend on one.
 *
 * n_bonds of 0 returns 0 and writes nothing. On success a non-NULL
 * iterations receives the number of passes, or 0 when every bond was
 * already inside tolerance. Returns -1 for a missing pointer, a negative
 * count, a tolerance that is not finite and non-negative, max_iter below
 * 1, a non-finite or non-positive mass, a non-finite coordinate or
 * velocity, an index that is out of range or repeated, a separation of
 * zero length that still needs a correction, a non-finite multiplier, an
 * allocation failure, or a list that is still outside tolerance after
 * max_iter passes.
 */
int cpmdc_rattle_velocities(int n_atoms, const double *mass, const double *x,
                            double *v, const int32_t *atom_i, const int32_t *atom_j,
                            int n_bonds, double tolerance, int max_iter,
                            int *iterations);

#ifdef __cplusplus
}
#endif

#endif
