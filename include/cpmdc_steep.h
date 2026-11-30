#ifndef CPMDC_STEEP_H
#define CPMDC_STEEP_H

#ifdef __cplusplus
extern "C" {
#endif

/**
 * One steepest-descent trial displacement.
 *
 * n is the atom count. x and force have 3n entries in xyz order.
 * max_step is a positive length in the same unit as x. force is the
 * Cartesian force, energy over length, and it points toward decreasing
 * energy. x_trial receives 3n entries.
 *
 * The atomic force is the Euclidean norm of that atom's three
 * components. The largest of those norms is fmax. Each trial coordinate
 * is the current coordinate plus max_step times the force component
 * divided by fmax. The atom whose norm equals fmax moves a distance
 * max_step. Every other atom moves by a smaller or equal amount, in the
 * direction of its own force. x is not written.
 *
 * x, force, and x_trial must not overlap. Returns 0, or -1 when an
 * argument is unusable, n is below 1 or greater than INT_MAX/3, the
 * buffers overlap, a value is not finite, max_step is not positive,
 * fmax is zero, the scale is not finite, or a trial coordinate is not
 * finite. A failure writes nothing.
 */
int cpmdc_steep_displace(int n, const double *x, const double *force,
                         double max_step, double *x_trial);

/**
 * Accept or reject one steepest-descent trial by resizing max_step.
 *
 * energy is the potential at the accepted positions. energy_trial is
 * the potential at the trial positions. grow and shrink are positive
 * dimensionless factors. accepted receives 1 or 0.
 *
 * When energy_trial is strictly below energy, max_step is multiplied by
 * grow and accepted becomes 1. Otherwise max_step is multiplied by
 * shrink and accepted becomes 0. This call does not move positions.
 *
 * max_step and accepted must not overlap. Returns 0, or -1 when a
 * pointer is NULL, the two outputs overlap, a value is not finite,
 * max_step, grow, or shrink is not positive, or the resized step is not
 * finite and positive. A failure writes nothing.
 */
int cpmdc_steep_resize(double *max_step, double energy, double energy_trial,
                       double grow, double shrink, int *accepted);

#ifdef __cplusplus
}
#endif

#endif
