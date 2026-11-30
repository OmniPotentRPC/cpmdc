#ifndef CPMDC_CG_H
#define CPMDC_CG_H

#ifdef __cplusplus
extern "C" {
#endif

/**
 * One Polak-Ribiere+ conjugate-gradient step for ionic positions.
 *
 * n is the atom count. x, force, direction, and force_prev have 3n
 * entries in xyz order. ready is 0 or 1. alpha is a positive
 * curvature, energy over length squared. max_step is a positive length
 * in the same unit as x. force is the Cartesian force, energy over
 * length, and it points toward decreasing energy. The gradient is the
 * negative of force.
 *
 * A ready value of 0 sets the search direction to force. It does not
 * read direction or force_prev. A ready value of 1 forms the quotient
 * of (force minus force_prev) dotted with force over force_prev dotted
 * with itself. A zero denominator restarts, and the direction becomes
 * force. A negative quotient is replaced by zero. A positive quotient
 * scales the stored direction, and the new direction is force plus that
 * scaled direction. When the gradient dotted with that direction is
 * greater than or equal to zero, the direction becomes the force. The
 * uncapped displacement divides the new direction by alpha. When the
 * largest per-atom Euclidean norm of that
 * displacement is greater than or equal to max_step, the whole
 * displacement is scaled so that norm equals max_step. x gains the
 * displacement. direction then stores the uncapped search direction,
 * force_prev stores the force from this call, and ready becomes 1.
 *
 * x must not overlap force, direction, or force_prev. force must not
 * overlap direction or force_prev. direction must not overlap
 * force_prev. ready must not overlap any of those buffers. Returns 0,
 * or -1 when an argument is unusable, n is below 1 or greater than
 * INT_MAX/3, the buffers overlap, a position or a force is not finite,
 * ready is 1 and a direction entry or a previous force is not finite,
 * alpha or max_step is not positive or is not finite, ready is not 0
 * or 1, a dot product or a quotient is not finite, or a result is not
 * finite. When ready is 0 the call does not read direction or
 * force_prev. A failure writes nothing.
 */
int cpmdc_cg_step(int n, double *x, const double *force, double *direction,
                  double *force_prev, int *ready, double alpha, double max_step);

#ifdef __cplusplus
}
#endif

#endif
