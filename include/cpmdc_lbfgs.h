#ifndef CPMDC_LBFGS_H
#define CPMDC_LBFGS_H

#ifdef __cplusplus
extern "C" {
#endif

/**
 * One limited-memory BFGS step for ionic positions.
 *
 * n is the atom count. memory is the number of correction pairs and is
 * at least 1. force, x, x_prev, and g_prev have 3n entries in xyz order.
 * force is the Cartesian force, the negative gradient of the potential.
 * s and y each hold memory vectors of 3n entries, oldest pair first.
 * rho has memory entries. stored is the number of pairs in use, from 0
 * to memory. have_prev is 0 or 1. max_step is a positive length in the
 * same unit as x. h0 is a positive initial inverse-Hessian scale.
 * A have_prev value of 0 does not read x_prev or g_prev. A have_prev
 * value of 1 forms s as x minus x_prev and y as the gradient minus
 * g_prev. The gradient is the negative of force. The pair is kept when
 * the dot product of y and s is positive and finite and the new rho,
 * the reciprocal of that dot product, is positive and finite. That inner
 * product is the plain double sum when the sum and its reciprocal are
 * positive and finite. Otherwise it is the correctly rounded exact sum.
 * The pair is kept when that exact inner product and its reciprocal are
 * both positive and finite. A pair whose reciprocal overflows is
 * dropped. The squared norm of y can be non-finite. A full history drops
 * the oldest pair. The search
 * direction is the two-loop recursion of Nocedal on the current
 * gradient. With no pairs the inverse Hessian is h0 times the identity.
 * With pairs the scale is the newest dot product of s and y divided by
 * the squared norm of that y. When the plain double dots and their
 * division are positive and finite, that division is the scale.
 * Otherwise the scale is the correctly rounded exact quotient. A
 * positive finite quotient is accepted when either dot overflows or
 * underflows, including when components span the exponent range or
 * large products cancel. The step is the negative of
 * that direction. When its Euclidean norm is greater than max_step, the
 * step is scaled to that length. A non-finite dot product, coefficient,
 * scaled gradient, or update in either loop is carried with a wider
 * exponent. The displacement stays finite when its norm would overflow,
 * and a true length above max_step is shortened to max_step along that
 * direction. An unclipped step keeps the plain double two-loop bits
 * when the plain double division of the newest pair dots is positive
 * and finite and every product in both loops is finite. x gains the
 * step. x_prev and g_prev then hold the position and gradient from
 * before the step, have_prev becomes 1, and stored is the pair count
 * after the update. Returns 0, or -1 when an argument is unusable, n is
 * below 1 or greater than INT_MAX/3, memory is below 1 or memory times
 * 3n exceeds INT_MAX, stored is outside 0 to memory, have_prev is not
 * 0 or 1, a pointer is NULL, a value that the call reads is not finite,
 * max_step or h0 is not positive, the buffers overlap, or a result is
 * not finite, or the pair scale is not a positive finite double. A
 * failure writes nothing.
 */
int cpmdc_lbfgs_step(int n, int memory, const double *force, double *x, double *s,
                     double *y, double *rho, int *stored, double *x_prev, double *g_prev,
                     int *have_prev, double max_step, double h0);

#ifdef __cplusplus
}
#endif

#endif
