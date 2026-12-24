#ifndef CPMDC_BFGS_H
#define CPMDC_BFGS_H

#ifdef __cplusplus
extern "C" {
#endif

/**
 * One BFGS ionic relaxation step.
 *
 * n is the atom count. x and force have 3n entries in xyz order.
 * hessian has 3n by 3n entries in row-major order. x_prev and
 * force_prev have 3n entries. ready is 0 or 1. alpha is a positive
 * curvature, energy over length squared. max_step is a positive length
 * in the same unit as x. force is the Cartesian force, energy over
 * length, and it points toward decreasing energy.
 *
 * A ready value of 0 writes alpha on the diagonal of hessian and 0
 * elsewhere. It does not read hessian, x_prev, or force_prev. A ready
 * value of 1 first replaces every pair of off-diagonal entries by their
 * average when the two triangles differ, and leaves an equal pair
 * unchanged. It then adds the BFGS rank-two correction unless the
 * largest absolute component of x minus x_prev is strictly below 1e-7.
 * The gradient is the negative of force. With s the position change and
 * y the gradient change, a is the dot product of s and y, dg is hessian
 * times s, and b is the dot product of s and dg. The correction adds the
 * outer product of y with itself over a and subtracts the outer product
 * of dg with itself over b. A zero or non-finite a or b writes nothing
 * and returns -1.
 *
 * The step is -V((V^T g)/abs(omega)). V holds the eigenvectors, omega
 * the eigenvalues, and g the gradient. When the largest per-atom Euclidean
 * norm of that step is greater than or equal to max_step, the whole
 * step is scaled so that norm equals max_step. x gains the step.
 * x_prev and force_prev then store the position and the force from the
 * start of the call, and ready becomes 1.
 *
 * x must not overlap force, hessian, x_prev, or force_prev. force must
 * not overlap hessian, x_prev, or force_prev. hessian must not overlap
 * x_prev or force_prev. x_prev must not overlap force_prev. ready must
 * not overlap any of those buffers. Returns 0, or -1 when an argument is
 * unusable, n is below 1 or greater than INT_MAX/3, the buffers overlap,
 * a value is not finite, alpha or max_step is not positive, ready is not
 * 0 or 1, a denominator or an eigenvalue is zero, the eigensolve does
 * not converge, or a result is not finite. A failure writes nothing.
 */
int cpmdc_bfgs_step(int n, double *x, const double *force, double *hessian,
                    double *x_prev, double *force_prev, int *ready, double alpha,
                    double max_step);

#ifdef __cplusplus
}
#endif

#endif
