#ifndef CPMDC_FIRE_H
#define CPMDC_FIRE_H

#ifdef __cplusplus
extern "C" {
#endif

/**
 * Power test and time-step update for one FIRE relaxation step.
 *
 * n is the atom count. force, x, and v have 3n entries in xyz order.
 * dt is a time. dt_max and dt_min are times, and dt_max is at least
 * dt_min. alpha and alpha_start are mixing weights in the closed unit
 * interval. f_inc is at least 1. f_dec and f_alpha are in the interval
 * (0, 1]. n_delay and n_pos count steps and are not negative. primed is
 * 0 or 1. A primed value of 0 skips the power test, stores 1 in primed
 * and 0 in refresh, and does not change x, v, dt, alpha, or n_pos.
 * A primed value of 1 forms P as the dot product of force and v. When P
 * is positive, n_pos increases by one. When that count is greater than
 * n_delay, dt becomes the smaller of dt times f_inc and dt_max, and
 * alpha is multiplied by f_alpha. A non-finite product dt times f_inc is
 * replaced by dt_max. When P is not positive, n_pos becomes 0, dt becomes
 * the larger of dt times f_dec and dt_min, alpha becomes alpha_start, x
 * loses half of dt times v using that updated dt, and v becomes 0.
 * refresh becomes 1 when a coordinate changes and 0 otherwise. The host
 * should pass a zero velocity when primed is 0. Returns 0, or -1 when an
 * argument is unusable, n is below 1 or greater than INT_MAX/3, the
 * buffers overlap, or a result is not finite and positive where a time
 * step is required. A failure writes nothing.
 */
int cpmdc_fire_control(int n, const double *force, double *x, double *v,
                       double *dt, double dt_max, double dt_min, double *alpha,
                       double alpha_start, double f_inc, double f_dec,
                       double f_alpha, int n_delay, int *n_pos, int *primed,
                       int *refresh);

/**
 * Semi-implicit Euler update and displacement limit for one FIRE step.
 *
 * n is the atom count. mass has n positive entries. force, x, and v have
 * 3n entries in xyz order. dt is a positive time. alpha is a mixing
 * weight in the closed unit interval. max_step is a positive length in
 * the same unit as x. The call forms v as v plus dt times force over
 * mass, then mixes that updated velocity toward the force:
 * (1 - alpha) times v plus alpha times the force direction times the
 * norm of v. A zero force, read from the components before either norm
 * is formed, leaves the second term out, so the velocity stays finite.
 * A zero force keeps (1 - alpha) times the updated velocity, including
 * when the velocity norm overflows. When the force norm is not finite
 * and the updated velocity is zero, the call stores zeros in the
 * velocity. When the force is nonzero and both norms are finite, the
 * product path divides by the product of the largest absolute component
 * and the root. Otherwise the scaled path divides by the largest
 * absolute component and then by the root. Every step the base accepted
 * is unchanged. The displacement
 * is dt times that mixed velocity. When its Euclidean norm is greater
 * than max_step, the displacement is scaled to that length and the
 * velocity is left unchanged. x gains the displacement. x must not
 * overlap v, force, or mass. v must not overlap force or mass.
 * Returns 0, or -1 when an argument is unusable, n is
 * below 1 or greater than INT_MAX/3, those buffers overlap, or a result
 * is not finite. A failure writes nothing.
 */
int cpmdc_fire_integrate(int n, const double *mass, const double *force,
                         double *x, double *v, double dt, double alpha,
                         double max_step);

#ifdef __cplusplus
}
#endif

#endif
