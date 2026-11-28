#ifndef CPMDC_LANGEVIN_H
#define CPMDC_LANGEVIN_H

#ifdef __cplusplus
extern "C" {
#endif

/**
 * Coefficients of one white-noise Langevin step.
 *
 * dt and the reciprocal of friction share one time unit. kT is an energy.
 * friction is an inverse time. mass is a mass. A zero friction, or a zero
 * kT, yields a noiseless step: c1 is dt/2 when friction is zero, and c3, c4,
 * and c5 are zero. Returns 0 and writes the five coefficients. Returns -1
 * when a pointer is NULL, a value is not finite, dt or kT or friction is
 * negative, mass is not positive, or a result is not finite. A finite dt
 * whose square overflows is a non-finite result when friction is zero.
 * A failure writes nothing.
 */
int cpmdc_langevin_coefficients(double dt, double kT, double friction,
                                double mass, double *c1, double *c2,
                                double *c3, double *c4, double *c5);

/**
 * First half of one white-noise Langevin step.
 *
 * n is the atom count. mass has n entries. force, x, v, and rnd_vel have
 * 3n entries in xyz order, one atom at a time. xi and eta are standard
 * normal samples in that same order. The call updates v, then x, and writes
 * rnd_vel for cpmdc_langevin_complete. Position noise is added to x and is
 * not stored in its own buffer. When friction is zero or kT is zero the
 * noise is zero and xi and eta are not read. The written buffers are x,
 * v, and rnd_vel. x must not overlap v, rnd_vel, force, mass, xi, or eta.
 * v must not overlap rnd_vel, force, mass, xi, or eta. rnd_vel must not
 * overlap force, mass, xi, or eta. xi and eta are those buffers only when
 * the call reads them. A NULL sample pointer is not a buffer. Returns 0,
 * or -1 when an argument is unusable, n is below 1 or greater than
 * INT_MAX/3, those buffers overlap, or a result is not finite. An overlap
 * rejection writes nothing. When force, mass, xi, eta, and rnd_vel do not
 * overlap x, v, or rnd_vel, a failure writes nothing.
 */
int cpmdc_langevin_advance(int n, double dt, double kT, double friction,
                           const double *mass, const double *force, double *x,
                           double *v, const double *xi, const double *eta,
                           double *rnd_vel);

/**
 * Second velocity half of one white-noise Langevin step.
 *
 * force is the force at the positions cpmdc_langevin_advance wrote. rnd_vel
 * is the noise buffer that call wrote. The same dt and friction select the
 * same c1 and c2. When friction is zero, rnd_vel is not read. A non-finite
 * rnd_vel the call does not read is accepted. The written buffer is v.
 * v must not overlap force, mass, or rnd_vel. force must not overlap
 * rnd_vel. Returns 0 and updates v. Returns -1 when an argument is
 * unusable, n is below 1 or greater than INT_MAX/3, those buffers overlap,
 * or a result is not finite.
 * An overlap rejection writes nothing. When force, mass, and rnd_vel do not
 * overlap v, a failure writes nothing.
 */
int cpmdc_langevin_complete(int n, double dt, double friction,
                            const double *mass, const double *force,
                            double *v, const double *rnd_vel);

#ifdef __cplusplus
}
#endif

#endif
