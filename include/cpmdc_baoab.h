#ifndef CPMDC_BAOAB_H
#define CPMDC_BAOAB_H

#ifdef __cplusplus
extern "C" {
#endif

/**
 * Ornstein-Uhlenbeck coefficients of one BAOAB step.
 *
 * dt and the reciprocal of friction share one time unit. kT is an energy.
 * friction is an inverse time. mass is a mass. decay is exp(-friction*dt).
 * noise is zero when friction is zero or kT is zero. Otherwise noise is
 * sqrt((kT/mass) * (1 - exp(-2*friction*dt))). Returns 0 and writes decay
 * and noise. Returns -1 when a pointer is NULL, the two output pointers
 * are the same, a value is not finite, dt or kT or friction is negative,
 * mass is not positive, or a result is not finite. A failure writes nothing.
 */
int cpmdc_baoab_coefficients(double dt, double kT, double friction, double mass,
                             double *decay, double *noise);

/**
 * Kick, drift, Ornstein-Uhlenbeck, and drift of one BAOAB step.
 *
 * n is the atom count. mass has n entries. force, x, v, and normal have
 * 3n entries in xyz order, one atom at a time. force is the Cartesian
 * force at the positions the host passed. normal holds standard normal
 * samples in that same order. The call adds half a time step of
 * force/mass to v, adds half a time step of v to x, applies the
 * Ornstein-Uhlenbeck map to v, and adds half a time step of v to x.
 * When friction is zero, or kT is zero, the normal samples are not read.
 * The written buffers are x and v. x must not overlap v, force, or mass.
 * v must not overlap force or mass. When the call reads normal, x and v
 * must not overlap it. A NULL normal pointer is not a buffer. Returns 0,
 * or -1 when an argument is unusable, n is below 1 or greater than
 * INT_MAX/3, those buffers overlap, or a result is not finite. An overlap
 * rejection writes nothing. When force, mass, and the normal buffer do
 * not overlap x or v, a failure writes nothing.
 */
int cpmdc_baoab_advance(int n, double dt, double kT, double friction,
                        const double *mass, const double *force, double *x,
                        double *v, const double *normal);

/**
 * Closing velocity kick of one BAOAB step.
 *
 * force is the Cartesian force at the positions cpmdc_baoab_advance wrote.
 * The call adds half a time step of force/mass to v. The written buffer
 * is v. v must not overlap force or mass. Returns 0 and updates v.
 * Returns -1 when an argument is unusable, n is below 1 or greater than
 * INT_MAX/3, those buffers overlap, dt is negative or not finite, a mass
 * is not positive, a value the call reads is not finite, or a result is
 * not finite. An overlap rejection writes nothing. When force and mass do
 * not overlap v, a failure writes nothing.
 */
int cpmdc_baoab_complete(int n, double dt, const double *mass,
                         const double *force, double *v);

#ifdef __cplusplus
}
#endif

#endif
