#ifndef CPMDC_NEB_H
#define CPMDC_NEB_H

#ifdef __cplusplus
extern "C" {
#endif

/**
 * Unit tangent of one interior nudged elastic band image.
 *
 * n is the coordinate count. r_prev, r, r_next, and tangent each have n
 * entries. energy_prev, energy, and energy_next are the potential energies
 * of those three images, in one energy unit. The tangent points along the
 * path from the previous image toward the next. It is the improved tangent
 * of Henkelman and Jónsson, J. Chem. Phys. 113, 9978 (2000): the forward
 * displacement when the energy rises along the path, the backward
 * displacement when the energy falls, and otherwise the energy-weighted
 * sum of those two displacements. The larger energy gap weights the forward
 * displacement when energy_next is above energy_prev and the backward
 * displacement otherwise. Equal absolute gaps weight both displacements
 * by that gap. The vector is then divided by its Euclidean norm.
 * That norm scales by the largest absolute component before summing squares,
 * so a tiny displacement keeps its direction. A zero norm writes a zero
 * tangent and returns 0. Returns 0, or -1 when a pointer is NULL, n is below
 * 1, a value is not finite, tangent overlaps an input, or a result is not
 * finite. A failure writes nothing.
 * Goswami, Gunde, and Jónsson, Enhanced climbing image nudged elastic
 * band method with Hessian eigenmode alignment, Frontiers in Chemistry
 * 14, 1807063 (2026), doi:10.3389/fchem.2026.1807063, restate the
 * standard climbing image band force as equations 4 to 8 of their
 * preprint, and cpmdc_neb_force implements that force. Their own method,
 * a hybrid with minimum mode following, is not implemented here.
 */
int cpmdc_neb_tangent(int n, const double *r_prev, const double *r,
                      const double *r_next, double energy_prev, double energy,
                      double energy_next, double *tangent);

/**
 * Projected force of one interior nudged elastic band image.
 *
 * The arrays have n entries. force is the true force at r, in the
 * caller's force unit. k_prev and k_next are spring constants for the
 * previous and next gaps, in force per length. climbing is 1 or 0. When
 * climbing is 0 the call removes the force component parallel to the unit
 * tangent and adds (k_next times the next gap length, minus k_prev times
 * the previous gap length) along that tangent. When climbing is 1 the
 * spring constants are not read, the spring term is omitted, and the
 * parallel component is inverted. tangent may be NULL. When it is not, the
 * call writes the same unit tangent as cpmdc_neb_tangent. The written
 * buffers are neb_force and, when supplied, tangent. They must not overlap
 * each other or the inputs. Returns 0, or -1 when a pointer that is
 * required is NULL, n is below 1, climbing is not 0 or 1, a value the call
 * reads is not finite, a spring constant is negative when climbing is 0,
 * a gap length times its spring constant is not finite, those buffers
 * overlap, or a result is not finite. Images at 1e308 and -1e308 with
 * spring constants 1e308 are that non-finite product. A failure writes
 * nothing. Goswami, Gunde, and Jónsson, Enhanced climbing image nudged
 * elastic band method with Hessian eigenmode alignment, Frontiers in
 * Chemistry 14, 1807063 (2026), doi:10.3389/fchem.2026.1807063, restate
 * the standard climbing image band force as equations 4 to 8 of their
 * preprint, and this call implements that force. Their own method, a
 * hybrid with minimum mode following, is not implemented here.
 */
int cpmdc_neb_force(int n, const double *r_prev, const double *r,
                    const double *r_next, double energy_prev, double energy,
                    double energy_next, const double *force, double k_prev,
                    double k_next, int climbing, double *neb_force,
                    double *tangent);

#ifdef __cplusplus
}
#endif

#endif
