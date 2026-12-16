#ifndef GHL_M1_AXIAL_H_
#define GHL_M1_AXIAL_H_

#include <math.h>
#include <stddef.h>

/** @file ghl_m1_axial.h
 * @ingroup m1_transport
 * Source-free, plane-parallel Eulerian M1 in Cartesian Minkowski space.
 * The host supplies U = (N,E,Fx,Fy,Fz) and verifies geometry and symmetry.
 * All functions return 1 on success, 0 on failure.
 */
typedef struct ghl_m1_axial_split {
  double pos[5];     /**< (physical z flux + U)/2 */
  double neg[5];     /**< (physical z flux - U)/2 */
  double transverse; /**< Pxx = Pyy */
} ghl_m1_axial_split;

/** Permit the vacuum apex and either exact null ray. Every other packet
 * must lie inside the numerical cone, including before division rounds. */
static inline int ghl_m1_axial_valid(const double u[5], const double epsilon_c) {
  if(u == NULL || !(epsilon_c > 0.0 && epsilon_c < 1.0)
     || !isfinite(u[0]) || u[0] < 0.0 || !isfinite(u[1]) || u[1] < 0.0
     || u[2] != 0.0 || u[3] != 0.0 || !isfinite(u[4])) return 0;
  const double E = u[1], F = fabs(u[4]);
  if(E == 0.0) return u[0] == 0.0 && F == 0.0;
  if(F >= E) return F == E;
  return F/E <= sqrt(1.0 - epsilon_c)
      && (long double)F/E <= sqrtl(1.0L - (long double)epsilon_c);
}

/** Split (N Fz/E, Fz, 0, 0, Pzz) at unit light speed. For |Fz|=E,
 * the sole outgoing characteristic carries the entire packet. No reduced
 * flux is formed for the vacuum apex. Invalid input leaves out untouched. */
static inline int ghl_m1_axial_flux(
      const double u[5], const double epsilon_c, ghl_m1_axial_split *out) {
  if(out == NULL || !ghl_m1_axial_valid(u, epsilon_c)) return 0;
  const double N = u[0], E = u[1], F = fabs(u[4]);
  const double sign = u[4] < 0.0 ? -1.0 : 1.0;
  ghl_m1_axial_split split = {{0.0}, {0.0}, 0.0};
  if(E > 0.0) {
    double *forward = sign > 0.0 ? split.pos : split.neg;
    double *backward = sign > 0.0 ? split.neg : split.pos;
    if(F < E) {
      /* Factor E - Pzz to retain precision close to saturation.
       * Minerbo chi = 1/3 + f^2 (6 - 2f + 6f^2)/15. */
      const double gap = E - F, f = F/E;
      const double deficit = gap*((10.0 + f*(10.0 + f*(4.0 + 6.0*f)))/15.0);
      split.transverse = 0.5*deficit;
      backward[0] = -sign*(0.5*(gap/E))*N;
      backward[1] = -sign*0.5*gap;
      backward[4] = 0.5*(gap - deficit);
    }
    forward[0] = sign*N + backward[0];
    forward[1] = sign*E + backward[1];
    forward[4] = F + backward[4];
  }
  *out = split;
  return 1;
}

#endif
