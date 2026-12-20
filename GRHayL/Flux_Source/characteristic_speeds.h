#ifndef GHL_CHARACTERISTIC_SPEEDS_H
#define GHL_CHARACTERISTIC_SPEEDS_H

#include "ghl_flux_source.h"

// In the normal observer's frame B^2/W^2 + (B.V)^2 is b^2.
// Use only the upper triangle of the supplied face metric.
static inline bool fast_wave_roots(
      int dir,
      const ghl_metric_quantities *m,
      const ghl_primitive_quantities *p,
      double h,
      double cs2,
      double gii,
      double light,
      double *minus,
      double *plus) {
  const double W = m->lapse * p->u0, w = p->rho * h;
  if(!isfinite(W) || W <= 0 || !isfinite(w) || w <= 0 || h <= 0 || !isfinite(cs2)
     || cs2 < 0 || cs2 > 1) {
    return false;
  }
  const double W2 = W * W;
  const double (*g)[3] = m->gammaDD;
  double v[3];
  for(int j = 0; j < 3; j++) {
    v[j] = (p->vU[j] + m->betaU[j]) / m->lapse;
  }
  const double v2 = ghl_compute_vec2_from_vec3D(g, v);
  if(!isfinite(W2) || W2 < 0.5 || !isfinite(v2) || v2 < 0 || v2 >= 1
     || !ghl_velocity_normalization_ok(g, p->vU, m->betaU, m->lapse, v,
                                       v2 + 1.0 / W2 - 1.0)) {
    return false;
  }
  const double *B = p->BU;
  const double B2 = ghl_compute_vec2_from_vec3D(g, B);
  const double BV = B[0] * (g[0][0] * v[0] + g[0][1] * v[1] + g[0][2] * v[2])
                    + B[1] * (g[0][1] * v[0] + g[1][1] * v[1] + g[1][2] * v[2])
                    + B[2] * (g[0][2] * v[0] + g[1][2] * v[1] + g[2][2] * v[2]);
  const double b2 = B2 / W2 + BV * BV;
  if(B2 < 0 || !isfinite(w + b2)) {
    return false;
  }
  const double va2 = b2 / (w + b2);
  const double fast = cs2 * (1 - va2) + va2;
  if(!isfinite(fast) || fast < 0 || fast > 1) {
    return false;
  }

  // Solve for (lambda + beta^i)/alpha. The quadratic remains regular at fast=1.
  const double q = (1 - fast) * W2, den = q + fast;
  const double a = den * gii, b = q * v[dir] * v[dir];
  if(!isfinite(a) || !isfinite(b) || a - b < -32 * DBL_EPSILON * fmax(a, b)) {
    return false;
  }
  const double delta = sqrt(fast * fmax(0.0, a - b));
  const double lower = m->lapse * ((q * v[dir] - delta) / den);
  const double upper = m->lapse * ((q * v[dir] + delta) / den);
  if(!isfinite(lower) || !isfinite(upper)
     || fmax(fabs(lower), fabs(upper)) - light > 64 * DBL_EPSILON * light) {
    return false;
  }
  *minus = fmax(-light, lower) - m->betaU[dir];
  *plus = fmin(light, upper) - m->betaU[dir];
  return isfinite(*minus) && isfinite(*plus);
}

static inline ghl_error_codes_t ghl_fast_wave_bounds(
      int dir,
      const ghl_metric_quantities *m,
      const ghl_primitive_quantities *r,
      const ghl_primitive_quantities *l,
      double hr,
      double cr,
      double hl,
      double cl,
      double *cmin,
      double *cmax) {
  const double (*g)[3] = m->gammaDD;
  const double cof[3]
        = { g[1][1] * g[2][2] - SQR(g[1][2]), g[0][0] * g[2][2] - SQR(g[0][2]),
            g[0][0] * g[1][1] - SQR(g[0][1]) };
  const double det = g[0][0] * cof[0] + g[0][1] * (g[0][2] * g[1][2] - g[0][1] * g[2][2])
                     + g[0][2] * (g[0][1] * g[1][2] - g[0][2] * g[1][1]);
  if(!isfinite(det) || det <= 0 || g[0][0] <= 0 || cof[2] <= 0 || !(m->lapse > 0)) {
    return ghl_error_invalid_hlle_wavespeeds;
  }
  const double gii = cof[dir] / det;
  if(!isfinite(gii) || gii <= 0) {
    return ghl_error_invalid_hlle_wavespeeds;
  }
  const double light = m->lapse * sqrt(gii);
  double rm, rp, lm, lp;
  if(!isfinite(light) || !fast_wave_roots(dir, m, r, hr, cr, gii, light, &rm, &rp)
     || !fast_wave_roots(dir, m, l, hl, cl, gii, light, &lm, &lp)) {
    return ghl_error_invalid_hlle_wavespeeds;
  }
  double lo = fmax(0.0, -fmin(lm, rm)), hi = fmax(0.0, fmax(lp, rp));
  // A stationary pressureless face still needs finite HLLE weights.
  if(lo + hi < 1.0 / DBL_MAX) {
    lo = fmax(0.0, light + m->betaU[dir]);
    hi = fmax(0.0, light - m->betaU[dir]);
  }
  if(!isfinite(lo + hi) || lo + hi < 1.0 / DBL_MAX || (lo > 1 && hi > DBL_MAX / lo)) {
    return ghl_error_invalid_hlle_wavespeeds;
  }
  *cmin = lo;
  *cmax = hi;
  return ghl_success;
}
#endif
