#ifndef NEWMAN_CUBIC_H
#define NEWMAN_CUBIC_H

#include "ghl_con2prim.h"
#include <float.h>

// Scale d = (B^2 S^2 - (B.S)^2)/2 once at zero pressure. Subtracting at
// each trial pressure can change the sign of the difference near alignment.
static inline ghl_error_codes_t newman_scaled_gram(
      const double a0,
      const double b,
      const double s,
      const double c,
      double *R0) {

  if(!isfinite(b) || !isfinite(s) || !isfinite(c) || b < 0.0 || s < 0.0) {
    return ghl_error_c2p_singular;
  }
  if(!isfinite(a0) || a0 <= 0.0) {
    return ghl_error_newman_invalid_discriminant;
  }

  const double A = (b / a0) * ((s / a0) / a0);
  const double q = (c / a0) / sqrt(a0);
  const double C = q * q;
  double G = A - C;
  if(!isfinite(A) || !isfinite(C) || !isfinite(G)) {
    return ghl_error_newman_invalid_discriminant;
  }
  if(G < 0.0) {
    // For a positive-definite spatial metric, Cauchy-Schwarz gives G >= 0.
    // Underflow or roundoff in the metric contractions can reverse the sign.
    G = 0.0;
  }

  *R0 = 3.375 * G; // 27d/(4 a0^3)
  if(!isfinite(*R0)) {
    return ghl_error_newman_invalid_discriminant;
  }
  return ghl_success;
}

// Try Aitken acceleration on the last three pressures. Leave the EOS
// pressure and history unchanged if the extrapolation cannot be used.
static inline bool newman_aitken_pressure(
      const double *AtP,
      const int i,
      const double e,
      const double b,
      double *xprs) {

  const double delta = AtP[i] - AtP[i - 1];
  const double ratio = delta / (AtP[i - 1] - AtP[i - 2]);
  if(!(ratio > 0.0 && ratio < 1.0)) {
    return false;
  }

  const double extrapolated = AtP[i - 1] + delta / (1.0 - ratio);
  // Damp an undershoot toward zero without restarting at the initial pressure.
  const double trial = extrapolated < 0.0 ? 0.5 * AtP[i] : extrapolated;
  if(!isfinite(trial) || trial < 0.0 || !isfinite(e + trial + 0.5 * b)) {
    return false;
  }
  *xprs = trial;
  return true;
}

// Largest root X = Z + B^2 of X^3 - a X^2 + d = 0 (Newman & Hamlin 2014,
// Eqs. 5.7-5.10), followed by the Lorentz factor from Eq. 5.2.
static inline ghl_error_codes_t newman_cubic_state(
      const double a,
      const double a0,
      const double R0,
      const double b,
      const double s,
      const double c,
      const double Wmax,
      double *z,
      double *invW,
      double *W) {

  if(!isfinite(a) || a <= 0.0) {
    return ghl_error_newman_invalid_discriminant;
  }
  // On the largest branch X >= 2a/3, so (a - X)/a = d/(a X^2) <= R/3.
  // For R <= DBL_EPSILON/2 this is below the relative half-spacing
  // toward zero (at least DBL_EPSILON/4), so round-to-nearest gives X = a.
  // The zero-pressure ratio bounds R from above whenever a >= a0.
  double X = a;
  if(!(R0 >= 0.0 && R0 <= 0.5 * DBL_EPSILON && a >= a0)) {
    const double r = a0 / a;
    const double R = R0 * r * r * r;
    // Allow for rounding near the double root.
    if(!(R >= 0.0 && R <= 1.0 + 48.0 * DBL_EPSILON)) {
      return ghl_error_newman_invalid_discriminant;
    }
    const double phi = acos(sqrt(R > 1.0 ? 1.0 : R));
    X = a * ((1.0 - 2.0 * cos((2.0 / 3.0) * (phi + M_PI))) / 3.0);
  }
  *z = X - b;
  if(!isfinite(*z) || *z <= 0.0) {
    return ghl_error_invalid_Z;
  }

  const double t = (c / *z) / sqrt(X);
  const double vsq = (s / X) / X + (1.0 + *z / X) * t * t;
  if(!(vsq >= 0.0 && vsq < 1.0) || !isfinite(Wmax) || Wmax < 1.0) {
    return ghl_error_invalid_utsq;
  }
  // For binary64 vsq in [0, 1), 1 - vsq >= 2^-53. The square root is
  // at most one and its reciprocal is finite. Apply only the
  // lower limit, then cap W in case the reciprocal rounds above Wmax.
  const double invW_min = 1.0 / Wmax;
  const double invW_raw = sqrt(1.0 - vsq);
  *invW = invW_raw < invW_min ? invW_min : invW_raw;
  const double W_raw = 1.0 / *invW;
  *W = W_raw > Wmax ? Wmax : W_raw;
  return ghl_success;
}

#endif
