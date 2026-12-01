#ifndef GHL_PAIR_INVERSE_WIDTH_H
#define GHL_PAIR_INVERSE_WIDTH_H

#include "ghl_radiation.h"
#include "ghl_scaled_positive.h"

/* The inputs have passed the caller's width and moment validation. Keep the
 * correction scaled until the extinction and source factors are combined. */
static inline ghl_scaled_positive ghl_pair_inverse_width_scaled(
      const double width,
      const double reference_width,
      const double unblocked,
      const double J[2],
      const double n[2],
      const double J_eq[2],
      const double n_eq[2]) {
  const ghl_scaled_positive width_ratio = ghl_scaled_positive_ratio(
        ghl_scaled_positive_from_double(width),
        ghl_scaled_positive_from_double(reference_width));
  if(!(unblocked > 0.0)) {
    return width_ratio;
  }

  ghl_scaled_positive equilibrium = { 0.0, 0 }, actual = { 0.0, 0 };
  for(int s = 0; s < 2; ++s) {
    const ghl_scaled_positive equilibrium_mean = ghl_scaled_positive_ratio(
          ghl_scaled_positive_from_double(J_eq[s]),
          ghl_scaled_positive_from_double(n_eq[s]));
    const ghl_scaled_positive actual_mean
          = n[s] == 0.0 ? equilibrium_mean
                        : ghl_scaled_positive_ratio(
                                ghl_scaled_positive_from_double(J[s]),
                                ghl_scaled_positive_from_double(n[s]));
    equilibrium = ghl_scaled_positive_add(equilibrium, equilibrium_mean);
    actual = ghl_scaled_positive_add(actual, actual_mean);
  }
  if(actual.exponent < equilibrium.exponent
     || (actual.exponent == equilibrium.exponent
         && actual.mantissa <= equilibrium.mantissa)) {
    return width_ratio;
  }

  const ghl_scaled_positive ratio = ghl_scaled_positive_ratio(equilibrium, actual);
  const ghl_scaled_positive ratio_squared = ghl_scaled_positive_multiply(ratio, ratio);
  const double complement = 1.0 - scalbn(ratio_squared.mantissa, ratio_squared.exponent);
  const ghl_scaled_positive unblocked_term
        = robust_isfinite(unblocked) ? ghl_scaled_positive_ratio(
                                             ghl_scaled_positive_from_double(complement),
                                             ghl_scaled_positive_from_double(unblocked))
                                     : (ghl_scaled_positive){ 0.0, 0 };
  return ghl_scaled_positive_ratio(
        width_ratio, ghl_scaled_positive_add(ratio_squared, unblocked_term));
}

#endif
