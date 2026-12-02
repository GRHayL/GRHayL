#ifndef GHL_PAIR_NUMBER_SOURCE_H_
#define GHL_PAIR_NUMBER_SOURCE_H_

#include "ghl_nrpyleakage_medium.h"
#include "ghl_scaled_positive.h"

/* Per-flavor number source in the units of eta. Electron-positron annihilation
 * emits pairs. Plasmon decay and bremsstrahlung can also absorb pairs with
 * density weight (n_e / n_eq_e) (n_a / n_eq_a). Sum their net contributions
 * before adding forward-only emission, which may dominate near equilibrium. */
static inline double ghl_pair_number_source(
      unsigned int selection, const double eta[3], double forward,
      double n_e, double n_a, double eq_e, double eq_a) {
  const bool plasmon = ghl_pair_inverse_enabled(selection, 1);
  const bool brems = ghl_pair_inverse_enabled(selection, 2);
  const double only_forward = (plasmon ? 0.0 : eta[1]) + (brems ? 0.0 : eta[2]);
  const double reciprocal = (plasmon ? eta[1] : 0.0) + (brems ? eta[2] : 0.0);
  const double emission = forward * eta[0] + only_forward;
  if(reciprocal == 0.0 || n_e == 0.0 || n_a == 0.0) {
    return emission + reciprocal;
  }

  const double u = n_e / eq_e, v = n_a / eq_a;
  const double ratio = u * v;
  if(isnormal(u) && isnormal(v) && isnormal(ratio)) {
    const double result = emission + reciprocal * (1.0 - ratio);
    if(isfinite(result)) {
      return result;
    }
  }

  /* Separate exponents when a product exceeds binary64 range although the
   * net source is representable. Both equilibrium targets are positive. */
  ghl_scaled_positive gain = ghl_scaled_positive_multiply(
        ghl_scaled_positive_from_double(eta[0]), ghl_scaled_positive_from_double(forward));
  ghl_scaled_positive shared = { 0 };
  for(int c = 1; c < 3; ++c) {
    const ghl_scaled_positive term = ghl_scaled_positive_from_double(eta[c]);
    if(ghl_pair_inverse_enabled(selection, c)) {
      shared = ghl_scaled_positive_add(shared, term);
    } else {
      gain = ghl_scaled_positive_add(gain, term);
    }
  }
  const ghl_scaled_positive weight = ghl_scaled_positive_ratio(
        ghl_scaled_positive_multiply(ghl_scaled_positive_from_double(n_e),
                                     ghl_scaled_positive_from_double(n_a)),
        ghl_scaled_positive_multiply(ghl_scaled_positive_from_double(eq_e),
                                     ghl_scaled_positive_from_double(eq_a)));
  const double balance = ghl_scaled_positive_difference(ghl_scaled_positive_from_double(1.0), weight);
  if(isfinite(balance)) {
    const ghl_scaled_positive net = ghl_scaled_positive_multiply(
          shared, ghl_scaled_positive_from_double(fabs(balance)));
    if(balance < 0.0) {
      return ghl_scaled_positive_difference(gain, net);
    }
    gain = ghl_scaled_positive_add(gain, net);
    return scalbn(gain.mantissa, gain.exponent);
  }
  return ghl_scaled_positive_difference(ghl_scaled_positive_add(gain, shared),
                                        ghl_scaled_positive_multiply(shared, weight));
}
#endif
