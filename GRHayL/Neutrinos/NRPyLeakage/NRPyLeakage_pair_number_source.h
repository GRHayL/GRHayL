#ifndef GHL_PAIR_NUMBER_SOURCE_H_
#define GHL_PAIR_NUMBER_SOURCE_H_

#include "ghl_nrpyleakage_medium.h"
#include "NRPyLeakage_scaled_positive.h"

/* Only plasmon decay and bremsstrahlung have inverse reactions here. */
static inline bool nrpyl_pair_inverse_enabled(unsigned int selection, int process) {
  return (selection & (1u << process)) == 0;
}

/*
 * Use separate exponents when an intermediate can exceed binary64 range
 * although the net source is representable. Both targets are positive for
 * an active reciprocal loss.
 */
static inline double ghl_pair_number_source_scaled_times(
      unsigned int selection,
      const double eta[3],
      ghl_scaled_positive gain,
      double n_e,
      double n_a,
      double eq_e,
      double eq_a,
      double scale) {
  ghl_scaled_positive shared = { 0 };
  for(int c = 1; c < 3; ++c) {
    const ghl_scaled_positive term = ghl_scaled_positive_from_double(eta[c]);
    if(nrpyl_pair_inverse_enabled(selection, c)) {
      shared = ghl_scaled_positive_add(shared, term);
    }
    else {
      gain = ghl_scaled_positive_add(gain, term);
    }
  }
  if(shared.mantissa == 0.0 || n_e == 0.0 || n_a == 0.0) {
    gain = ghl_scaled_positive_add(gain, shared);
    return ghl_scaled_to_double_times(gain.mantissa, gain.exponent, scale);
  }
  const ghl_scaled_positive weight = ghl_scaled_positive_ratio(
        ghl_scaled_positive_multiply(
              ghl_scaled_positive_from_double(n_e),
              ghl_scaled_positive_from_double(n_a)),
        ghl_scaled_positive_multiply(
              ghl_scaled_positive_from_double(eq_e),
              ghl_scaled_positive_from_double(eq_a)));
  const double balance = ghl_scaled_product_balance(
        ghl_scaled_positive_difference(ghl_scaled_positive_from_double(1.0), weight),
        n_e, n_a, eq_e, eq_a);
  if(robust_isfinite(balance)) {
    const ghl_scaled_positive net = ghl_scaled_positive_multiply(
          shared, ghl_scaled_positive_from_double(fabs(balance)));
    if(balance < 0.0) {
      return ghl_scaled_positive_difference_times(gain, net, scale);
    }
    gain = ghl_scaled_positive_add(gain, net);
    return ghl_scaled_to_double_times(gain.mantissa, gain.exponent, scale);
  }
  return ghl_scaled_positive_difference_times(
        ghl_scaled_positive_add(gain, shared),
        ghl_scaled_positive_multiply(shared, weight), scale);
}

static inline double ghl_pair_number_source_scaled(
      unsigned int selection,
      const double eta[3],
      ghl_scaled_positive gain,
      double n_e,
      double n_a,
      double eq_e,
      double eq_a) {
  return ghl_pair_number_source_scaled_times(
        selection, eta, gain, n_e, n_a, eq_e, eq_a, 1.0);
}

/*
 * Per-flavor number source in the units of eta. Electron-positron annihilation
 * emits pairs. Plasmon decay and bremsstrahlung can also absorb pairs with
 * density weight (n_e / n_eq_e) (n_a / n_eq_a). Sum their net contributions
 * before adding forward-only emission, which may dominate near equilibrium.
 */
static inline double ghl_pair_number_source(
      unsigned int selection,
      const double eta[3],
      double forward,
      double n_e,
      double n_a,
      double eq_e,
      double eq_a) {
  const bool plasmon = nrpyl_pair_inverse_enabled(selection, 1);
  const bool brems = nrpyl_pair_inverse_enabled(selection, 2);
  const double only_forward = (plasmon ? 0.0 : eta[1]) + (brems ? 0.0 : eta[2]);
  const double reciprocal = (plasmon ? eta[1] : 0.0) + (brems ? eta[2] : 0.0);
  const double forward_emission = forward * eta[0];
  const bool forward_in_range = (eta[0] == 0.0) | nrpyl_isnormal(forward_emission);
  const double emission = forward_emission + only_forward;
  if(forward_in_range) {
    if(reciprocal == 0.0 || n_e == 0.0 || n_a == 0.0) {
      return emission + reciprocal;
    }

    const double u = n_e / eq_e, v = n_a / eq_a;
    const double ratio = u * v;
    if(nrpyl_isnormal(u) && nrpyl_isnormal(v) && nrpyl_isnormal(ratio)) {
      const double balance
            = ghl_scaled_product_balance(1.0 - ratio, n_e, n_a, eq_e, eq_a);
      const double net_reciprocal = reciprocal * balance;
      const double result = emission + net_reciprocal;
      // Round a subnormal contribution only after combining it with emission.
      const bool reciprocal_in_range = (balance == 0.0) | nrpyl_isnormal(net_reciprocal);
      if(reciprocal_in_range & robust_isfinite(result)) {
        return result;
      }
    }
  }

  const ghl_scaled_positive gain = ghl_scaled_positive_multiply(
        ghl_scaled_positive_from_double(eta[0]),
        ghl_scaled_positive_from_double(forward));
  return ghl_pair_number_source_scaled(selection, eta, gain, n_e, n_a, eq_e, eq_a);
}
#endif
