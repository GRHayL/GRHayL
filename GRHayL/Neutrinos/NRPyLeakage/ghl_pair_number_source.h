#ifndef GHL_PAIR_NUMBER_SOURCE_H_
#define GHL_PAIR_NUMBER_SOURCE_H_

#include "NRPyLeakage_rate_helpers.h"
#include "ghl_nrpyleakage.h"
#include "ghl_scaled_positive.h"

/* Only plasmon decay and bremsstrahlung have inverse reactions here. */
static inline bool nrpyl_pair_inverse_enabled(unsigned int selection, int process) {
  return (process == ghl_nrpyleakage_pair_plasmon
          || process == ghl_nrpyleakage_pair_bremsstrahlung)
         && (selection & (1u << process)) == 0;
}

/*
 * A reciprocal loss can cancel either forward channel. Subtract it from
 * the larger gain first, so a smaller independent gain survives cancellation.
 */
static inline double ghl_pair_sum_sources(double a, double b, double net) {
  if(net < 0.0) {
    return (fmax(a, b) + net) + fmin(a, b);
  }
  return (a + b) + net;
}

/*
 * For two inverse channels, annihilation can cancel the larger loss.
 * Combine the terms in decreasing loss order, retaining the exponent of
 * the residual until the final unit conversion.
 */
static inline double ghl_pair_two_inverse_sources(
      ghl_scaled_positive gain,
      double plasmon,
      double brems,
      ghl_scaled_positive weight,
      double balance,
      double scale) {
  const ghl_scaled_positive larger
        = ghl_scaled_positive_from_double(fmax(plasmon, brems));
  const ghl_scaled_positive smaller
        = ghl_scaled_positive_from_double(fmin(plasmon, brems));
  const bool separate_emission = weight.exponent > DBL_MANT_DIG;
  if(!separate_emission) {
    weight = ghl_scaled_positive_from_double(-balance);
  }
  ghl_scaled_positive first_loss = ghl_scaled_positive_multiply(larger, weight);
  ghl_scaled_positive second_loss = ghl_scaled_positive_multiply(smaller, weight);
  first_loss.mantissa = -first_loss.mantissa;
  second_loss.mantissa = -second_loss.mantissa;
  ghl_scaled_positive net = ghl_scaled_positive_add(gain, first_loss);
  net = ghl_scaled_positive_add(net, second_loss);
  if(separate_emission) {
    // At large weights 1 - weight loses the emission from each channel.
    net = ghl_scaled_positive_add(net, larger);
    net = ghl_scaled_positive_add(net, smaller);
  }
  return ghl_scaled_to_double_times(net.mantissa, net.exponent, scale);
}

/*
 * For large weights the subtraction 1 - weight loses the unit gain.
 * At 2^53 the spacing above a binary64 weight reaches two.
 * Keep that gain separate until the forward channels and loss cancel.
 * With smaller weights, use the refined balance to preserve near-LTE rates.
 */
static inline double ghl_pair_scaled_net_times(
      ghl_scaled_positive a,
      ghl_scaled_positive b,
      ghl_scaled_positive reciprocal,
      ghl_scaled_positive weight,
      double balance,
      double scale) {
  if(balance >= 0.0) {
    const ghl_scaled_positive net = ghl_scaled_positive_multiply(
          reciprocal, ghl_scaled_positive_from_double(balance));
    const ghl_scaled_positive gain
          = ghl_scaled_positive_add(ghl_scaled_positive_add(a, b), net);
    return ghl_scaled_to_double_times(gain.mantissa, gain.exponent, scale);
  }

  const ghl_scaled_positive zero = { 0.0, 0 };
  ghl_scaled_positive extra = zero;
  if(weight.exponent > DBL_MANT_DIG) {
    extra = reciprocal;
  }
  else {
    weight = ghl_scaled_positive_from_double(-balance);
  }
  const ghl_scaled_positive loss = ghl_scaled_positive_multiply(reciprocal, weight);
  // Subtract the loss from the larger gain before aligning the smaller one.
  if(a.mantissa == 0.0 || b.mantissa == 0.0) {
    a = ghl_scaled_positive_add(a, b);
    b = extra;
    extra = zero;
  }
  if(b.mantissa == 0.0) {
    return ghl_scaled_positive_difference_times(a, loss, scale);
  }
  if(a.exponent < b.exponent || (a.exponent == b.exponent && a.mantissa < b.mantissa)) {
    const ghl_scaled_positive tmp = a;
    a = b;
    b = tmp;
  }
  const int exponent = a.exponent > loss.exponent ? a.exponent : loss.exponent;
  const double remainder = scalbn(a.mantissa, a.exponent - exponent)
                           - scalbn(loss.mantissa, loss.exponent - exponent);
  if(remainder == 0.0) {
    const ghl_scaled_positive gain = ghl_scaled_positive_add(b, extra);
    return ghl_scaled_to_double_times(gain.mantissa, gain.exponent, scale);
  }
  const double result = remainder + scalbn(b.mantissa, b.exponent - exponent);
  if(result == 0.0) {
    return ghl_scaled_to_double_times(extra.mantissa, extra.exponent, scale);
  }
  return ghl_scaled_to_double_times(
        result + scalbn(extra.mantissa, extra.exponent - exponent), exponent, scale);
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
  ghl_scaled_positive shared = { 0 }, only_forward = { 0 };
  // Annihilation contributes only to the forward gain.
  for(int c = ghl_nrpyleakage_pair_plasmon; c <= ghl_nrpyleakage_pair_bremsstrahlung;
      ++c) {
    const ghl_scaled_positive term = ghl_scaled_positive_from_double(eta[c]);
    if(nrpyl_pair_inverse_enabled(selection, c)) {
      shared = ghl_scaled_positive_add(shared, term);
    }
    else {
      only_forward = ghl_scaled_positive_add(only_forward, term);
    }
  }
  if(shared.mantissa == 0.0) {
    gain = ghl_scaled_positive_add(ghl_scaled_positive_add(gain, only_forward), shared);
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
  if(selection == ghl_pair_inverse_default && balance < 0.0) {
    return ghl_pair_two_inverse_sources(gain, eta[1], eta[2], weight, balance, scale);
  }
  return ghl_pair_scaled_net_times(gain, only_forward, shared, weight, balance, scale);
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
 * For number use the two populations. For energy use the partner
 * population and the local energy density. Both moments have the same
 * reciprocal weight. Cancel reciprocal emission against absorption before
 * adding a potentially much smaller forward-only contribution.
 */
static inline double ghl_pair_moment_source(
      unsigned int selection,
      const double eta[3],
      double forward,
      double first,
      double second,
      double first_eq,
      double second_eq) {
  const bool plasmon = (selection & ghl_pair_inverse_disable_plasmon) == 0;
  const bool brems = (selection & ghl_pair_inverse_disable_bremsstrahlung) == 0;
  const double only_forward = (plasmon ? 0.0 : eta[1]) + (brems ? 0.0 : eta[2]);
  const double reciprocal = (plasmon ? eta[1] : 0.0) + (brems ? eta[2] : 0.0);
  const double forward_emission = forward * eta[0];
  const bool forward_in_range = (eta[0] == 0.0) | nrpyl_isnormal(forward_emission);
  if(forward_in_range) {
    if(reciprocal == 0.0 || first == 0.0 || second == 0.0) {
      return forward_emission + only_forward + reciprocal;
    }

    const double u = first / first_eq, v = second / second_eq;
    const double ratio = u * v;
    if(nrpyl_isnormal(u) && nrpyl_isnormal(v) && nrpyl_isnormal(ratio)
       && ratio < 0x1p53) {
      const double balance = ghl_scaled_product_balance(
            1.0 - ratio, first, second, first_eq, second_eq);
      // With both inverses enabled, cancel annihilation against the larger
      // loss before applying the other one. Adding the rates first can
      // round the smaller coefficient away entirely.
      const double net_reciprocal = reciprocal * balance;
      const double result
            = selection == ghl_pair_inverse_default && balance < 0.0
                    ? (forward_emission + fmax(eta[1], eta[2]) * balance)
                            + fmin(eta[1], eta[2]) * balance
                    : ghl_pair_sum_sources(
                            forward_emission, only_forward, net_reciprocal);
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
  return ghl_pair_number_source_scaled(
        selection, eta, gain, first, second, first_eq, second_eq);
}

/*
 * Reciprocal energy opacity for validated moments. Keep intermediate
 * powers of two separate when the ordinary ratios leave the normal range.
 */
static inline double ghl_pair_extinction_terms(
      double pl,
      double br,
      double J_eq,
      double partner,
      double partner_eq) {
  if(partner == 0.0) {
    return 0.0;
  }
  const double reciprocal = pl + br;
  if(reciprocal == 0.0) {
    return 0.0;
  }
  const double rate = reciprocal / J_eq;
  const double occupancy = partner / partner_eq;
  if(nrpyl_isnormal(rate) && nrpyl_isnormal(occupancy)) {
    return rate * occupancy;
  }
  const ghl_scaled_positive emission = ghl_scaled_positive_add(
        ghl_scaled_positive_from_double(pl), ghl_scaled_positive_from_double(br));
  const ghl_scaled_positive scaled = ghl_scaled_positive_multiply(
        ghl_scaled_positive_ratio(emission, ghl_scaled_positive_from_double(J_eq)),
        ghl_scaled_positive_ratio(
              ghl_scaled_positive_from_double(partner),
              ghl_scaled_positive_from_double(partner_eq)));
  return scalbn(scaled.mantissa, scaled.exponent);
}

static inline double ghl_pair_extinction(
      unsigned int selection,
      const double eta[3],
      double J_eq,
      double partner,
      double partner_eq) {
  const double pl = (selection & ghl_pair_inverse_disable_plasmon) ? 0.0 : eta[1];
  const double br = (selection & ghl_pair_inverse_disable_bremsstrahlung) ? 0.0 : eta[2];
  return ghl_pair_extinction_terms(pl, br, J_eq, partner, partner_eq);
}
#endif
