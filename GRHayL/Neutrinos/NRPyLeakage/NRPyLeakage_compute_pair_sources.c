#include "NRPyLeakage_pair_range.h"
#include "NRPyLeakage_pair_forward_blocking.h"
#include "NRPyLeakage_pair_number_source.h"
#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <string.h>

#include "ghl_radiation.h"
#include "NRPyLeakage_scaled_positive.h"

/*
 * Instantaneous isotropic grey electron-flavor pair sources. This pure helper
 * uses the ordinary grey equations as its base:
 *   R   = sum of forward number gains minus enabled plasmon and brems losses,
 *   K_s = sum_{plasmon,brems} eta_E[s][c]/J_eq[s] * n_partner/n_eq[partner],
 *   Q_s = sum_c eta_E[s][c] - K_s*J[s],
 * and copies the base opacities, adding K_s/c converted to inverse GRHayL
 * length to the electron energy slots. It stores no material state, timestep,
 * closure, EOS query or cache and links no M1 or EOS symbols.
 *
 * Check the pointers, scalar inputs, and required equilibrium moments
 * before writing either output. An inactive coefficient contributes zero
 * even when its equilibrium moments vanish. An empty partner gives zero
 * inverse loss.
 */

/* Active-coefficient equilibrium positivity is validated by the caller. */
static ghl_scaled_positive
nrpyl_pair_scaled_ratio(const double numerator, const double denominator) {
  return ghl_scaled_positive_ratio(
        ghl_scaled_positive_from_double(numerator),
        ghl_scaled_positive_from_double(denominator));
}

static bool
nrpyl_pair_scaled_to_double(const ghl_scaled_positive x, double *restrict out) {
  *out = x.mantissa == 0.0 ? 0.0 : scalbn(x.mantissa, x.exponent);
  return robust_isfinite(*out);
}

static bool nrpyl_pair_input_invalid(const double x) {
  return !robust_isfinite(x) || x < 0.0;
}

/*
 * A subnormal intermediate can lose significand bits that a later large
 * multiplier would make significant again. DBL_MIN is the C floating-point
 * normal-range boundary, not a physical cutoff: route those intermediates
 * through the scaled evaluator rather than dropping their contribution.
 */
static bool nrpyl_pair_positive_normal(const double x) {
  return robust_isfinite(x) && x >= DBL_MIN;
}

/*
 * Plasmon and bremsstrahlung use the same density weight. Keep the
 * emission-only contribution even when the reciprocal process is at LTE.
 */
static double
nrpyl_other_pair_source(unsigned int selection, const double eta[3], double balance) {
  if(!(selection
       & (ghl_pair_inverse_disable_plasmon | ghl_pair_inverse_disable_bremsstrahlung))) {
    return (eta[1] + eta[2]) * balance;
  }
  return eta[1] * (nrpyl_pair_inverse_enabled(selection, 1) ? balance : 1.0)
         + eta[2] * (nrpyl_pair_inverse_enabled(selection, 2) ? balance : 1.0);
}

/* Subtract the populations before dividing to retain the difference near LTE. */
static double nrpyl_pair_dilution(const double n, const double n_eq) {
  return (n_eq - fmin(n, n_eq)) / n_eq;
}

/*
 * log(v + d*f) with v = 1-f and d = 1-min(n/n_eq,1).
 * In particular, the equilibrium log vacancy can be finite when v rounds
 * to zero, and a positive dilution can still recover the vacuum gain.
 */
static double nrpyl_pair_log_vacancy(
      const double odds,
      const double n,
      const double n_eq,
      const double occupation_bound,
      double *dilution) {
  *dilution = nrpyl_pair_dilution(n, n_eq);
  double log_vacancy;
  if(odds >= 80.) {
    /*
     * A nonzero difference of binary64 populations gives d >= 2^-54.
     * The omitted correction to log(d) is at most
     * exp(-odds)*(1-d)/d, below relative binary64 roundoff.
     */
    log_vacancy = *dilution > 0. ? log(*dilution) : -odds;
  }
  else {
    const double tail = nrpyl_pair_exp(-fabs(odds));
    const double normalizer = log1p(tail);
    if(odds > 0.) {
      log_vacancy = (*dilution > 0. ? log(*dilution + tail) : -odds) - normalizer;
    }
    else {
      log_vacancy = log1p(*dilution * tail) - normalizer;
    }
  }
  if(occupation_bound > 0.) {
    log_vacancy = fmax(log_vacancy, log1p(-occupation_bound));
  }
  return log_vacancy;
}

/*
 * Two ratios of positive binary64 inputs can multiply a reciprocal rate.
 * This bound also covers their sum over the two reciprocal channels.
 * Anything above it cannot be canceled to a representable result. Values
 * below its negative cannot affect a rounded binary64 output.
 */
static bool nrpyl_pair_scaled_from_log(double log_rate, ghl_scaled_positive *rate) {
  const int limit = 3 * DBL_MAX_EXP - 2 * (DBL_MIN_EXP - DBL_MANT_DIG) + 2;
  const double log2 = 0.69314718055994530942;
  if(log_rate >= limit * log2) {
    return false;
  }
  *rate = (ghl_scaled_positive){ 0 };
  if(log_rate > -limit * log2) {
    const int exponent = (int)floor(log_rate / log2);
    *rate = ghl_scaled_positive_from_double(exp(fma(-exponent, log2, log_rate)));
    rate->exponent += exponent;
  }
  return true;
}

static ghl_error_codes_t nrpyl_pair_log_forward(
      const ghl_nrpyleakage_pair_coefficients *coefficients,
      const ghl_nrpyleakage_pair_radiation *radiation,
      double rates[2],
      double *split) {
  const double log_number = coefficients->log_annihilation_number;
  const double log_energy = coefficients->log_annihilation_energy;
  const double *odds = coefficients->log_annihilation_odds;
  if((!robust_isfinite(log_number) && !nrpyl_is_negative_infinity(log_number))
     || (!robust_isfinite(log_energy) && !nrpyl_is_negative_infinity(log_energy))
     || robust_isnan(odds[0]) || robust_isnan(odds[1])) {
    return ghl_error_nrpyleakage_pair_invalid;
  }
  double dilution[2];
  const double electron = nrpyl_pair_log_vacancy(
        odds[0], radiation->n[0], coefficients->n_eq[0], radiation->max_occupation[0],
        &dilution[0]);
  const double positron = nrpyl_pair_log_vacancy(
        odds[1], radiation->n[1], coefficients->n_eq[1], radiation->max_occupation[1],
        &dilution[1]);
  const double blocking = electron + positron;
  *split
        = dilution[0] * dilution[1] * coefficients->annihilation_vacuum.energy_asymmetry;
  rates[0] = log_number + blocking;
  rates[1] = log_energy + blocking;
  return ghl_success;
}

/*
 * Evaluate validated inputs using separate significands and exponents.
 * Return false if an output is outside the representable range.
 */
static bool nrpyl_pair_evaluate_scaled(
      const ghl_nrpyleakage_pair_coefficients *restrict coefficients,
      const ghl_nrpyleakage_pair_radiation *restrict radiation,
      const ghl_scaled_positive forward[2],
      const bool energy_active[restrict 2],
      double energy_source[restrict 2],
      double extinction[restrict 2]) {
  for(int s = 0; s < 2; ++s) {
    if(!energy_active[s]) {
      energy_source[s] = 0.0;
      extinction[s] = 0.0;
      continue;
    }
    const int partner = 1 - s;
    const double *eta = coefficients->eta_E[s];
    ghl_scaled_positive emission = forward[s];
    ghl_scaled_positive reciprocal = { 0 };
    for(int c = ghl_nrpyleakage_pair_plasmon; c < ghl_nrpyleakage_pair_process_count;
        ++c) {
      const ghl_scaled_positive rate = ghl_scaled_positive_from_double(eta[c]);
      if(nrpyl_pair_inverse_enabled(coefficients->pair_inverse, c)) {
        reciprocal = ghl_scaled_positive_add(reciprocal, rate);
      }
      else {
        emission = ghl_scaled_positive_add(emission, rate);
      }
    }
    ghl_scaled_positive k = { 0 }, loss_weight = { 0 };
    if(reciprocal.mantissa > 0.0 && radiation->n[partner] > 0.0) {
      const ghl_scaled_positive occupancy = nrpyl_pair_scaled_ratio(
            radiation->n[partner], coefficients->n_eq[partner]);
      k = ghl_scaled_positive_multiply(
            occupancy,
            ghl_scaled_positive_ratio(
                  reciprocal, ghl_scaled_positive_from_double(coefficients->J_eq[s])));
      loss_weight = ghl_scaled_positive_multiply(
            occupancy, nrpyl_pair_scaled_ratio(radiation->J[s], coefficients->J_eq[s]));
    }
    if(!nrpyl_pair_scaled_to_double(k, &extinction[s])) {
      return false;
    }
    /*
     * Combine reciprocal gains and losses before adding the forward-only
     * emission, which can be much smaller than either term near LTE.
     */
    const ghl_scaled_positive one = ghl_scaled_positive_from_double(1.0);
    const double balance = ghl_scaled_product_balance(
          ghl_scaled_positive_difference(one, loss_weight), radiation->n[partner],
          radiation->J[s], coefficients->n_eq[partner], coefficients->J_eq[s]);
    if(robust_isfinite(balance)) {
      const ghl_scaled_positive net = ghl_scaled_positive_multiply(
            reciprocal, ghl_scaled_positive_from_double(fabs(balance)));
      energy_source[s] = balance < 0.0 ? ghl_scaled_positive_difference(emission, net)
                                       : ghl_scaled_positive_difference(
                                               ghl_scaled_positive_add(emission, net),
                                               (ghl_scaled_positive){ 0 });
    }
    else {
      energy_source[s] = ghl_scaled_positive_difference(
            ghl_scaled_positive_add(emission, reciprocal),
            ghl_scaled_positive_multiply(reciprocal, loss_weight));
    }
    if(!robust_isfinite(energy_source[s])) {
      return false;
    }
  }
  return true;
}

ghl_error_codes_t NRPyLeakage_compute_pair_sources_with_number_scale(
      const ghl_nrpyleakage_pair_coefficients *restrict coefficients,
      const ghl_nrpyleakage_pair_radiation *restrict radiation,
      const ghl_neutrino_opacities *restrict base_opacities,
      double number_scale,
      ghl_nrpyleakage_pair_sources *restrict sources,
      ghl_neutrino_opacities *restrict transport_opacities) {

  if(coefficients == NULL || radiation == NULL || base_opacities == NULL
     || sources == NULL || transport_opacities == NULL
     || !ghl_pair_inverse_valid(coefficients->pair_inverse)) {
    return ghl_error_nrpyleakage_pair_invalid;
  }

  /*
   * Check that the supplied scalars and base opacities are finite and
   * nonnegative before writing either output.
   */
  for(int c = 0; c < ghl_nrpyleakage_pair_process_count; ++c) {
    if(nrpyl_pair_input_invalid(coefficients->eta_N[c])
       || nrpyl_pair_input_invalid(coefficients->eta_E[0][c])
       || nrpyl_pair_input_invalid(coefficients->eta_E[1][c])) {
      return ghl_error_nrpyleakage_pair_invalid;
    }
  }
  for(int s = 0; s < 2; ++s) {
    if(nrpyl_pair_input_invalid(coefficients->n_eq[s])
       || nrpyl_pair_input_invalid(coefficients->J_eq[s])
       || nrpyl_pair_input_invalid(radiation->n[s])
       || nrpyl_pair_input_invalid(radiation->J[s])) {
      return ghl_error_nrpyleakage_pair_invalid;
    }
  }
  if(nrpyl_pair_input_invalid(base_opacities->nue[0])
     || nrpyl_pair_input_invalid(base_opacities->nue[1])
     || nrpyl_pair_input_invalid(base_opacities->anue[0])
     || nrpyl_pair_input_invalid(base_opacities->anue[1])
     || nrpyl_pair_input_invalid(base_opacities->nux[0])
     || nrpyl_pair_input_invalid(base_opacities->nux[1])) {
    return ghl_error_nrpyleakage_pair_invalid;
  }

  const unsigned int selection = coefficients->pair_inverse;
  const bool number_active = coefficients->eta_N[0] > 0.0 || coefficients->eta_N[1] > 0.0
                             || coefficients->eta_N[2] > 0.0;
  bool energy_active[2]
        = { coefficients->eta_E[0][0] > 0.0 || coefficients->eta_E[0][1] > 0.0
                  || coefficients->eta_E[0][2] > 0.0,
            coefficients->eta_E[1][0] > 0.0 || coefficients->eta_E[1][1] > 0.0
                  || coefficients->eta_E[1][2] > 0.0 };

  /*
   * Corresponding positive equilibrium targets are required for every active
   * coefficient, including under an empty actual partner, so the transport
   * boundary stays consistent. Inactive coefficients may carry zero targets.
   * These checks precede the empty-partner shortcut below.
   */
  if(number_active && !(coefficients->n_eq[0] > 0.0 && coefficients->n_eq[1] > 0.0)) {
    return ghl_error_nrpyleakage_pair_invalid;
  }
  for(int s = 0; s < 2; ++s) {
    if(energy_active[s]
       && !(coefficients->J_eq[s] > 0.0 && coefficients->n_eq[1 - s] > 0.0)) {
      return ghl_error_nrpyleakage_pair_invalid;
    }
  }

  const bool annihilation_active
        = coefficients->eta_N[0] > 0.0 || coefficients->eta_E[0][0] > 0.0
          || coefficients->eta_E[1][0] > 0.0 || coefficients->has_log_annihilation;
  bool ordinary_ok = true;
  bool scale_forward = false;
  double vacancy[2] = { 1.0, 1.0 };
  double energy_factor[2] = { 1.0, 1.0 };
  double forward_ratios[3] = { 1.0, 1.0, 1.0 };
  if(annihilation_active) {
    for(int s = 0; s < 2; ++s) {
      const double occupation = radiation->max_occupation[s];
      const bool valid_occupation
            = robust_isfinite(occupation) & (occupation >= 0.0) & (occupation <= 1.0);
      if(!(coefficients->n_eq[s] > 0.0 && coefficients->J_eq[s] > 0.0)
         || !valid_occupation
         || ((radiation->n[s] == 0.0) != (radiation->J[s] == 0.0))) {
        return ghl_error_nrpyleakage_pair_invalid;
      }
    }
    const ghl_nrpyleakage_pair_vacuum *vacuum = &coefficients->annihilation_vacuum;
    /*
     * Both vacuum energy factors, 1 +/- asymmetry, must be positive
     * even when the supplied populations happen to be at equilibrium.
     */
    const double asymmetry = vacuum->energy_asymmetry;
    const bool valid_asymmetry = robust_isfinite(asymmetry) & (fabs(asymmetry) < 1.0);
    if(nrpyl_pair_input_invalid(vacuum->unblocking[0])
       || nrpyl_pair_input_invalid(vacuum->unblocking[1]) || !valid_asymmetry) {
      return ghl_error_nrpyleakage_pair_invalid;
    }
    if(!coefficients->has_log_annihilation
       && (vacuum->unblocking[0] != 0.0 || vacuum->unblocking[1] != 0.0
           || vacuum->energy_asymmetry != 0.0)) {
      const double dilution[2] = {
        nrpyl_pair_dilution(radiation->n[0], coefficients->n_eq[0]),
        nrpyl_pair_dilution(radiation->n[1], coefficients->n_eq[1]),
      };
      const double split = ghl_pair_forward_factors(
            vacuum, dilution, radiation->max_occupation, vacancy);
      energy_factor[0] = 1.0 + split;
      energy_factor[1] = 1.0 - split;
      forward_ratios[0] = vacancy[0] * vacancy[1];
      forward_ratios[1] = forward_ratios[0] * energy_factor[0];
      forward_ratios[2] = forward_ratios[0] * energy_factor[1];
      scale_forward = !robust_isfinite(forward_ratios[0])
                      || !robust_isfinite(forward_ratios[1])
                      || !robust_isfinite(forward_ratios[2]);
    }
  }

  if(!robust_isfinite(number_scale) || number_scale <= 0.0) {
    return ghl_error_nrpyleakage_pair_invalid;
  }

  double number_source;
  double final_number_scale = number_scale;
  double energy_source[2] = { 0.0, 0.0 };
  double extinction[2] = { 0.0, 0.0 };
  double forward_number[3], forward_energy[2][3];
  const double *eta_N = coefficients->eta_N;
  const double *eta_E[2] = { coefficients->eta_E[0], coefficients->eta_E[1] };
  if(scale_forward) {
    /*
     * Apply the emissivity before rounding the enhanced gain to binary64.
     * The vacancy product alone may overflow even for a small final gain.
     */
    const ghl_scaled_positive weight = ghl_scaled_positive_multiply(
          ghl_scaled_positive_from_double(vacancy[0]),
          ghl_scaled_positive_from_double(vacancy[1]));
    const ghl_scaled_positive gain = ghl_scaled_positive_multiply(
          weight, ghl_scaled_positive_from_double(eta_N[0]));
    ghl_scaled_positive forward[2];
    for(int s = 0; s < 2; ++s) {
      forward[s] = ghl_scaled_positive_multiply(
            ghl_scaled_positive_multiply(
                  weight, ghl_scaled_positive_from_double(energy_factor[s])),
            ghl_scaled_positive_from_double(eta_E[s][0]));
    }
    number_source = ghl_pair_number_source_scaled_times(
          selection, eta_N, gain, radiation->n[0], radiation->n[1],
          coefficients->n_eq[0], coefficients->n_eq[1], number_scale);
    if((number_scale == 1.0 && !robust_isfinite(number_source))
       || !nrpyl_pair_evaluate_scaled(
             coefficients, radiation, forward, energy_active, energy_source,
             extinction)) {
      return ghl_error_nrpyleakage_nonfinite_output;
    }
    final_number_scale = 1.0;
    goto publish;
  }
  if(coefficients->has_log_annihilation) {
    double log_forward[2], split;
    const ghl_error_codes_t error
          = nrpyl_pair_log_forward(coefficients, radiation, log_forward, &split);
    if(error != ghl_success) {
      return error;
    }
    const double mean_energy = nrpyl_pair_exp(log_forward[1]);
    const double gains[3] = { nrpyl_pair_exp(log_forward[0]), mean_energy * (1. + split),
                              mean_energy * (1. - split) };
    if(nrpyl_isnormal(gains[0]) && nrpyl_isnormal(gains[1])
       && nrpyl_isnormal(gains[2])) {
      /*
       * The logarithms recovered ordinary forward coefficients. Use the
       * same reciprocal fast path as an ordinary material packet.
       */
      memcpy(forward_number, eta_N, sizeof forward_number);
      memcpy(forward_energy, coefficients->eta_E, sizeof forward_energy);
      forward_number[0] = gains[0];
      forward_energy[0][0] = gains[1];
      forward_energy[1][0] = gains[2];
      eta_N = forward_number;
      eta_E[0] = forward_energy[0];
      eta_E[1] = forward_energy[1];
      energy_active[0] = energy_active[1] = true;
    }
    else {
      ghl_scaled_positive forward[3];
      if(!nrpyl_pair_scaled_from_log(log_forward[0], &forward[0])
         || !nrpyl_pair_scaled_from_log(log_forward[1] + log1p(split), &forward[1])
         || !nrpyl_pair_scaled_from_log(log_forward[1] + log1p(-split), &forward[2])) {
        return ghl_error_nrpyleakage_nonfinite_output;
      }
      number_source = ghl_pair_number_source_scaled(
            selection, eta_N, forward[0], radiation->n[0], radiation->n[1],
            coefficients->n_eq[0], coefficients->n_eq[1]);
      if((number_scale == 1.0 && !robust_isfinite(number_source))
         || !nrpyl_pair_evaluate_scaled(
               coefficients, radiation, forward + 1, (bool[2]){ true, true },
               energy_source, extinction)) {
        return ghl_error_nrpyleakage_nonfinite_output;
      }
      if(number_scale != 1.0 && !nrpyl_isnormal(number_source)) {
        number_source = ghl_pair_number_source_scaled_times(
              selection, eta_N, forward[0], radiation->n[0], radiation->n[1],
              coefficients->n_eq[0], coefficients->n_eq[1], number_scale);
        final_number_scale = 1.0;
      }
      goto publish;
    }
  }

  /*
   * Use scaled arithmetic if a positive intermediate leaves the normal
   * range or a result is nonfinite.
   */
  number_source = ghl_pair_number_source(
        selection, eta_N, forward_ratios[0], radiation->n[0], radiation->n[1],
        coefficients->n_eq[0], coefficients->n_eq[1]);
  if(number_scale == 1.0 && !robust_isfinite(number_source)) {
    return ghl_error_nrpyleakage_nonfinite_output;
  }
  if(number_scale != 1.0 && !nrpyl_isnormal(number_source)
     && (eta_N[0] != 0.0 || eta_N[1] != 0.0 || eta_N[2] != 0.0)) {
    /*
     * A linear coefficient can also lose a representable gain or loss
     * when its population factor is applied and rounded in CGS.
     */
    const ghl_scaled_positive forward = ghl_scaled_positive_multiply(
          ghl_scaled_positive_from_double(eta_N[0]),
          ghl_scaled_positive_from_double(forward_ratios[0]));
    number_source = ghl_pair_number_source_scaled_times(
          selection, eta_N, forward, radiation->n[0], radiation->n[1],
          coefficients->n_eq[0], coefficients->n_eq[1], number_scale);
    final_number_scale = 1.0;
  }
  for(int s = 0; s < 2; ++s) {
    if(!energy_active[s]) {
      continue;
    }
    const int partner = 1 - s;
    const double *eta = eta_E[s];
    const double reciprocal
          = (nrpyl_pair_inverse_enabled(selection, ghl_nrpyleakage_pair_plasmon)
                   ? eta[ghl_nrpyleakage_pair_plasmon]
                   : 0.0)
            + (nrpyl_pair_inverse_enabled(selection, ghl_nrpyleakage_pair_bremsstrahlung)
                     ? eta[ghl_nrpyleakage_pair_bremsstrahlung]
                     : 0.0);
    double balance = 1.0;
    if(reciprocal > 0.0 && radiation->n[partner] > 0.0) {
      const double occupancy = radiation->n[partner] / coefficients->n_eq[partner];
      const double rate = reciprocal / coefficients->J_eq[s];
      extinction[s] = rate * occupancy;
      ordinary_ok &= nrpyl_pair_positive_normal(reciprocal)
                     && nrpyl_pair_positive_normal(rate)
                     && nrpyl_pair_positive_normal(occupancy)
                     && nrpyl_pair_positive_normal(extinction[s]);
      if(radiation->J[s] > 0.0) {
        const double energy_ratio = radiation->J[s] / coefficients->J_eq[s];
        const double weight = occupancy * energy_ratio;
        ordinary_ok &= nrpyl_pair_positive_normal(energy_ratio)
                       && nrpyl_pair_positive_normal(weight);
        balance = ghl_scaled_product_balance(
              1.0 - weight, radiation->n[partner], radiation->J[s],
              coefficients->n_eq[partner], coefficients->J_eq[s]);
      }
    }
    const double forward = eta[0] * forward_ratios[s + 1];
    const double net_reciprocal = reciprocal * balance;
    // Keep nonzero terms in scaled arithmetic if either product rounds too early.
    ordinary_ok &= eta[0] == 0.0 || nrpyl_isnormal(forward);
    ordinary_ok &= reciprocal == 0.0 || balance == 0.0 || nrpyl_isnormal(net_reciprocal);
    energy_source[s] = forward + nrpyl_other_pair_source(selection, eta, balance);
  }

  ordinary_ok &= robust_isfinite(energy_source[0]) && robust_isfinite(energy_source[1])
                 && robust_isfinite(extinction[0]) && robust_isfinite(extinction[1]);

  if(!ordinary_ok) {
    ghl_scaled_positive forward[2];
    for(int s = 0; s < 2; ++s) {
      forward[s] = ghl_scaled_positive_multiply(
            ghl_scaled_positive_from_double(eta_E[s][0]),
            ghl_scaled_positive_from_double(forward_ratios[s + 1]));
    }
    if(!nrpyl_pair_evaluate_scaled(
             coefficients, radiation, forward, energy_active, energy_source,
             extinction)) {
      return ghl_error_nrpyleakage_nonfinite_output;
    }
  }

publish:;
  /*
   * K_s/c converted to inverse GRHayL length; the folded conversion ratio
   * keeps this addition range-safe for every finite extinction.
   */
  const double kappa_per_rate = NRPyLeakage_units_geom_to_cgs_L / NRPyLeakage_c_light;
  const double kappa_nue_energy
        = base_opacities->nue[1] + extinction[0] * kappa_per_rate;
  const double kappa_anue_energy
        = base_opacities->anue[1] + extinction[1] * kappa_per_rate;
  if(!robust_isfinite(kappa_nue_energy) || !robust_isfinite(kappa_anue_energy)) {
    return ghl_error_nrpyleakage_nonfinite_output;
  }

  /* Write both outputs after all checks succeed. */
  const double final_number_source = number_source * final_number_scale;
  if(!robust_isfinite(final_number_source)) {
    return ghl_error_nrpyleakage_pair_number_range;
  }
  sources->number_source = final_number_source;
  sources->energy_source[0] = energy_source[0];
  sources->energy_source[1] = energy_source[1];
  sources->extinction[0] = extinction[0];
  sources->extinction[1] = extinction[1];

  transport_opacities->nue[0] = base_opacities->nue[0];
  transport_opacities->nue[1] = kappa_nue_energy;
  transport_opacities->anue[0] = base_opacities->anue[0];
  transport_opacities->anue[1] = kappa_anue_energy;
  transport_opacities->nux[0] = base_opacities->nux[0];
  transport_opacities->nux[1] = base_opacities->nux[1];

  return ghl_success;
}

ghl_error_codes_t NRPyLeakage_compute_pair_sources(
      const ghl_nrpyleakage_pair_coefficients *restrict coefficients,
      const ghl_nrpyleakage_pair_radiation *restrict radiation,
      const ghl_neutrino_opacities *restrict base_opacities,
      ghl_nrpyleakage_pair_sources *restrict sources,
      ghl_neutrino_opacities *restrict transport_opacities) {
  return NRPyLeakage_compute_pair_sources_with_number_scale(
        coefficients, radiation, base_opacities, 1.0, sources, transport_opacities);
}
