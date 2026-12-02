#include "ghl_pair_forward_blocking.h"
#include "ghl_pair_number_source.h"
#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stddef.h>

#include "ghl_radiation.h"
#include "ghl_scaled_positive.h"

/*
 * Instantaneous isotropic grey electron-flavor pair sources. This pure helper
 * uses the ordinary grey equations as its base:
 *   R   = sum of forward number gains minus enabled plasmon and brems losses,
 *   K_s = sum_{plasmon,brems} eta_E[s][c]/J_eq[s] * n_partner/n_eq[partner],
 *   Q_s = sum_c eta_E[s][c] - K_s*J[s],
 * and copies the base opacities, adding K_s/c converted to inverse GRHayL
 * length to the electron energy slots. It owns no material state, timestep,
 * closure, EOS query or cache and links no M1 or EOS symbols.
 *
 * Validation is transactional: pointer, finite/nonnegative and documented
 * active-coefficient equilibrium requirements are checked before any write,
 * and BOTH output objects remain unchanged on any error. Inactive
 * coefficients contribute exact zeros even for zero equilibrium targets; an
 * empty actual partner gives zero inverse loss. No caps, tolerances or floors
 * are applied.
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

/* A subnormal intermediate can lose significand bits that a later large
 * multiplier would make significant again. DBL_MIN is the C floating-point
 * normal-range boundary, not a physical cutoff: route those intermediates
 * through the scaled evaluator rather than dropping their contribution. */
static bool nrpyl_pair_positive_normal(const double x) {
  return robust_isfinite(x) && x >= DBL_MIN;
}

/* Plasmon and bremsstrahlung use the same density weight. Keep the
 * emission-only contribution even when the reciprocal process is at LTE. */
static double nrpyl_other_pair_source(unsigned int selection, const double eta[3], double loss) {
  if(!(selection & (ghl_pair_inverse_disable_plasmon | ghl_pair_inverse_disable_bremsstrahlung))) {
    return (eta[1] + eta[2]) * (1.0 - loss);
  }
  return eta[1] * (ghl_pair_inverse_enabled(selection, 1) ? 1.0 - loss : 1.0)
         + eta[2] * (ghl_pair_inverse_enabled(selection, 2) ? 1.0 - loss : 1.0);
}

/* Range-safe evaluation after full input validation; false when a required
 * result is unrepresentable. Shares the fast path's validated state. */
static bool nrpyl_pair_evaluate_scaled(
      const ghl_nrpyleakage_pair_coefficients *restrict coefficients,
      const ghl_nrpyleakage_pair_radiation *restrict radiation,
      const double forward_ratios[3],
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
    ghl_scaled_positive emission = ghl_scaled_positive_multiply(
          ghl_scaled_positive_from_double(eta[0]), ghl_scaled_positive_from_double(forward_ratios[s + 1]));
    ghl_scaled_positive reciprocal = { 0 };
    for(int c = ghl_nrpyleakage_pair_plasmon; c < ghl_nrpyleakage_pair_process_count; ++c) {
      const ghl_scaled_positive rate = ghl_scaled_positive_from_double(eta[c]);
      if(ghl_pair_inverse_enabled(coefficients->pair_inverse, c)) {
        reciprocal = ghl_scaled_positive_add(reciprocal, rate);
      }
      else {
        emission = ghl_scaled_positive_add(emission, rate);
      }
    }
    ghl_scaled_positive k = { 0 }, loss_weight = { 0 };
    if(reciprocal.mantissa > 0.0 && radiation->n[partner] > 0.0) {
      const ghl_scaled_positive occupancy = nrpyl_pair_scaled_ratio(radiation->n[partner], coefficients->n_eq[partner]);
      k = ghl_scaled_positive_multiply(occupancy, ghl_scaled_positive_ratio(
            reciprocal, ghl_scaled_positive_from_double(coefficients->J_eq[s])));
      loss_weight = ghl_scaled_positive_multiply(occupancy,
            nrpyl_pair_scaled_ratio(radiation->J[s], coefficients->J_eq[s]));
    }
    if(!nrpyl_pair_scaled_to_double(k, &extinction[s])) {
      return false;
    }
    /* Combine reciprocal gains and losses before adding the forward-only
     * emission, which can be much smaller than either term near LTE. */
    const ghl_scaled_positive one = ghl_scaled_positive_from_double(1.0);
    const double balance = ghl_scaled_positive_difference(one, loss_weight);
    if(isfinite(balance)) {
      const ghl_scaled_positive net = ghl_scaled_positive_multiply(
            reciprocal, ghl_scaled_positive_from_double(fabs(balance)));
      energy_source[s] = balance < 0.0 ? ghl_scaled_positive_difference(emission, net)
                         : ghl_scaled_positive_difference(ghl_scaled_positive_add(emission, net),
                                                         (ghl_scaled_positive){ 0 });
    }
    else {
      energy_source[s] = ghl_scaled_positive_difference(ghl_scaled_positive_add(emission, reciprocal),
                                   ghl_scaled_positive_multiply(reciprocal, loss_weight));
    }
    if(!robust_isfinite(energy_source[s])) {
      return false;
    }
  }
  return true;
}

ghl_error_codes_t NRPyLeakage_compute_pair_sources(
      const ghl_nrpyleakage_pair_coefficients *restrict coefficients,
      const ghl_nrpyleakage_pair_radiation *restrict radiation,
      const ghl_neutrino_opacities *restrict base_opacities,
      ghl_nrpyleakage_pair_sources *restrict sources,
      ghl_neutrino_opacities *restrict transport_opacities) {

  if(coefficients == NULL || radiation == NULL || base_opacities == NULL
     || sources == NULL || transport_opacities == NULL
     || !ghl_pair_inverse_valid(coefficients->pair_inverse)) {
    return ghl_error_nrpyleakage_pair_invalid;
  }

  /* Finite nonnegative validation of every supplied scalar, including all
   * six base opacities, before any output is touched. */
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
  const bool energy_active[2]
        = { coefficients->eta_E[0][0] > 0.0 || coefficients->eta_E[0][1] > 0.0
                  || coefficients->eta_E[0][2] > 0.0,
            coefficients->eta_E[1][0] > 0.0 || coefficients->eta_E[1][1] > 0.0
                  || coefficients->eta_E[1][2] > 0.0 };

  /* Corresponding positive equilibrium targets are required for every active
   * coefficient, including under an empty actual partner, so the transport
   * boundary stays consistent. Inactive coefficients may carry zero targets.
   * These checks precede the empty-partner shortcut below. */
  if(number_active && !(coefficients->n_eq[0] > 0.0 && coefficients->n_eq[1] > 0.0)) {
    return ghl_error_nrpyleakage_pair_invalid;
  }
  for(int s = 0; s < 2; ++s) {
    if(energy_active[s]
       && !(coefficients->J_eq[s] > 0.0 && coefficients->n_eq[1 - s] > 0.0)) {
      return ghl_error_nrpyleakage_pair_invalid;
    }
  }

  const bool annihilation_active = coefficients->eta_N[0] > 0.0
                                   || coefficients->eta_E[0][0] > 0.0
                                   || coefficients->eta_E[1][0] > 0.0;
  bool ordinary_ok = true;
  double forward_ratios[3] = { 1.0, 1.0, 1.0 };
  if(annihilation_active) {
    for(int s = 0; s < 2; ++s) {
      if(!(robust_isfinite(coefficients->n_eq[s]) && coefficients->n_eq[s] > 0.0
           && robust_isfinite(coefficients->J_eq[s]) && coefficients->J_eq[s] > 0.0)
         || !(radiation->max_occupation[s] >= 0.0 && radiation->max_occupation[s] <= 1.0)
         || ((radiation->n[s] == 0.0) != (radiation->J[s] == 0.0))) {
        return ghl_error_nrpyleakage_pair_invalid;
      }
    }
    const ghl_nrpyleakage_pair_vacuum *vacuum = &coefficients->annihilation_vacuum;
    if(vacuum->unblocking[0] != 0.0 || vacuum->unblocking[1] != 0.0
       || vacuum->energy_asymmetry != 0.0) {
      const double ann_number[2] = { radiation->n[0] / coefficients->n_eq[0],
                                     radiation->n[1] / coefficients->n_eq[1] };
      ghl_pair_forward_ratios(
            vacuum, ann_number, radiation->max_occupation, forward_ratios);
      for(int m = 0; m < 3; ++m) {
        if(!robust_isfinite(forward_ratios[m]) || !(forward_ratios[m] > 0.0)) {
          return ghl_error_nrpyleakage_pair_invalid;
        }
      }
    }
  }

  /* Ordinary fast double path. A nonnormal positive-structured intermediate
   * or any nonfinite result redirects the evaluation to the scaled path. */
  const double number_source = ghl_pair_number_source(
        selection, coefficients->eta_N, forward_ratios[0], radiation->n[0],
        radiation->n[1], coefficients->n_eq[0], coefficients->n_eq[1]);
  if(!robust_isfinite(number_source)) {
    return ghl_error_nrpyleakage_nonfinite_output;
  }
  double energy_source[2] = { 0.0, 0.0 };
  double extinction[2] = { 0.0, 0.0 };
  for(int s = 0; s < 2; ++s) {
    if(!energy_active[s]) {
      continue;
    }
    const int partner = 1 - s;
    const double *eta = coefficients->eta_E[s];
    double selected[3];
    const double *chosen = ghl_pair_inverse_emissivities(selection, eta, selected);
    const double reciprocal = chosen[1] + chosen[2];
    double weight = 0.0;
    if(reciprocal > 0.0 && radiation->n[partner] > 0.0) {
      const double occupancy = radiation->n[partner] / coefficients->n_eq[partner];
      const double rate = reciprocal / coefficients->J_eq[s];
      extinction[s] = rate * occupancy;
      ordinary_ok &= nrpyl_pair_positive_normal(reciprocal) && nrpyl_pair_positive_normal(rate)
                     && nrpyl_pair_positive_normal(occupancy) && nrpyl_pair_positive_normal(extinction[s]);
      if(radiation->J[s] > 0.0) {
        const double energy_ratio = radiation->J[s] / coefficients->J_eq[s];
        weight = occupancy * energy_ratio;
        ordinary_ok &= nrpyl_pair_positive_normal(energy_ratio) && nrpyl_pair_positive_normal(weight);
      }
    }
    energy_source[s] = eta[0] * forward_ratios[s + 1] + nrpyl_other_pair_source(selection, eta, weight);
  }

  ordinary_ok &= robust_isfinite(energy_source[0])
                 && robust_isfinite(energy_source[1]) && robust_isfinite(extinction[0])
                 && robust_isfinite(extinction[1]);

  if(!ordinary_ok
     && !nrpyl_pair_evaluate_scaled(
           coefficients, radiation, forward_ratios, energy_active, energy_source, extinction)) {
    return ghl_error_nrpyleakage_nonfinite_output;
  }

  /* K_s/c converted to inverse GRHayL length; the folded conversion ratio
   * keeps this addition range-safe for every finite extinction. */
  const double kappa_per_rate = NRPyLeakage_units_geom_to_cgs_L / NRPyLeakage_c_light;
  const double kappa_nue_energy
        = base_opacities->nue[1] + extinction[0] * kappa_per_rate;
  const double kappa_anue_energy
        = base_opacities->anue[1] + extinction[1] * kappa_per_rate;
  if(!robust_isfinite(kappa_nue_energy) || !robust_isfinite(kappa_anue_energy)) {
    return ghl_error_nrpyleakage_nonfinite_output;
  }

  /* Single publication point: both outputs stay unchanged on any error. */
  sources->number_source = number_source;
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

ghl_error_codes_t NRPyLeakage_compute_energy_weighted_pair_sources(
      const ghl_nrpyleakage_pair_coefficients *restrict coefficients,
      const ghl_nrpyleakage_pair_radiation *restrict radiation,
      const ghl_neutrino_opacities *restrict base_opacities,
      ghl_nrpyleakage_pair_sources *restrict sources,
      ghl_neutrino_opacities *restrict transport_opacities) {
  return NRPyLeakage_compute_pair_sources(
        coefficients, radiation, base_opacities, sources, transport_opacities);
}
