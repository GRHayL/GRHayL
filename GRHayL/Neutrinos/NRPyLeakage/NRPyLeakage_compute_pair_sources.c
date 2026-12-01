#include "ghl_pair_forward_blocking.h"
#include "ghl_pair_inverse_width.h"
#include "ghl_pair_number_blocking.h"
#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stddef.h>

#include "ghl_radiation.h"
#include "ghl_scaled_positive.h"

/*
 * Instantaneous isotropic grey electron-flavor pair sources. This pure helper
 * uses the ordinary grey equations as its base:
 *   R   = sum_c eta_N[c] * (1 - n_e*n_a/(n_eq_e*n_eq_a)),
 *   K_s = sum_c eta_E[s][c]/J_eq[s] * n_partner/n_eq[partner],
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

static bool nrpyl_pair_scaled_sub_to_double(
      const ghl_scaled_positive a,
      const ghl_scaled_positive b,
      double *restrict out) {
  *out = ghl_scaled_positive_difference(a, b);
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

/* Range-safe evaluation after full input validation; false when a required
 * result is unrepresentable. Shares the fast path's validated state. */
static bool nrpyl_pair_evaluate_scaled(
      const ghl_nrpyleakage_pair_coefficients *restrict coefficients,
      const ghl_nrpyleakage_pair_radiation *restrict radiation,
      const bool annihilation_active,
      const double width_factors[2],
      const double forward_ratios[3],
      const double inverse[3],
      const bool number_active,
      const bool energy_active[restrict 2],
      double *restrict number_source,
      double energy_source[restrict 2],
      double extinction[restrict 2]) {
  if(number_active) {
    ghl_scaled_positive emission = { 0.0, 0 };
    for(int c = 0; c < ghl_nrpyleakage_pair_process_count; ++c) {
      ghl_scaled_positive gain = ghl_scaled_positive_from_double(coefficients->eta_N[c]);
      if(c == ghl_nrpyleakage_pair_annihilation && forward_ratios[0] != 1.0) {
        gain = ghl_scaled_positive_multiply(
              gain, ghl_scaled_positive_from_double(forward_ratios[0]));
      }
      emission = ghl_scaled_positive_add(emission, gain);
    }
    ghl_scaled_positive absorption = { 0.0, 0 };
    if(radiation->n[0] > 0.0 && radiation->n[1] > 0.0) {
      const ghl_scaled_positive ratio = ghl_scaled_positive_multiply(
            nrpyl_pair_scaled_ratio(radiation->n[0], coefficients->n_eq[0]),
            nrpyl_pair_scaled_ratio(radiation->n[1], coefficients->n_eq[1]));
      if(annihilation_active) {
        const ghl_scaled_positive energy_ratio = ghl_scaled_positive_multiply(
              nrpyl_pair_scaled_ratio(radiation->J[0], coefficients->J_eq[0]),
              nrpyl_pair_scaled_ratio(radiation->J[1], coefficients->J_eq[1]));
        ghl_scaled_positive number_ann = ghl_scaled_positive_from_double(inverse[0]);
        if(coefficients->inverse_annihilation.unblocked_number == 0.0
           && coefficients->eta_N[0] > 0.0
           && coefficients->annihilation_number_unblocking_excess > 0.0) {
          const double hard = ghl_pair_scaled_hard_fraction(
                ghl_scaled_positive_ratio(energy_ratio, ratio));
          const double factor
                = ghl_pair_inverse_number_bound(
                        coefficients->annihilation_number_blocking_scale, radiation->n,
                        radiation->J, radiation->max_occupation,
                        coefficients->annihilation_number_unblocking_excess, hard)
                        .factor;
          number_ann = ghl_scaled_positive_multiply(
                number_ann, ghl_scaled_positive_from_double(factor));
        }
        const ghl_scaled_positive number_other = ghl_scaled_positive_add(
              ghl_scaled_positive_from_double(coefficients->eta_N[1]),
              ghl_scaled_positive_from_double(coefficients->eta_N[2]));
        absorption = ghl_scaled_positive_add(
              ghl_scaled_positive_multiply(number_other, ratio),
              ghl_scaled_positive_multiply(number_ann, energy_ratio));
      }
      else {
        absorption = ghl_scaled_positive_multiply(emission, ratio);
      }
    }
    if(!nrpyl_pair_scaled_sub_to_double(emission, absorption, number_source)) {
      return false;
    }
  }
  else {
    *number_source = 0.0;
  }

  for(int s = 0; s < 2; ++s) {
    if(!energy_active[s]) {
      energy_source[s] = 0.0;
      extinction[s] = 0.0;
      continue;
    }
    const int partner = 1 - s;
    ghl_scaled_positive emission = { 0.0, 0 }, k = { 0.0, 0 };
    ghl_scaled_positive unweighted_rate = { 0.0, 0 };
    for(int c = 0; c < ghl_nrpyleakage_pair_process_count; ++c) {
      ghl_scaled_positive gain
            = ghl_scaled_positive_from_double(coefficients->eta_E[s][c]);
      if(c == ghl_nrpyleakage_pair_annihilation && forward_ratios[s + 1] != 1.0) {
        gain = ghl_scaled_positive_multiply(
              gain, ghl_scaled_positive_from_double(forward_ratios[s + 1]));
      }
      emission = ghl_scaled_positive_add(emission, gain);
      const double inverse_energy = c == ghl_nrpyleakage_pair_annihilation
                                          ? inverse[s + 1]
                                          : coefficients->eta_E[s][c];
      if(radiation->n[partner] == 0.0 || inverse_energy == 0.0) {
        continue;
      }
      const bool annihilation
            = annihilation_active && c == ghl_nrpyleakage_pair_annihilation;
      const ghl_scaled_positive rate
            = nrpyl_pair_scaled_ratio(inverse_energy, coefficients->J_eq[s]);
      if(!annihilation_active) {
        unweighted_rate = ghl_scaled_positive_add(unweighted_rate, rate);
        continue;
      }
      ghl_scaled_positive partner_ratio;
      if(annihilation) {
        const ghl_scaled_positive width_factor
              = width_factors[s] == 0.0
                      ? ghl_pair_inverse_width_scaled(
                              radiation->spectral_width[s],
                              coefficients->annihilation_equilibrium_width[s],
                              coefficients->annihilation_unblocked_energy_ratio[s],
                              radiation->J, radiation->n, coefficients->J_eq,
                              coefficients->n_eq)
                      : ghl_scaled_positive_from_double(width_factors[s]);
        partner_ratio = ghl_scaled_positive_multiply(
              nrpyl_pair_scaled_ratio(
                    radiation->J[partner], coefficients->J_eq[partner]),
              width_factor);
        if(radiation->n[s] > 0.0) {
          const ghl_scaled_positive dilation = ghl_scaled_positive_multiply(
                nrpyl_pair_scaled_ratio(radiation->J[s], coefficients->J_eq[s]),
                nrpyl_pair_scaled_ratio(coefficients->n_eq[s], radiation->n[s]));
          partner_ratio = ghl_scaled_positive_multiply(partner_ratio, dilation);
        }
      }
      else {
        partner_ratio = nrpyl_pair_scaled_ratio(
              radiation->n[partner], coefficients->n_eq[partner]);
      }
      k = ghl_scaled_positive_add(k, ghl_scaled_positive_multiply(rate, partner_ratio));
    }
    if(!annihilation_active && radiation->n[partner] > 0.0) {
      k = ghl_scaled_positive_multiply(
            unweighted_rate,
            nrpyl_pair_scaled_ratio(radiation->n[partner], coefficients->n_eq[partner]));
    }
    if(!nrpyl_pair_scaled_to_double(k, &extinction[s])) {
      return false;
    }
    const ghl_scaled_positive absorbed = ghl_scaled_positive_multiply(
          k, ghl_scaled_positive_from_double(radiation->J[s]));
    if(!nrpyl_pair_scaled_sub_to_double(emission, absorbed, &energy_source[s])) {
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
     || sources == NULL || transport_opacities == NULL) {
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

  /* Activity follows the requested coefficients only. */
  const bool direct = coefficients->inverse_annihilation.unblocked_number != 0.0;
  double inverse[3] = { coefficients->eta_N[0], coefficients->eta_E[0][0],
                        coefficients->eta_E[1][0] };
  const bool number_active = direct || coefficients->eta_N[0] > 0.0
                             || coefficients->eta_N[1] > 0.0
                             || coefficients->eta_N[2] > 0.0;
  const bool energy_active[2]
        = { direct || coefficients->eta_E[0][0] > 0.0 || coefficients->eta_E[0][1] > 0.0
                  || coefficients->eta_E[0][2] > 0.0,
            direct || coefficients->eta_E[1][0] > 0.0 || coefficients->eta_E[1][1] > 0.0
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

  const bool annihilation_active = direct || coefficients->eta_N[0] > 0.0
                                   || coefficients->eta_E[0][0] > 0.0
                                   || coefficients->eta_E[1][0] > 0.0;
  /* Zero marks a width correction that must be evaluated in scaled form. */
  double width_factors[2] = { 1.0, 1.0 };
  bool ordinary_ok = true;
  double forward_ratios[3] = { 1.0, 1.0, 1.0 };
  double ann_number[2];
  if(annihilation_active) {
    if(nrpyl_pair_input_invalid(coefficients->annihilation_number_unblocking_excess)
       || nrpyl_pair_input_invalid(coefficients->annihilation_number_blocking_scale)
       || ghl_pair_number_blocking_scale_missing(
             coefficients->eta_N[0], coefficients->annihilation_number_unblocking_excess,
             coefficients->annihilation_number_blocking_scale)) {
      return ghl_error_nrpyleakage_pair_invalid;
    }
    for(int s = 0; s < 2; ++s) {
      if(!(isfinite(coefficients->n_eq[s]) && coefficients->n_eq[s] > 0.0
           && isfinite(coefficients->J_eq[s]) && coefficients->J_eq[s] > 0.0)
         || !(radiation->max_occupation[s] >= 0.0 && radiation->max_occupation[s] <= 1.0)
         || ((radiation->n[s] == 0.0) != (radiation->J[s] == 0.0))) {
        return ghl_error_nrpyleakage_pair_invalid;
      }
    }
    const double *width = radiation->spectral_width;
    const bool supplied_width = width[0] != 0.0 || width[1] != 0.0;
    ann_number[0] = radiation->n[0] / coefficients->n_eq[0];
    ann_number[1] = radiation->n[1] / coefficients->n_eq[1];
    const ghl_nrpyleakage_pair_vacuum *vacuum = &coefficients->annihilation_vacuum;
    if(vacuum->unblocking[0] != 0.0 || vacuum->unblocking[1] != 0.0
       || vacuum->energy_asymmetry != 0.0) {
      ghl_pair_forward_ratios(
            vacuum, ann_number, radiation->max_occupation, forward_ratios);
      for(int m = 0; m < 3; ++m) {
        if(!robust_isfinite(forward_ratios[m]) || !(forward_ratios[m] > 0.0)) {
          return ghl_error_nrpyleakage_pair_invalid;
        }
      }
    }
    if(direct) {
      const double anchor[3] = { inverse[0], inverse[1], inverse[2] };
      const ghl_error_codes_t error = ghl_pair_inverse_coefficients(
            &coefficients->inverse_annihilation,
            coefficients->annihilation_number_blocking_scale, radiation->n, radiation->J,
            coefficients->n_eq, coefficients->J_eq, radiation->max_occupation, width,
            coefficients->annihilation_equilibrium_width, anchor, inverse, NULL);
      if(error != ghl_success) {
        return error;
      }
    }
    else if(supplied_width) {
      double equilibrium_sum = 0.0, actual_sum = 0.0;
      for(int s = 0; s < 2; ++s) {
        const double equilibrium_mean = coefficients->J_eq[s] / coefficients->n_eq[s];
        equilibrium_sum += equilibrium_mean;
        actual_sum += radiation->n[s] == 0.0 ? equilibrium_mean
                                             : radiation->J[s] / radiation->n[s];
      }
      for(int s = 0; s < 2; ++s) {
        if(width[s] == 0.0) {
          continue;
        }
        if(!robust_isfinite(width[s]) || width[s] < 1.0) {
          return ghl_error_nrpyleakage_pair_invalid;
        }
        if(radiation->n[s] == 0.0) {
          continue;
        }
        const double reference_width = coefficients->annihilation_equilibrium_width[s];
        if(!robust_isfinite(reference_width) || reference_width < 1.0) {
          return ghl_error_nrpyleakage_pair_invalid;
        }
        width_factors[s] = NRPyLeakage_pair_inverse_width_factor(
              width[s], reference_width,
              coefficients->annihilation_unblocked_energy_ratio[s], equilibrium_sum,
              actual_sum);
        if(!nrpyl_pair_positive_normal(width_factors[s])
           || !nrpyl_pair_positive_normal(equilibrium_sum)
           || !nrpyl_pair_positive_normal(actual_sum)) {
          width_factors[s] = 0.0;
          ordinary_ok = false;
        }
      }
    }
  }

  /* Ordinary fast double path. A nonnormal positive-structured intermediate
   * or any nonfinite result redirects the evaluation to the scaled path. */
  double number_source = 0.0;
  double energy_source[2] = { 0.0, 0.0 };
  double extinction[2] = { 0.0, 0.0 };

  if(annihilation_active && ordinary_ok) {
    double energy_ratio[2];
    for(int s = 0; s < 2; ++s) {
      energy_ratio[s] = radiation->J[s] / coefficients->J_eq[s];
      if(radiation->n[s] > 0.0) {
        ordinary_ok &= nrpyl_pair_positive_normal(ann_number[s])
                       && nrpyl_pair_positive_normal(energy_ratio[s]);
      }
    }
    const double pair_number = ann_number[0] * ann_number[1];
    double pair_energy = energy_ratio[0] * energy_ratio[1];
    if(radiation->n[0] > 0.0 && radiation->n[1] > 0.0) {
      ordinary_ok &= nrpyl_pair_positive_normal(pair_number)
                     && nrpyl_pair_positive_normal(pair_energy);
    }
    if(!direct && coefficients->eta_N[0] > 0.0
       && coefficients->annihilation_number_unblocking_excess > 0.0) {
      const double hard = ghl_pair_hard_fraction(pair_number, pair_energy);
      pair_energy *= ghl_pair_inverse_number_bound(
                           coefficients->annihilation_number_blocking_scale,
                           radiation->n, radiation->J, radiation->max_occupation,
                           coefficients->annihilation_number_unblocking_excess, hard)
                           .factor;
    }
    const double ann_number_source
          = inverse[0] == coefficients->eta_N[0]
                  ? coefficients->eta_N[0] * (forward_ratios[0] - pair_energy)
                  : coefficients->eta_N[0] * forward_ratios[0]
                          - inverse[0] * pair_energy;
    number_source
          = ann_number_source
            + (coefficients->eta_N[1] + coefficients->eta_N[2]) * (1.0 - pair_number);
    for(int s = 0; s < 2; ++s) {
      if(!energy_active[s]) {
        continue;
      }
      const int partner = 1 - s;
      const double dilation
            = radiation->n[s] == 0.0 ? 1.0 : energy_ratio[s] / ann_number[s];
      const double ann = coefficients->eta_E[s][0];
      const double other = coefficients->eta_E[s][1] + coefficients->eta_E[s][2];
      const double ann_weight = dilation * energy_ratio[partner] * width_factors[s];
      const double ann_loss_weight = ann_weight * energy_ratio[s];
      const double other_loss_weight = ann_number[partner] * energy_ratio[s];
      const double ann_rate = inverse[s + 1] * ann_weight;
      const double other_rate = other * ann_number[partner];
      extinction[s] = (ann_rate + other_rate) / coefficients->J_eq[s];
      const double ann_source
            = ann == inverse[s + 1]
                    ? ann * (forward_ratios[s + 1] - ann_loss_weight)
                    : ann * forward_ratios[s + 1] - inverse[s + 1] * ann_loss_weight;
      energy_source[s] = ann_source + other * (1.0 - other_loss_weight);
      ordinary_ok &= nrpyl_pair_positive_normal(dilation);
      if(radiation->n[partner] > 0.0) {
        ordinary_ok &= nrpyl_pair_positive_normal(ann_weight)
                       && nrpyl_pair_positive_normal(extinction[s]);
        if(inverse[s + 1] > 0.0) {
          ordinary_ok &= nrpyl_pair_positive_normal(ann_rate);
        }
        if(other > 0.0) {
          ordinary_ok &= nrpyl_pair_positive_normal(other_rate);
        }
        if(radiation->n[s] > 0.0) {
          ordinary_ok &= nrpyl_pair_positive_normal(ann_loss_weight)
                         && nrpyl_pair_positive_normal(other_loss_weight);
        }
      }
    }
  }
  else if(!annihilation_active) {
    if(number_active) {
      const double emission_N
            = coefficients->eta_N[0] + coefficients->eta_N[1] + coefficients->eta_N[2];
      double ratio = 0.0;
      if(radiation->n[0] > 0.0 && radiation->n[1] > 0.0) {
        const double nue_ratio = radiation->n[0] / coefficients->n_eq[0];
        const double anue_ratio = radiation->n[1] / coefficients->n_eq[1];
        ratio = nue_ratio * anue_ratio;
        ordinary_ok &= nrpyl_pair_positive_normal(nue_ratio)
                       && nrpyl_pair_positive_normal(anue_ratio)
                       && nrpyl_pair_positive_normal(ratio);
      }
      number_source = emission_N * (1.0 - ratio);
    }

    for(int s = 0; s < 2; ++s) {
      if(!energy_active[s]) {
        continue;
      }
      const int partner = 1 - s;
      double emission_E = 0.0, extinction_rate = 0.0;
      for(int c = 0; c < ghl_nrpyleakage_pair_process_count; ++c) {
        emission_E += coefficients->eta_E[s][c];
        const double term = coefficients->eta_E[s][c] / coefficients->J_eq[s];
        if(coefficients->eta_E[s][c] > 0.0) {
          ordinary_ok &= nrpyl_pair_positive_normal(term);
        }
        extinction_rate += term;
      }
      double k = 0.0;
      if(radiation->n[partner] > 0.0) {
        const double partner_ratio = radiation->n[partner] / coefficients->n_eq[partner];
        k = extinction_rate * partner_ratio;
        ordinary_ok &= nrpyl_pair_positive_normal(partner_ratio)
                       && nrpyl_pair_positive_normal(k);
      }
      extinction[s] = k;
      energy_source[s] = emission_E - k * radiation->J[s];
    }
  }

  ordinary_ok &= robust_isfinite(number_source) && robust_isfinite(energy_source[0])
                 && robust_isfinite(energy_source[1]) && robust_isfinite(extinction[0])
                 && robust_isfinite(extinction[1]);

  if(!ordinary_ok
     && !nrpyl_pair_evaluate_scaled(
           coefficients, radiation, annihilation_active, width_factors, forward_ratios,
           inverse, number_active, energy_active, &number_source, energy_source,
           extinction)) {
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
