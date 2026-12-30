#include "ghl_m1.h"
#include "ghl_m1_neutrino_implicit.h"
#include "ghl_m1_neutrino_inelastic.h"
#include "ghl_m1_transport.h"

#include <float.h>

static bool scale_opacity(
      const double baseline,
      const long double ratio,
      const double square,
      double *value,
      double *factor,
      ghl_scaled_positive *tiny) {
  if(baseline == 0.0) {
    *value = 0.0;
    *factor = 1.0;
    return true;
  }
  if(square > 0.0) {
    const double scaled = baseline * square;
    if(scaled > DBL_MIN && scaled < DBL_MAX) {
      *value = scaled;
      *factor = square;
      return true;
    }
  }

  // Keep the exponents separate so the final opacity can be represented
  // even when the squared ratio alone overflows or underflows.
  int ratio_exponent, baseline_exponent;
  const long double r = frexpl(ratio, &ratio_exponent);
  const long double b = frexpl(baseline, &baseline_exponent);
  const long double scaled = ldexpl(b * (r * r), baseline_exponent + 2 * ratio_exponent);
  if(scaled > DBL_MAX) {
    return false;
  }
  *value = (double)scaled;
  if(tiny && scaled < DBL_MIN) {
    // The caller multiplies this part of the opacity into the source separately.
    tiny->mantissa = frexp((double)(b * r * r), &tiny->exponent);
    tiny->exponent += baseline_exponent + 2 * ratio_exponent;
    *value = 0.0;
  }
  *factor = (double)fminl(ldexpl(r * r, 2 * ratio_exponent), DBL_MAX);
  return true;
}

ghl_error_codes_t ghl_m1_compute_neutrino_spectral_opacities(
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_m1_neutrino_rates *restrict rates,
      const double J,
      const double n_com,
      ghl_m1_neutrino_opacities *restrict opacities) {
  if(nu_params == NULL || rates == NULL || opacities == NULL) {
    return ghl_error_m1_null_pointer;
  }
  ghl_error_codes_t error = ghl_m1_validate_neutrino_rates(rates, NULL);
  if(error != ghl_success) {
    return error;
  }
  return ghl_m1_neutrino_spectral_opacities_validated(
        nu_params, rates, J, n_com, opacities, NULL);
}

ghl_error_codes_t ghl_m1_neutrino_spectral_opacities_validated(
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_m1_neutrino_rates *restrict rates,
      const double J,
      const double n_com,
      ghl_m1_neutrino_opacities *restrict opacities,
      ghl_m1_tiny_opacities *tiny) {
  ghl_m1_neutrino_opacities result = { .kappa_a_N = rates->kappa_a_N,
                                       .kappa_a_E = rates->kappa_a_E,
                                       .kappa_s = rates->kappa_s,
                                       .kappa_tr = rates->kappa_tr,
                                       .mean_energy_ratio = 1.0,
                                       .absorption_number_factor = 1.0,
                                       .absorption_energy_factor = 1.0,
                                       .scattering_factor = 1.0 };
  if(nu_params->transported_spectrum) {
    if(!isfinite(J) || J < 0.0 || !isfinite(n_com) || n_com < 0.0) {
      return ghl_error_m1_invalid_state;
    }
    if((J == 0.0) != (n_com == 0.0)) {
      return ghl_error_m1_invalid_state;
    }
  }
  if(!ghl_m1_uses_transported_opacity(nu_params, rates) || n_com == 0.0
     || (J == rates->J_eq && n_com == rates->n_eq)) {
    *opacities = result;
    return ghl_success;
  }
  const double mean = J / n_com;
  const double ordinary_ratio = mean / rates->mean_energy;
  // The quotients are nonnegative. Use the wide calculation when rounding
  // produces DBL_MAX so the upper bound is tested at the wider precision.
  const bool ordinary = mean >= DBL_MIN && mean <= DBL_MAX && ordinary_ratio >= DBL_MIN
                        && ordinary_ratio < DBL_MAX;
  long double ratio = ordinary_ratio;
  if(!ordinary) {
    // Combine exponents before restoring the range of the quotient so the
    // intermediate J/n_com cannot overflow or underflow.
    int energy_exponent, number_exponent, mean_exponent;
    const double energy = frexp(J, &energy_exponent);
    const double number = frexp(n_com, &number_exponent);
    const double mean_energy = frexp(rates->mean_energy, &mean_exponent);
    ratio = ldexpl(
          ((long double)energy / number) / mean_energy,
          energy_exponent - number_exponent - mean_exponent);
  }
  if(!(ratio <= DBL_MAX)) {
    return ghl_error_m1_invalid_state;
  }
  // J, n_com, and mean_energy are positive finite doubles. With enough
  // exponent range for the smallest double divided by two largest doubles,
  // neither division can round to zero in long double.
#if LDBL_MIN_EXP > DBL_MIN_EXP - DBL_MANT_DIG - 2 * DBL_MAX_EXP - 2
  if(!(ratio > 0.0L)) {
    return ghl_error_m1_invalid_state;
  }
#endif
  result.mean_energy_ratio = (double)ratio;
  const double r = result.mean_energy_ratio;
  const double square = r > sqrt(DBL_MIN) && r < sqrt(DBL_MAX) ? r * r : 0.0;
  if(rates->opacities_are_energy_squared
     && (!scale_opacity(
               rates->kappa_a_N, ratio, square, &result.kappa_a_N,
               &result.absorption_number_factor, tiny ? &tiny->number : NULL)
         || !scale_opacity(
               rates->kappa_a_E, ratio, square, &result.kappa_a_E,
               &result.absorption_energy_factor, tiny ? &tiny->energy : NULL))) {
    return ghl_error_m1_invalid_state;
  }
  const double elastic = rates->opacities_are_energy_squared
                               ? rates->kappa_s
                               : rates->kappa_s_energy_squared;
  if(!scale_opacity(
           elastic, ratio, square, &result.kappa_s, &result.scattering_factor,
           tiny ? &tiny->scattering : NULL)) {
    return ghl_error_m1_invalid_state;
  }
  if(rates->kappa_s_fixed > 0.0) {
    result.kappa_s += rates->kappa_s_fixed;
    result.scattering_factor
          = (double)fminl((long double)result.kappa_s / rates->kappa_s, DBL_MAX);
  }
  result.kappa_tr = result.kappa_a_E + result.kappa_s;
  if(!isfinite(result.kappa_tr)) {
    return ghl_error_m1_invalid_state;
  }
  *opacities = result;
  return ghl_success;
}

static ghl_error_codes_t compute_neutrino_transport_opacities(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters nu_params[ghl_m1_neutrino_species_count],
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state state[ghl_m1_neutrino_species_count],
      const ghl_m1_closure closure[ghl_m1_neutrino_species_count],
      const ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count],
      double opacity[ghl_m1_neutrino_species_count]) {
  if(m1_params == NULL || nu_params == NULL || metric == NULL || prims == NULL
     || state == NULL || rates == NULL || opacity == NULL) {
    return ghl_error_m1_null_pointer;
  }
  ghl_m1_neutrino_current current[ghl_m1_neutrino_species_count];
  ghl_m1_neutrino_opacities effective[ghl_m1_neutrino_species_count];
  double candidate[ghl_m1_neutrino_species_count];
  for(int s = 0; s < ghl_m1_neutrino_species_count; ++s) {
    if(rates[s].species != (ghl_m1_neutrino_species_t)s) {
      return ghl_error_m1_microphysics_failure;
    }
    ghl_error_codes_t error = closure == NULL
                                    ? ghl_m1_neutrino_derive_current(
                                            m1_params, &nu_params[s], metric, prims,
                                            &state[s], &current[s])
                                    : ghl_m1_neutrino_derive_current_from_closure(
                                            m1_params, &nu_params[s], metric, prims,
                                            &state[s], &closure[s], &current[s]);
    if(error != ghl_success) {
      return error;
    }
    error = ghl_m1_compute_neutrino_spectral_opacities(
          &nu_params[s], &rates[s], current[s].J, current[s].n_com, &effective[s]);
    if(error != ghl_success) {
      return error;
    }
  }
  if(!ghl_m1_pair_inverse_agrees(rates)) {
    return ghl_error_m1_invalid_state;
  }
  ghl_m1_neutrino_inelastic_coefficients electron[2];
  const ghl_error_codes_t neps
        = ghl_m1_neutrino_electron_inelastic(rates, current, electron);
  if(neps != ghl_success) {
    return neps;
  }
  for(int s = 0; s < ghl_m1_neutrino_species_count; ++s) {
    double pair = 0.0;
    if(s != ghl_m1_neutrino_nux) {
      const int partner = 1 - s;
      const ghl_error_codes_t error = ghl_m1_neutrino_pair_energy_extinction(
            &rates[s], current[partner].n_com, rates[partner].n_eq, &pair);
      if(error != ghl_success) {
        return error;
      }
    }
    double inelastic_drag = 0.0;
    if(s < 2 && rates[s].inelastic_scattering) {
      inelastic_drag = electron[s].momentum_relaxation;
    }
    else if(rates[s].inelastic_scattering) {
      ghl_m1_neutrino_inelastic_coefficients inelastic;
      // The spectral opacity pass validated this unchanged packet.
      const ghl_error_codes_t error = ghl_m1_neutrino_inelastic_coefficients_validated(
            &rates[s], current[s].J, current[s].n_com, &inelastic, NULL);
      if(error != ghl_success) {
        return error;
      }
      inelastic_drag = inelastic.momentum_relaxation;
    }
    candidate[s] = effective[s].kappa_tr + pair + inelastic_drag;
    if(!isfinite(candidate[s])) {
      return ghl_error_m1_invalid_state;
    }
  }
  for(int s = 0; s < ghl_m1_neutrino_species_count; ++s) {
    opacity[s] = candidate[s];
  }
  return ghl_success;
}

ghl_error_codes_t ghl_m1_compute_neutrino_transport_opacities_from_states(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters nu_params[ghl_m1_neutrino_species_count],
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state state[ghl_m1_neutrino_species_count],
      const ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count],
      double opacity[ghl_m1_neutrino_species_count]) {
  return compute_neutrino_transport_opacities(
        m1_params, nu_params, metric, prims, state, NULL, rates, opacity);
}

ghl_error_codes_t ghl_m1_compute_neutrino_transport_opacities_from_closures(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters nu_params[ghl_m1_neutrino_species_count],
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state state[ghl_m1_neutrino_species_count],
      const ghl_m1_closure closure[ghl_m1_neutrino_species_count],
      const ghl_m1_neutrino_rates rates[ghl_m1_neutrino_species_count],
      double opacity[ghl_m1_neutrino_species_count]) {
  if(closure == NULL) {
    return ghl_error_m1_null_pointer;
  }
  return compute_neutrino_transport_opacities(
        m1_params, nu_params, metric, prims, state, closure, rates, opacity);
}
