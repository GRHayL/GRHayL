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
      double *factor) {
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

  /* Keep the exponents separate so the final opacity can be represented
   * even when the squared ratio alone overflows or underflows. */
  int ratio_exponent, baseline_exponent;
  const long double r = frexpl(ratio, &ratio_exponent);
  const long double b = frexpl(baseline, &baseline_exponent);
  const long double scaled = ldexpl(b * (r * r), baseline_exponent + 2 * ratio_exponent);
  if(scaled > DBL_MAX) {
    return false;
  }
  *value = (double)scaled;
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
  ghl_m1_neutrino_opacities result = { .kappa_a_N = rates->kappa_a_N,
                                       .kappa_a_E = rates->kappa_a_E,
                                       .kappa_s = rates->kappa_s,
                                       .kappa_tr = rates->kappa_tr,
                                       .mean_energy_ratio = 1.0,
                                       .absorption_number_factor = 1.0,
                                       .absorption_energy_factor = 1.0,
                                       .scattering_factor = 1.0 };
  if(!nu_params->transported_spectrum) {
    *opacities = result;
    return ghl_success;
  }

  if(!isfinite(J) || J < 0.0 || !isfinite(n_com) || n_com < 0.0) {
    return ghl_error_m1_invalid_state;
  }
  if((J == 0.0) != (n_com == 0.0)) {
    return ghl_error_m1_invalid_state;
  }
  if(n_com == 0.0 || (J == rates->J_eq && n_com == rates->n_eq)) {
    *opacities = result;
    return ghl_success;
  }
  const double mean = J / n_com;
  const double ordinary_ratio = mean / rates->mean_energy;
  const bool ordinary
        = isnormal(mean) && isnormal(ordinary_ratio) && ordinary_ratio < DBL_MAX;
  const long double ratio
        = ordinary ? ordinary_ratio : ((long double)J / n_com) / rates->mean_energy;
  if(!isfinite(ratio) || ratio <= 0.0L || ratio > DBL_MAX) {
    return ghl_error_m1_invalid_state;
  }
  result.mean_energy_ratio = (double)ratio;
  const double r = result.mean_energy_ratio;
  const double square = r > sqrt(DBL_MIN) && r < sqrt(DBL_MAX) ? r * r : 0.0;
  if(!scale_opacity(
           rates->kappa_a_N, ratio, square, &result.kappa_a_N,
           &result.absorption_number_factor)
     || !scale_opacity(
           rates->kappa_a_E, ratio, square, &result.kappa_a_E,
           &result.absorption_energy_factor)
     || !scale_opacity(
           rates->kappa_s, ratio, square, &result.kappa_s, &result.scattering_factor)) {
    return ghl_error_m1_invalid_state;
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
      const ghl_m1_neutrino_parameters nu_params[3],
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state state[3],
      const ghl_m1_closure closure[3],
      const ghl_m1_neutrino_rates rates[3],
      double opacity[3]) {
  if(m1_params == NULL || nu_params == NULL || metric == NULL || prims == NULL
     || state == NULL || rates == NULL || opacity == NULL) {
    return ghl_error_m1_null_pointer;
  }
  ghl_m1_neutrino_current current[3];
  ghl_m1_neutrino_opacities effective[3];
  double candidate[3];
  for(int s = 0; s < 3; ++s) {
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
  ghl_m1_pair_weight dilation[3];
  const ghl_error_codes_t dilation_error = ghl_m1_pair_annihilation_dilation(
        nu_params, current, rates, dilation, NULL, NULL);
  if(dilation_error != ghl_success) {
    return dilation_error;
  }
  for(int s = 0; s < 3; ++s) {
    double pair = 0.0;
    if(s != ghl_m1_neutrino_nux) {
      const int partner = 1 - s;
      const ghl_error_codes_t error = ghl_m1_pair_energy_extinction_with_dilation(
            &rates[s], current[partner].n_com, rates[partner].n_eq, &dilation[s + 1],
            &pair);
      if(error != ghl_success) {
        return error;
      }
    }
    double inelastic_drag = 0.0;
    if(rates[s].inelastic_scattering) {
      ghl_m1_neutrino_inelastic_coefficients inelastic;
      /* The spectral opacity pass validated this unchanged packet. */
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
  for(int s = 0; s < 3; ++s) {
    opacity[s] = candidate[s];
  }
  return ghl_success;
}

ghl_error_codes_t ghl_m1_compute_neutrino_transport_opacities_from_states(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters nu_params[3],
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state state[3],
      const ghl_m1_neutrino_rates rates[3],
      double opacity[3]) {
  return compute_neutrino_transport_opacities(
        m1_params, nu_params, metric, prims, state, NULL, rates, opacity);
}

ghl_error_codes_t ghl_m1_compute_neutrino_transport_opacities_from_closures(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters nu_params[3],
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state state[3],
      const ghl_m1_closure closure[3],
      const ghl_m1_neutrino_rates rates[3],
      double opacity[3]) {
  if(closure == NULL) {
    return ghl_error_m1_null_pointer;
  }
  return compute_neutrino_transport_opacities(
        m1_params, nu_params, metric, prims, state, closure, rates, opacity);
}
