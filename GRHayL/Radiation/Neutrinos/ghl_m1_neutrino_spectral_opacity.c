#include "ghl_m1.h"
#include "ghl_m1_transport.h"
#include "ghl_m1_neutrino_implicit.h"
#include "ghl_m1_neutrino_spectral_kernel.h"
#include "ghl_radiation.h"
#include "ghl_nrpyleakage.h"
#include <float.h>

/* Apply a ratio in logarithmic form: the individual cold-spectrum integrals
 * can underflow although their ratio, or the final opacity, is representable. */
static bool opacity_from_log(const long double log_value, const long double log_ratio,
                             double *value, double *factor) {
  if(!isfinite(log_value) || !isfinite(log_ratio) || log_value > logl(DBL_MAX)) return false;
  const long double scaled = expl(log_value);
  if(!isfinite(scaled) || scaled > DBL_MAX) return false;
  *value = (double)scaled;
  *factor = log_ratio >= logl(DBL_MAX) ? DBL_MAX : (double)expl(log_ratio);
  return isfinite(*value) && isfinite(*factor);
}

static bool scale_opacity(const double baseline, const long double log_ratio,
                          double *value, double *factor) {
  if(baseline == 0.0) { *value = 0.0; *factor = 1.0; return true; }
  return opacity_from_log(logl(baseline) + log_ratio, log_ratio, value, factor);
}

/* Exact FD spectral averages use exact normalization; the stored LTE rates
 * use the inherited complete-Fermi fit. Retain that same convention when an
 * absolute microscopic scale must replace a rounded-zero LTE coefficient. */
static ghl_error_codes_t absorption_log_scales(
      const ghl_m1_neutrino_spectral_data *d, long double scale[2]) {
  if(!d->has_absorption_scale) return ghl_error_m1_microphysics_failure;
  long double normalization[2];
  ghl_error_codes_t error = ghl_m1_neutrino_spectral_log_normalization(d, normalization);
  if(error != ghl_success) return error;
  for(int i = 0; i < 2; ++i) {
    double fitted = i == 0 ? 2.0 : 6.0;
    long double log_fitted;
    if(d->eta < -40.0) log_fitted = logl(fitted);
    else {
      error = NRPyLeakage_Fermi_Dirac_integrals(i+2, d->eta, &fitted);
      if(error != ghl_success || !isfinite(fitted) || fitted <= 0.0)
        return ghl_error_m1_microphysics_failure;
      log_fitted = logl(fitted) - fmin(d->eta, 0.0);
    }
    scale[i] = d->log_absorption_scale + normalization[i] - log_fitted;
  }
  return ghl_success;
}

ghl_error_codes_t ghl_m1_compute_neutrino_spectral_opacities(
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_m1_neutrino_rates *restrict rates,
      const double J, const double n_com,
      ghl_m1_neutrino_opacities *restrict opacities) {
  if(nu_params == NULL || rates == NULL || opacities == NULL)
    return ghl_error_m1_null_pointer;
  ghl_error_codes_t error = ghl_m1_validate_neutrino_rates(rates, NULL);
  if(error != ghl_success) return error;
  ghl_m1_neutrino_opacities result = {
    .kappa_a_N = rates->kappa_a_N, .kappa_a_E = rates->kappa_a_E,
    .kappa_s = rates->kappa_s, .kappa_tr = rates->kappa_tr,
    .mean_energy_ratio = 1.0, .absorption_number_factor = 1.0,
    .absorption_energy_factor = 1.0, .scattering_factor = 1.0
  };
  if(!nu_params->transported_spectrum) { *opacities = result; return ghl_success; }
  if(!isfinite(J) || J < 0.0 || !isfinite(n_com) || n_com < 0.0)
    return ghl_error_m1_invalid_state;
  const bool quasiparticle = rates->spectral.use_quasiparticle_response;
  const bool charged = rates->species != ghl_m1_neutrino_nux
        && (rates->kappa_a_N > 0.0 || rates->kappa_a_E > 0.0
            || (rates->spectral.available
                && (quasiparticle
                    || rates->spectral.target_absorption > 0.0
                    || rates->spectral.target_emission > 0.0)));
  const bool scattering = rates->kappa_s > 0.0;
  if(n_com == 0.0) {
    if(J != 0.0) return ghl_error_m1_invalid_state;
    *opacities = result;
    return ghl_success;
  }
  if(J == 0.0) return ghl_error_m1_invalid_state;
  if(!charged && !scattering) { *opacities = result; return ghl_success; }
  if(!rates->spectral.available) return ghl_error_m1_microphysics_failure;
  if((charged && (rates->spectral.target_absorption == 0.0
                  && rates->spectral.target_emission == 0.0))
     || (scattering && rates->spectral.scattering_neutron == 0.0
                    && rates->spectral.scattering_proton == 0.0
                    && rates->spectral.scattering_heavy == 0.0))
    return ghl_error_m1_microphysics_failure;
  const long double ratio = ((long double)J / n_com) / rates->mean_energy;
  if(!isfinite(ratio) || ratio > DBL_MAX) return ghl_error_m1_invalid_state;
  result.mean_energy_ratio = (double)ratio;
  if(ratio != 1.0L && !(J == rates->J_eq && n_com == rates->n_eq)) {
    const long double temp = rates->spectral.temperature_MeV * ratio;
    if(!isfinite(temp) || temp > DBL_MAX || (double)temp <= 0.0)
      return ghl_error_m1_invalid_state;
    long double equilibrium[3], transported[3];
    ghl_m1_neutrino_spectral_data kernel = rates->spectral;
    if(!charged) kernel.target_absorption = kernel.target_emission = 0.0;
    if(!scattering) kernel.scattering_neutron = kernel.scattering_proton
                         = kernel.scattering_heavy = 0.0;
    /* A nucleus-only elastic kernel is exactly E^2 at fixed eta. Its
     * transported/LTE ratio is analytical; introduce no spectral quadrature. */
    if(scattering && !charged && kernel.scattering_neutron == 0.0
       && kernel.scattering_proton == 0.0) {
      if(!scale_opacity(rates->kappa_s,2.0L*logl(ratio),
                        &result.kappa_s,&result.scattering_factor))
        return ghl_error_m1_invalid_state;
      result.kappa_tr=result.kappa_a_E+result.kappa_s;
      if(!isfinite(result.kappa_tr)) return ghl_error_m1_invalid_state;
      *opacities=result;
      return ghl_success;
    }
    error = ghl_m1_neutrino_spectral_log_moments(
          &kernel, rates->spectral.temperature_MeV, equilibrium);
    if(error != ghl_success) return error;
    error = ghl_m1_neutrino_spectral_log_moments(
          &kernel, (double)temp, transported);
    if(error != ghl_success) return error;
    if(charged) {
      long double absolute_scale[2] = {0.0L, 0.0L};
      if(rates->kappa_a_N == 0.0 || rates->kappa_a_E == 0.0) {
        error = absorption_log_scales(&kernel, absolute_scale);
        if(error != ghl_success) return error;
      }
      const double baseline[2] = {rates->kappa_a_N, rates->kappa_a_E};
      double *values[2] = {&result.kappa_a_N, &result.kappa_a_E};
      double *factors[2] = {&result.absorption_number_factor, &result.absorption_energy_factor};
      for(int i = 0; i < 2; ++i) {
        const long double log_ratio = transported[i] - equilibrium[i];
        const bool valid = baseline[i] > 0.0
              ? scale_opacity(baseline[i], log_ratio, values[i], factors[i])
              : opacity_from_log(absolute_scale[i] + transported[i], log_ratio, values[i], factors[i]);
        if(!valid) return ghl_error_m1_invalid_state;
      }
    }
    if(scattering
       && !scale_opacity(rates->kappa_s, transported[2] - equilibrium[2],
                         &result.kappa_s, &result.scattering_factor))
      return ghl_error_m1_invalid_state;
  }
  result.kappa_tr = result.kappa_a_E + result.kappa_s;
  if(!isfinite(result.kappa_tr)) return ghl_error_m1_invalid_state;
  *opacities = result;
  return ghl_success;
}

ghl_error_codes_t ghl_m1_compute_neutrino_transport_opacities_from_states(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters nu_params[3],
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state state[3],
      const ghl_m1_neutrino_rates rates[3], double opacity[3]) {
  if(m1_params == NULL || nu_params == NULL || metric == NULL || prims == NULL
     || state == NULL || rates == NULL || opacity == NULL)
    return ghl_error_m1_null_pointer;
  ghl_m1_neutrino_current current[3];
  ghl_m1_neutrino_opacities effective[3];
  double candidate[3];
  for(int s = 0; s < 3; ++s) {
    if(rates[s].species != (ghl_m1_neutrino_species_t)s)
      return ghl_error_m1_microphysics_failure;
    ghl_error_codes_t error = ghl_m1_neutrino_derive_current(
          m1_params, &nu_params[s], metric, prims, &state[s], &current[s]);
    if(error != ghl_success) return error;
    error = ghl_m1_compute_neutrino_spectral_opacities(
          &nu_params[s], &rates[s], current[s].J, current[s].n_com, &effective[s]);
    if(error != ghl_success) return error;
  }
  for(int s = 0; s < 3; ++s) {
    double pair = 0.0;
    if(s != ghl_m1_neutrino_nux) {
      const int partner = 1 - s;
      const ghl_error_codes_t error = ghl_m1_neutrino_pair_energy_extinction(
            &rates[s], current[partner].n_com, rates[partner].n_eq, &pair);
      if(error != ghl_success) return error;
    }
    candidate[s] = effective[s].kappa_tr + pair;
    if(!isfinite(candidate[s])) return ghl_error_m1_invalid_state;
  }
  for(int s = 0; s < 3; ++s) opacity[s] = candidate[s];
  return ghl_success;
}
