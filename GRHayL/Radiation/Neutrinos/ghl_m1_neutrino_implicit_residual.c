#include "../ghl_m1_utils.h"
#include "ghl_m1.h"
#include "ghl_m1_neutrino_implicit.h"
#include <float.h>

/*
 * Backward Euler residual for U = sqrt(gamma) (E, F_i):
 *   R = U - U_base - dt_alpha * sqrt(gamma) * (S_E, S_i).
 * Evaluate the undensitized sources at the trial radiation state with
 * the material rates and fluid primitives held fixed.
 */

static ghl_error_codes_t ghl_m1_neutrino_build_trial_state_core(
      const ghl_metric_quantities *restrict metric,
      const double U[4],
      ghl_m1_rad_state *restrict rad_state) {

  const double inv_sqrt_detgamma = 1.0 / metric->sqrt_detgamma;
  rad_state->E = U[0] * inv_sqrt_detgamma;
  for(int i = 0; i < 3; i++) {
    rad_state->F[i] = U[i + 1] * inv_sqrt_detgamma;
  }

  if(!isfinite(rad_state->E)) {
    return ghl_error_m1_implicit_admissibility;
  }
  for(int i = 0; i < 3; i++) {
    if(!isfinite(rad_state->F[i])) {
      return ghl_error_m1_implicit_admissibility;
    }
  }

  return ghl_success;
}

ghl_error_codes_t ghl_m1_neutrino_build_trial_state(
      const ghl_metric_quantities *restrict metric,
      const double U[4],
      ghl_m1_rad_state *restrict rad_state) {

  if(metric == NULL || U == NULL || rad_state == NULL) {
    return ghl_error_m1_null_pointer;
  }
  if(!isfinite(metric->sqrt_detgamma) || metric->sqrt_detgamma <= 0.0) {
    return ghl_error_m1_invalid_metric;
  }
  return ghl_m1_neutrino_build_trial_state_core(metric, U, rad_state);
}

static ghl_error_codes_t ghl_m1_neutrino_check_trial_admissibility_validated(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_m1_rad_state *restrict rad_state) {

  const ghl_error_codes_t error
        = ghl_m1_validate_realizability_state(m1_params, metric, rad_state, 128.0, NULL);
  if(error == ghl_error_m1_invalid_state) {
    return ghl_error_m1_implicit_admissibility;
  }
  return error;
}

ghl_error_codes_t ghl_m1_neutrino_check_trial_admissibility(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_m1_rad_state *restrict rad_state) {

  if(m1_params == NULL || metric == NULL || rad_state == NULL) {
    return ghl_error_m1_null_pointer;
  }

  const ghl_error_codes_t error
        = ghl_m1_validate_realizability_state(m1_params, metric, rad_state, 128.0, NULL);
  if(error == ghl_error_m1_invalid_state) {
    return ghl_error_m1_implicit_admissibility;
  }
  return error;
}

static ghl_error_codes_t ghl_m1_neutrino_compute_implicit_residual_core(
      const ghl_m1_neutrino_implicit_context *restrict context,
      const double dt,
      const double U_base[4],
      const double U[4],
      const bool validate_rates,
      bool *restrict closure_fallback_observed,
      ghl_m1_closure *restrict closure_out,
      double residual[4]) {

  if(context == NULL || context->m1_params == NULL || context->metric == NULL
     || context->prims_frozen == NULL || context->rates == NULL || U_base == NULL
     || U == NULL || residual == NULL) {
    return ghl_error_m1_null_pointer;
  }
  const ghl_m1_parameters *restrict m1_params = context->m1_params;
  const ghl_metric_quantities *restrict metric = context->metric;
  const ghl_primitive_quantities *restrict prims_frozen = context->prims_frozen;
  const ghl_m1_neutrino_rates *restrict rates = context->rates;

  if(!isfinite(dt) || dt < 0.0) {
    return ghl_error_m1_invalid_state;
  }
  for(int i = 0; i < 4; i++) {
    if(!isfinite(U_base[i])) {
      return ghl_error_m1_invalid_state;
    }
  }

  ghl_m1_rad_state rad_state = { 0 };
  ghl_error_codes_t error
        = ghl_m1_neutrino_build_trial_state_core(metric, U, &rad_state);
  if(error != ghl_success) {
    return error;
  }

  error = ghl_m1_neutrino_check_trial_admissibility_validated(
        m1_params, metric, &rad_state);
  if(error != ghl_success) {
    return error;
  }

  if(validate_rates) {
    error = ghl_m1_neutrino_validate_single_species_rates(rates, NULL);
    if(error != ghl_success) {
      return error;
    }
  }

  // The Newton projection is intentionally E/F-only: no number-current floor,
  // Gamma_N, or N_source is inspected here.
  ghl_m1_sources EF_sources = { 0 };
  error = ghl_m1_neutrino_compute_EF_interaction_sources_with_closure_validated(
        m1_params, metric, prims_frozen, &rad_state, rates, closure_fallback_observed,
        &EF_sources, closure_out, context->pair_emission);
  if(error != ghl_success) {
    return error;
  }

  // The number update and Jacobian also require a finite proper timestep.
  if(!isfinite(metric->lapse * dt)) {
    return ghl_error_m1_invalid_state;
  }

  double residual_local[4];
  residual_local[0]
        = U[0] - U_base[0] - ghl_m1_densitized_source(metric, dt, EF_sources.S_E);
  for(int i = 0; i < 3; i++) {
    residual_local[i + 1] = U[i + 1] - U_base[i + 1]
                            - ghl_m1_densitized_source(metric, dt, EF_sources.S[i]);
  }

  for(int i = 0; i < 4; i++) {
    if(!isfinite(residual_local[i])) {
      return ghl_error_m1_invalid_state;
    }
  }
  for(int i = 0; i < 4; i++) {
    residual[i] = residual_local[i];
  }

  return ghl_success;
}

ghl_error_codes_t ghl_m1_neutrino_compute_implicit_residual_validated(
      const ghl_m1_neutrino_implicit_context *restrict context,
      const double dt,
      const double U_base[4],
      const double U[4],
      bool *restrict closure_fallback_observed,
      double residual[4]) {
  return ghl_m1_neutrino_compute_implicit_residual_core(
        context, dt, U_base, U, false, closure_fallback_observed, NULL, residual);
}

/*
 * Also return the closure that the source
 * evaluation already solved. A Newton Jacobian callback for this exact trial
 * state can reuse it instead of solving the identical closure again.
 */
ghl_error_codes_t ghl_m1_neutrino_compute_implicit_residual_validated_with_closure(
      const ghl_m1_neutrino_implicit_context *restrict context,
      const double dt,
      const double U_base[4],
      const double U[4],
      bool *restrict closure_fallback_observed,
      ghl_m1_closure *restrict closure_out,
      double residual[4]) {
  return ghl_m1_neutrino_compute_implicit_residual_core(
        context, dt, U_base, U, false, closure_fallback_observed, closure_out, residual);
}

ghl_error_codes_t ghl_m1_neutrino_compute_implicit_residual_with_base(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims_frozen,
      const ghl_m1_neutrino_rates *restrict rates,
      const double dt,
      const double U_base[4],
      const double U[4],
      double residual[4]) {

  return ghl_m1_neutrino_compute_implicit_residual_with_base_diagnostics(
        m1_params, metric, prims_frozen, rates, dt, U_base, U, NULL, residual);
}

/* Check the volume before forming a densitized base state. */
static bool residual_volume_is_valid(const ghl_metric_quantities *restrict metric) {
  return isfinite(metric->sqrt_detgamma) && metric->sqrt_detgamma > 0.0;
}

ghl_error_codes_t ghl_m1_neutrino_compute_implicit_residual_with_base_diagnostics(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims_frozen,
      const ghl_m1_neutrino_rates *restrict rates,
      const double dt,
      const double U_base[4],
      const double U[4],
      bool *restrict closure_fallback_observed,
      double residual[4]) {

  if(m1_params == NULL || metric == NULL || prims_frozen == NULL || rates == NULL
     || U_base == NULL || U == NULL || residual == NULL) {
    return ghl_error_m1_null_pointer;
  }

  if(!isfinite(dt) || dt < 0.0) {
    return ghl_error_m1_invalid_state;
  }

  if(!isfinite(metric->lapse) || metric->lapse <= 0.0
     || !residual_volume_is_valid(metric)) {
    return ghl_error_m1_invalid_metric;
  }

  for(int i = 0; i < 4; i++) {
    if(!isfinite(U_base[i])) {
      return ghl_error_m1_invalid_state;
    }
  }
  const ghl_m1_neutrino_implicit_context context = { .m1_params = m1_params,
                                                     .metric = metric,
                                                     .prims_frozen = prims_frozen,
                                                     .rates = rates };
  return ghl_m1_neutrino_compute_implicit_residual_core(
        &context, dt, U_base, U, true, closure_fallback_observed, NULL, residual);
}
