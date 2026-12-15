#include "../ghl_m1_utils.h"
#include "../ghl_m1_closure_private.h"
#include "ghl_m1.h"
#include "ghl_m1_neutrino_implicit.h"
#include <float.h>

/* Compute the complete positive BE ratio without materializing any
 * range-limited product or sum. The ordinary input path keeps the established
 * direct expression in ghl_m1_update_neutrino_number_backward_euler. */
static bool scaled_backward_euler_number_endpoint(
      const double dt_alpha,
      const double kappa_a_N,
      const double eta_N,
      const double Gamma_N,
      const double N_in,
      double *restrict N_out) {
  if(N_in < 0.0) {
    return false;
  }

  const double emission_factors[2] = { dt_alpha, eta_N };
  const double absorption_factors[2] = { dt_alpha, kappa_a_N };
  ghl_scaled_positive emission;
  ghl_scaled_positive absorption_product;
  double candidate = 0.0;
  /* The public entry validates finite nonnegative inputs and positive Gamma_N. */
  const ghl_scaled_positive initial_number = ghl_scaled_positive_from_double(N_in);
  ghl_m1_scaled_positive_product(emission_factors, 2, &emission);
  const ghl_scaled_positive numerator
        = ghl_scaled_positive_add(initial_number, emission);
  ghl_m1_scaled_positive_product(absorption_factors, 2, &absorption_product);
  const ghl_scaled_positive gamma = ghl_scaled_positive_from_double(Gamma_N);
  const ghl_scaled_positive absorption_term
        = ghl_scaled_positive_ratio(absorption_product, gamma);
  const ghl_scaled_positive one = ghl_scaled_positive_from_double(1.0);
  const ghl_scaled_positive denominator = ghl_scaled_positive_add(one, absorption_term);
  if(!ghl_m1_scaled_positive_divide(&numerator, &denominator, &candidate)) {
    return false;
  }
  *N_out = candidate;
  return true;
}

/*
 * Aggregate neutrino E/F_i and N interaction sources plus the shared
 * endpoint-number policy (ordinary endpoint-Gamma_N backward Euler or the
 * optional thermalized mean-energy projection).
 *
 *   Q   = eta_E - kappa_a_E * J
 *   S_E = Q * W + kappa_tr * h_n
 *   S_i = Q * W * V_i - kappa_tr * H_perp_i
 *
 *   N_source = eta_N - kappa_a_N * N / Gamma_N
 *
 *   Backward-Euler N update at the E/F endpoint:
 *     dt_alpha = dt * alpha
 *     N_new = (N_old + dt_alpha * eta_N)
 *             / (1 + dt_alpha * kappa_a_N/Gamma_N)
 *
 * Scattering is number-conserving and comoving-energy-conserving. Pair and
 * thermal electron-flavor reactions require the paired source operation.
 */

ghl_error_codes_t ghl_m1_neutrino_project_EF_sources(
      const ghl_m1_comoving *restrict comoving,
      const double V_cov[3],
      const double W,
      const ghl_m1_neutrino_rates *restrict rates,
      const double Q,
      ghl_m1_sources *restrict EF_sources) {

  /* Callers obtain W from the validated comoving-moment calculation. */

  ghl_m1_sources candidate = { 0 };
  candidate.S_E = Q * W + rates->kappa_tr * comoving->Hn;
  for(int i = 0; i < 3; ++i) {
    candidate.S[i] = Q * W * V_cov[i] - rates->kappa_tr * comoving->HD[i];
  }
  if(!isfinite(candidate.S_E)) {
    return ghl_error_m1_invalid_state;
  }
  for(int i = 0; i < 3; ++i) {
    if(!isfinite(candidate.S[i])) {
      return ghl_error_m1_invalid_state;
    }
  }
  *EF_sources = candidate;
  return ghl_success;
}

static ghl_error_codes_t compute_EF_sources_from_closure(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_closure *restrict closure,
      const ghl_m1_neutrino_rates *restrict rates,
      ghl_m1_sources *restrict EF_sources,
      const bool use_private_entry,
      const ghl_m1_pair_emission *pair_emission) {

  /* E/F-only calls cannot reconstruct a fixed-number spectrum. */
  if(rates->inelastic_scattering) {
    return ghl_error_m1_microphysics_failure;
  }
  ghl_m1_comoving comoving;
  double V_con[3], V_cov[3], W;
  const ghl_error_codes_t error = use_private_entry
                                        ? ghl_m1_compute_comoving_moments_validated(
                                                m1_params, metric, prims, rad_state,
                                                closure, &comoving, V_con, V_cov, &W)
                                        : ghl_m1_compute_comoving_moments_with_velocity(
                                                m1_params, metric, prims, rad_state,
                                                closure, &comoving, V_con, V_cov, &W);
  if(error != ghl_success) {
    return error;
  }
  const double Q = pair_emission != NULL
                         ? ghl_m1_pair_energy_source(rates, comoving.J, pair_emission)
                         : rates->eta_E - rates->kappa_a_E * comoving.J;
  return ghl_m1_neutrino_project_EF_sources(&comoving, V_cov, W, rates, Q, EF_sources);
}

ghl_error_codes_t ghl_m1_neutrino_project_interaction_sources_validated(
      const ghl_m1_neutrino_parameters *nu_params,
      const ghl_m1_neutrino_state *state,
      const ghl_m1_neutrino_rates *rates,
      const ghl_m1_comoving *comoving,
      const ghl_m1_neutrino_current *current,
      const double V_cov[3],
      const double W,
      ghl_m1_sources *EF_sources,
      double *N_source,
      ghl_m1_neutrino_inelastic_workspace *workspace) {
  /* The provider bundle remains matter-only. Re-evaluate the E^2 opacity
   * weights from this exact trial's J and number current, including in FD
   * Jacobian perturbations. Do not impose off-LTE Kirchhoff identities on
   * these private effective coefficients: material emission stays fixed. */
  ghl_m1_neutrino_rates effective = *rates;
  if(ghl_m1_uses_transported_opacity(nu_params, rates)) {
    ghl_m1_neutrino_opacities opacity;
    const ghl_error_codes_t error = ghl_m1_compute_neutrino_spectral_opacities(
          nu_params, rates, comoving->J, current->n_com, &opacity);
    if(error != ghl_success) {
      return error;
    }
    effective.kappa_a_N = opacity.kappa_a_N;
    effective.kappa_a_E = opacity.kappa_a_E;
    effective.kappa_s = opacity.kappa_s;
    effective.kappa_tr = opacity.kappa_tr;
  }
  ghl_m1_sources candidate_EF = { 0 };
  double Q = effective.eta_E - effective.kappa_a_E * comoving->J;
  if(rates->inelastic_scattering) {
    ghl_m1_neutrino_inelastic_coefficients inelastic;
    const ghl_error_codes_t error = ghl_m1_neutrino_inelastic_coefficients_validated(
          rates, comoving->J, current->n_com, &inelastic, workspace);
    if(error != ghl_success) {
      return error;
    }
    Q += inelastic.energy_source;
    effective.kappa_tr += inelastic.momentum_relaxation;
    if(!isfinite(Q) || !isfinite(effective.kappa_tr)) {
      return ghl_error_m1_invalid_state;
    }
  }
  const ghl_error_codes_t error = ghl_m1_neutrino_project_EF_sources(
        comoving, V_cov, W, &effective, Q, &candidate_EF);
  if(error != ghl_success) {
    return error;
  }
  double absorption_number = 0.0;
  if(!ghl_m1_neutrino_absorption_number(
           effective.kappa_a_N, state->N, current->Gamma_N, &absorption_number)) {
    return ghl_error_m1_invalid_state;
  }
  const double candidate_N = rates->eta_N - absorption_number;
  /* Both operands are finite and nonnegative; their difference is finite. */

  *EF_sources = candidate_EF;
  *N_source = candidate_N;
  return ghl_success;
}

static ghl_error_codes_t compute_interaction_sources_from_closure(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state *restrict state,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_closure *restrict closure,
      const ghl_m1_neutrino_rates *restrict rates,
      ghl_m1_sources *restrict EF_sources,
      double *restrict N_source,
      ghl_m1_neutrino_inelastic_workspace *workspace) {

  ghl_m1_comoving comoving;
  double V_con[3], V_cov[3], W;
  ghl_error_codes_t error = ghl_m1_compute_comoving_moments_with_velocity(
        m1_params, metric, prims, rad_state, closure, &comoving, V_con, V_cov, &W);
  if(error != ghl_success) {
    return error;
  }

  ghl_m1_neutrino_current current;
  error = ghl_m1_neutrino_build_current_from_moments(
        metric, nu_params, state, &comoving, V_con, W, &current);
  if(error != ghl_success) {
    return error;
  }
  return ghl_m1_neutrino_project_interaction_sources_validated(
        nu_params, state, rates, &comoving, &current, V_cov, W, EF_sources, N_source,
        workspace);
}

ghl_error_codes_t ghl_m1_neutrino_compute_EF_interaction_sources_diagnostics(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_neutrino_rates *restrict rates,
      bool *restrict closure_fallback_observed,
      ghl_m1_sources *restrict EF_sources) {

  if(m1_params == NULL || metric == NULL || prims == NULL || rad_state == NULL
     || rates == NULL || EF_sources == NULL) {
    return ghl_error_m1_null_pointer;
  }

  const ghl_error_codes_t rates_error
        = ghl_m1_neutrino_validate_single_species_rates(rates, NULL);
  if(rates_error != ghl_success) {
    return rates_error;
  }

  ghl_m1_closure closure;
  ghl_error_codes_t error = ghl_m1_compute_closure_with_primitives(
        m1_params, metric, prims, rad_state, &closure);
  if(error != ghl_success) {
    return error;
  }
  if(closure_fallback_observed != NULL
     && (closure.solve_status == ghl_m1_closure_solve_endpoint_fallback
         || closure.solve_status == ghl_m1_closure_solve_iteration_exhausted)) {
    *closure_fallback_observed = true;
  }
  return compute_EF_sources_from_closure(
        m1_params, metric, prims, rad_state, &closure, rates, EF_sources, false, NULL);
}

ghl_error_codes_t ghl_m1_neutrino_compute_EF_interaction_sources_with_closure_validated(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_neutrino_rates *restrict rates,
      bool *restrict closure_fallback_observed,
      ghl_m1_sources *restrict EF_sources,
      ghl_m1_closure *restrict closure_out,
      const ghl_m1_pair_emission *pair_emission) {

  if(m1_params == NULL || metric == NULL || prims == NULL || rad_state == NULL
     || rates == NULL || EF_sources == NULL) {
    return ghl_error_m1_null_pointer;
  }

  ghl_m1_closure closure;
  const ghl_error_codes_t error = ghl_m1_compute_closure_minerbo_validated(
        m1_params, metric, prims, rad_state, &closure);
  if(error != ghl_success) {
    return error;
  }
  if(closure_fallback_observed != NULL
     && (closure.solve_status == ghl_m1_closure_solve_endpoint_fallback
         || closure.solve_status == ghl_m1_closure_solve_iteration_exhausted)) {
    *closure_fallback_observed = true;
  }
  const ghl_error_codes_t source_error = compute_EF_sources_from_closure(
        m1_params, metric, prims, rad_state, &closure, rates, EF_sources, true,
        pair_emission);
  if(source_error == ghl_success && closure_out != NULL) {
    *closure_out = closure;
  }
  return source_error;
}

ghl_error_codes_t ghl_m1_neutrino_compute_EF_interaction_sources_validated(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_neutrino_rates *restrict rates,
      bool *restrict closure_fallback_observed,
      ghl_m1_sources *restrict EF_sources) {
  return ghl_m1_neutrino_compute_EF_interaction_sources_with_closure_validated(
        m1_params, metric, prims, rad_state, rates, closure_fallback_observed,
        EF_sources, NULL, NULL);
}

ghl_error_codes_t ghl_m1_compute_neutrino_interaction_sources(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state *restrict state,
      const ghl_m1_neutrino_rates *restrict rates,
      ghl_m1_sources *restrict EF_sources,
      double *restrict N_source) {

  if(m1_params == NULL || nu_params == NULL || metric == NULL || prims == NULL
     || state == NULL || rates == NULL || EF_sources == NULL || N_source == NULL) {
    return ghl_error_m1_null_pointer;
  }

  const ghl_error_codes_t rates_error
        = ghl_m1_neutrino_validate_single_species_rates(rates, NULL);
  if(rates_error != ghl_success) {
    return rates_error;
  }
  if(!isfinite(nu_params->N_floor) || nu_params->N_floor < 0.0 || !isfinite(state->N)
     || state->N < nu_params->N_floor) {
    return ghl_error_m1_invalid_state;
  }

  const ghl_m1_rad_state rad_state = ghl_m1_neutrino_project_rad_state(state);
  ghl_m1_closure computed_closure;
  ghl_error_codes_t error = ghl_m1_compute_closure_with_primitives(
        m1_params, metric, prims, &rad_state, &computed_closure);
  if(error != ghl_success) {
    return error;
  }

  return compute_interaction_sources_from_closure(
        m1_params, nu_params, metric, prims, state, &rad_state, &computed_closure, rates,
        EF_sources, N_source, NULL);
}

ghl_error_codes_t ghl_m1_neutrino_sources_with_workspace(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state *restrict state,
      const ghl_m1_closure *restrict closure,
      const ghl_m1_neutrino_rates *restrict rates,
      ghl_m1_sources *restrict EF_sources,
      double *restrict N_source,
      ghl_m1_neutrino_inelastic_workspace *workspace) {

  if(m1_params == NULL || nu_params == NULL || metric == NULL || prims == NULL
     || state == NULL || closure == NULL || rates == NULL || EF_sources == NULL
     || N_source == NULL) {
    return ghl_error_m1_null_pointer;
  }

  const ghl_error_codes_t rates_error
        = ghl_m1_neutrino_validate_single_species_rates(rates, NULL);
  if(rates_error != ghl_success) {
    return rates_error;
  }
  if(!isfinite(nu_params->N_floor) || nu_params->N_floor < 0.0 || !isfinite(state->N)
     || state->N < nu_params->N_floor) {
    return ghl_error_m1_invalid_state;
  }

  const ghl_m1_rad_state rad_state = ghl_m1_neutrino_project_rad_state(state);
  return compute_interaction_sources_from_closure(
        m1_params, nu_params, metric, prims, state, &rad_state, closure, rates,
        EF_sources, N_source, workspace);
}

ghl_error_codes_t ghl_m1_compute_neutrino_interaction_sources_from_closure(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state *restrict state,
      const ghl_m1_closure *restrict closure,
      const ghl_m1_neutrino_rates *restrict rates,
      ghl_m1_sources *restrict EF_sources,
      double *restrict N_source) {
  return ghl_m1_neutrino_sources_with_workspace(
        m1_params, nu_params, metric, prims, state, closure, rates, EF_sources, N_source,
        NULL);
}

ghl_error_codes_t ghl_m1_compute_neutrino_explicit_rhs_sources(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_metric_quantities *restrict metric_derivs_x,
      const ghl_metric_quantities *restrict metric_derivs_y,
      const ghl_metric_quantities *restrict metric_derivs_z,
      const ghl_extrinsic_curvature *restrict curv,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state *restrict state,
      const ghl_m1_closure *restrict closure,
      const bool include_interaction_sources,
      const ghl_m1_neutrino_rates *restrict rates,
      double *restrict source_tildeE,
      double source_tildeF[3],
      double *restrict source_tildeN) {
  if(state == NULL || source_tildeE == NULL || source_tildeF == NULL) {
    return ghl_error_m1_null_pointer;
  }
  if(include_interaction_sources && (prims == NULL || rates == NULL)) {
    return ghl_error_m1_null_pointer;
  }

  ghl_m1_sources geometry_sources = { 0 };
  ghl_error_codes_t error = ghl_m1_compute_neutrino_geometry_sources(
        m1_params, metric, metric_derivs_x, metric_derivs_y, metric_derivs_z, curv,
        state, closure, &geometry_sources);
  if(error != ghl_success) {
    return error;
  }

  double candidate_E = geometry_sources.S_E;
  double candidate_F[3]
        = { geometry_sources.S[0], geometry_sources.S[1], geometry_sources.S[2] };
  double candidate_N = 0.0;

  if(include_interaction_sources) {
    ghl_m1_sources interaction_sources = { 0 };
    double N_source = 0.0;
    error = ghl_m1_compute_neutrino_interaction_sources(
          m1_params, nu_params, metric, prims, state, rates, &interaction_sources,
          &N_source);
    if(error != ghl_success) {
      return error;
    }
    candidate_E += ghl_m1_densitized_source(metric, 1.0, interaction_sources.S_E);
    for(int i = 0; i < 3; i++) {
      candidate_F[i] += ghl_m1_densitized_source(metric, 1.0, interaction_sources.S[i]);
    }
    candidate_N = ghl_m1_densitized_source(metric, 1.0, N_source);
  }

  if(!isfinite(candidate_E) || !isfinite(candidate_N)) {
    return ghl_error_m1_invalid_state;
  }
  for(int i = 0; i < 3; i++) {
    if(!isfinite(candidate_F[i])) {
      return ghl_error_m1_invalid_state;
    }
  }

  *source_tildeE = candidate_E;
  for(int i = 0; i < 3; i++) {
    source_tildeF[i] = candidate_F[i];
  }
  if(source_tildeN != NULL) {
    *source_tildeN = candidate_N;
  }
  return ghl_success;
}

ghl_error_codes_t ghl_m1_update_neutrino_number_backward_euler(
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_m1_neutrino_rates *restrict rates,
      const double dt_alpha,
      const double Gamma_N,
      const double N_in,
      double *restrict N_out) {

  if(nu_params == NULL || rates == NULL || N_out == NULL) {
    return ghl_error_m1_null_pointer;
  }

  if(!isfinite(dt_alpha)) {
    return ghl_error_m1_invalid_state;
  }
  if(dt_alpha < 0.0) {
    return ghl_error_m1_invalid_state;
  }
  /* Gamma_N is a current normalization, not a fluid Lorentz factor. */
  const double gamma_floor = nu_params->Gamma_N_floor == 0.0 ? 64.0 * DBL_EPSILON
                                                             : nu_params->Gamma_N_floor;
  if(!isfinite(gamma_floor) || gamma_floor <= 0.0 || !isfinite(Gamma_N)
     || Gamma_N <= gamma_floor) {
    return ghl_error_m1_invalid_state;
  }
  if(!isfinite(N_in)) {
    return ghl_error_m1_invalid_state;
  }
  const ghl_error_codes_t rates_error
        = ghl_m1_neutrino_validate_single_species_rates(rates, NULL);
  if(rates_error != ghl_success) {
    return rates_error;
  }

  /* Endpoint-Gamma_N backward-Euler discretization of
   * dN/dt = eta_N - kappa_a_N*N/Gamma_N. */
  const double absorption_product = dt_alpha * rates->kappa_a_N;
  const double absorption_term = absorption_product / Gamma_N;
  const double denom = 1.0 + absorption_term;
  const double emission = dt_alpha * rates->eta_N;
  const double numer = N_in + emission;
  const double direct_candidate = numer / denom;
  const bool absorption_underflow
        = dt_alpha > 0.0 && rates->kappa_a_N > 0.0 && absorption_term == 0.0;
  const bool emission_underflow
        = dt_alpha > 0.0 && rates->eta_N > 0.0 && emission == 0.0;
  double candidate_N_out = 0.0;
  /* Rate validation requires round-to-nearest: adding one to a finite
   * nonnegative absorption term gives a finite denominator >= 1 (including
   * DBL_MAX + 1). Division cannot overflow a finite numerator. */
  if(isfinite(absorption_product) && isfinite(absorption_term) && isfinite(emission)
     && isfinite(numer) && !absorption_underflow && !emission_underflow) {
    candidate_N_out = direct_candidate;
  }
  else if(!scaled_backward_euler_number_endpoint(
                dt_alpha, rates->kappa_a_N, rates->eta_N, Gamma_N, N_in,
                &candidate_N_out)) {
    return ghl_error_m1_invalid_state;
  }

  *N_out = candidate_N_out;
  return ghl_success;
}

ghl_error_codes_t ghl_m1_neutrino_update_endpoint_number_with_policy(
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_m1_neutrino_rates *restrict rates,
      const double dt,
      const double dt_alpha,
      const double thermalized_number_threshold,
      const ghl_m1_neutrino_state *restrict state_base,
      const ghl_m1_neutrino_current *restrict endpoint_current,
      double *restrict N_out,
      bool *restrict number_projected) {

  if(nu_params == NULL || rates == NULL || state_base == NULL || endpoint_current == NULL
     || N_out == NULL) {
    return ghl_error_m1_null_pointer;
  }
  if(!isfinite(dt) || dt < 0.0 || !isfinite(dt_alpha) || dt_alpha < 0.0
     || !isfinite(thermalized_number_threshold)) {
    return ghl_error_m1_invalid_state;
  }

  /* Keep the policy comparison and endpoint formula in one production helper
   * so shortcut and implicit callers cannot silently diverge. */
  const double number_factors[2] = { dt_alpha, rates->kappa_a_N };
  const double threshold_factor[1] = { thermalized_number_threshold };
  if(thermalized_number_threshold >= 0.0
     && ghl_m1_neutrino_scaled_product_meets_threshold(
           number_factors, 2, threshold_factor, 1, true)) {
    double candidate = 0.0;
    if(rates->mean_energy > 0.0) {
      /* Retain the established evaluation order while every intermediate is
       * representable, so normal-range endpoints keep their exact bits.  The
       * scaled fallback also checks finite zero results: with nonnegative
       * inputs, zero is either exact or an underflowed positive quotient.  A
       * genuinely nonrepresentable endpoint still fails below. */
      const double direct
            = endpoint_current->Gamma_N * endpoint_current->J / rates->mean_energy;
      if(isfinite(direct) && direct != 0.0) {
        candidate = direct;
      }
      else {
        const double numerator[2] = { endpoint_current->Gamma_N, endpoint_current->J };
        const double denominator[1] = { rates->mean_energy };
        /* The FD-Jacobian range regressions exercise this call site's
         * successful overflow/underflow recovery as well as rejection of
         * a quotient outside binary64 range. */
        if(!ghl_m1_neutrino_scaled_ratio_of_products(
                 numerator, 2, denominator, 1, &candidate)) {
          return ghl_error_m1_invalid_state;
        }
      }
    }
    /* candidate is zero, a checked finite direct result, or the finite
     * result guaranteed by scaled_ratio_of_products. */
    if(number_projected != NULL) {
      *number_projected = true;
    }
    *N_out = candidate;
    return ghl_success;
  }

  if(number_projected != NULL) {
    *number_projected = false;
  }
  return ghl_m1_update_neutrino_number_backward_euler(
        nu_params, rates, dt_alpha, endpoint_current->Gamma_N, state_base->N, N_out);
}

ghl_error_codes_t ghl_m1_neutrino_prepare_species_sources(
      const ghl_m1_parameters *params,
      const ghl_m1_neutrino_parameters *nu,
      const ghl_metric_quantities *metric,
      const ghl_primitive_quantities *prims,
      const ghl_m1_neutrino_state *state,
      const ghl_m1_neutrino_rates *rates,
      bool pair_current,
      const ghl_m1_collision_species_prepared *same_moments,
      ghl_m1_collision_geometry *geometry,
      ghl_m1_collision_species_prepared *species,
      ghl_m1_neutrino_current *current,
      ghl_m1_sources *EF,
      double *N) {
  const ghl_m1_rad_state rad = ghl_m1_neutrino_project_rad_state(state);
  ghl_error_codes_t error;
  /* The checked coupled boundary derives a pair current before admitting
   * ordinary rates. Retain its strict cone at that boundary. */
  if(pair_current) {
    if(!isfinite(nu->N_floor) || nu->N_floor < 0.0 || !isfinite(nu->J_floor)
       || nu->J_floor < 0.0 || !isfinite(nu->Gamma_N_floor) || nu->Gamma_N_floor < 0.0
       || !isfinite(state->N) || state->N < nu->N_floor) {
      return ghl_error_m1_invalid_state;
    }
    error = ghl_m1_validate_realizability_state(params, metric, &rad, 0.0, NULL);
    if(error != ghl_success) {
      return error;
    }
  }
  else {
    error = ghl_m1_neutrino_validate_single_species_rates(rates, NULL);
    if(error != ghl_success) {
      return error;
    }
    if(!isfinite(nu->N_floor) || nu->N_floor < 0.0 || !isfinite(state->N)
       || state->N < nu->N_floor) {
      return ghl_error_m1_invalid_state;
    }
  }

  if(same_moments) {
    /* The tensor and its comoving projection depend only on E, F and
     * the common frame. Recompute both number fields below. */
    *species = *same_moments;
  }
  else {
    error = ghl_m1_closure_private_prepare(params, metric, prims, &rad, geometry, species);
    if(error != ghl_success) {
      return error;
    }
    error = ghl_m1_compute_comoving_moments_prepared(
          params, metric, prims, &rad, &species->closure, geometry, &species->comoving);
    if(error != ghl_success) {
      return error;
    }
  }
  error = ghl_m1_neutrino_build_current_from_moments(
        metric, nu, state, &species->comoving, geometry->VU, geometry->W, current);
  if(error != ghl_success) {
    return error;
  }

  if(pair_current) {
    error = ghl_m1_neutrino_validate_single_species_rates(rates, NULL);
    if(error != ghl_success) {
      return error;
    }
  }
  species->Gamma_N = current->Gamma_N;
  species->n_com = current->n_com;
  geometry->moments_valid = true;
  return ghl_m1_neutrino_project_interaction_sources_validated(
        nu, state, rates, &species->comoving, current, geometry->VD, geometry->W, EF, N,
        NULL);
}
