#include "../ghl_m1_utils.h"
#include "ghl_m1.h"
#include "ghl_m1_neutrino_spectral_solve.h"

/* Solve E and F_i with frozen primitives and rates. Use the endpoint
 * number current to advance N and compute charged-current lepton exchange.
 */

static ghl_error_codes_t ghl_m1_neutrino_publish_hard_failure(
      const ghl_error_codes_t error,
      ghl_m1_neutrino_diagnostics *restrict diagnostics) {

  diagnostics->source_failures++;
  return error;
}

bool ghl_m1_scaled_positive_from_double(
      const double value,
      ghl_scaled_positive *restrict scaled) {
  if(scaled == NULL || !isfinite(value) || value < 0.0) {
    return false;
  }
  *scaled = ghl_scaled_positive_from_double(value);
  return true;
}

// Isotropic interactions preserve the sign of the flux transverse to the flow.
static bool transverse_flux_reverses(
      const ghl_metric_quantities *metric,
      const ghl_primitive_quantities *prims,
      const double initial_flux[3],
      const double trial_flux[3]) {
  double velocity[3], velocity_cov[3];
  for(int i = 0; i < 3; ++i) {
    velocity[i] = prims->vU[i] + metric->betaU[i];
  }
  ghl_raise_lower_vector_3D(metric->gammaDD, velocity, velocity_cov);

  // Use the largest component so the velocity ratio has magnitude at most one.
  int axis = 0;
  for(int i = 1; i < 3; ++i) {
    if(fabs(velocity_cov[i]) > fabs(velocity_cov[axis])) {
      axis = i;
    }
  }
  if(velocity_cov[axis] == 0.0) {
    return false;
  }

  for(int i = 0; i < 3; ++i) {
    if(i == axis) {
      continue;
    }
    const double ratio = velocity_cov[i] / velocity_cov[axis];
    const double before = fma(-ratio, initial_flux[axis], initial_flux[i]);
    const double after = fma(-ratio, trial_flux[axis], trial_flux[i]);
    if(signbit(before) != signbit(after)) {
      // Ignore sign changes within the roundoff of the projection.
      const double initial_scale
            = fmax(fabs(initial_flux[i]), fabs(ratio * initial_flux[axis]));
      const double trial_scale
            = fmax(fabs(trial_flux[i]), fabs(ratio * trial_flux[axis]));
      if(fabs(before) > 32 * DBL_EPSILON * initial_scale
         && fabs(after) > 32 * DBL_EPSILON * trial_scale) {
        return true;
      }
    }
  }
  return false;
}

ghl_error_codes_t ghl_m1_neutrino_thin_trial(
      const ghl_m1_parameters *params,
      const ghl_metric_quantities *metric,
      const ghl_primitive_quantities *prims,
      const ghl_m1_sources *sources,
      double dt_alpha,
      ghl_m1_neutrino_state *candidate,
      bool *retry) {
  *retry = false;
  const double initial_energy = candidate->E;
  const double initial_flux[3] = { candidate->F[0], candidate->F[1], candidate->F[2] };
  candidate->E += dt_alpha * sources->S_E;
  for(int i = 0; i < 3; ++i) {
    candidate->F[i] += dt_alpha * sources->S[i];
  }
  if(!isfinite(candidate->E) || !isfinite(candidate->F[0]) || !isfinite(candidate->F[1])
     || !isfinite(candidate->F[2])) {
    return ghl_error_m1_invalid_state;
  }
  if(prims->vU[0] != -metric->betaU[0] || prims->vU[1] != -metric->betaU[1]
     || prims->vU[2] != -metric->betaU[2]) {
    // The fluid boost can make the explicit step unstable at subunit transport depth.
    // Check the trial before a floor or flux repair can hide the overshoot.
    const ghl_m1_rad_state rad = ghl_m1_neutrino_project_rad_state(candidate);
    const ghl_error_codes_t err
          = ghl_m1_validate_realizability_state(params, metric, &rad, 64.0, NULL);
    if(err != ghl_success && err != ghl_error_m1_invalid_state) {
      return err;
    }
    *retry = err != ghl_success || (initial_energy > 0.0 && candidate->E == 0.0);
    if(!*retry) {
      *retry = transverse_flux_reverses(metric, prims, initial_flux, candidate->F);
    }
  }
  return ghl_success;
}

ghl_error_codes_t ghl_m1_try_neutrino_explicit_thin_update_with_diagnostics(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_rates *restrict rates,
      const double dt,
      const double n_b_cons,
      const ghl_m1_neutrino_state *restrict state_in,
      int *restrict thin_inequalities_hold,
      ghl_m1_neutrino_state *restrict state_out,
      ghl_m1_neutrino_exchange *restrict exchange,
      ghl_m1_neutrino_diagnostics *restrict diagnostics) {

  if(m1_params == NULL || nu_params == NULL || metric == NULL || prims == NULL
     || rates == NULL || state_in == NULL || thin_inequalities_hold == NULL
     || state_out == NULL || exchange == NULL) {
    return ghl_error_m1_null_pointer;
  }

  *state_out = *state_in;
  *exchange = (ghl_m1_neutrino_exchange){ 0 };
  *thin_inequalities_hold = 0;

  ghl_m1_neutrino_diagnostics candidate_diagnostics;
  ghl_m1_neutrino_diagnostics *candidate_diagnostics_ptr = NULL;
  if(diagnostics != NULL) {
    candidate_diagnostics = *diagnostics;
    candidate_diagnostics_ptr = &candidate_diagnostics;
  }

  if(!isfinite(dt) || dt < 0.0 || !isfinite(n_b_cons) || n_b_cons <= 0.0) {
    return ghl_error_m1_invalid_state;
  }
  const ghl_error_codes_t rates_error
        = ghl_m1_neutrino_validate_single_species_rates(rates, NULL);
  if(rates_error != ghl_success) {
    return rates_error;
  }

  const double dt_alpha = metric->lapse * dt;
  if(!isfinite(dt_alpha) || dt_alpha < 0.0) {
    return ghl_error_m1_invalid_state;
  }

  // Preserve the public input guards even when this branch is not selected.
  // Spectrum-dependent number and energy must be solved together.
  if(ghl_m1_uses_transported_opacity(nu_params, rates) || rates->inelastic_scattering) {
    return ghl_success;
  }

  // Use the implicit solve when the transport optical depth reaches unity.
  if(!(dt_alpha * rates->kappa_tr < 1.0)) {
    return ghl_success;
  }
  *thin_inequalities_hold = 1;

  const ghl_m1_rad_state rad_state = ghl_m1_neutrino_project_rad_state(state_in);
  ghl_m1_closure closure;
  ghl_error_codes_t error = ghl_m1_compute_closure_with_primitives(
        m1_params, metric, prims, &rad_state, &closure);
  if(error != ghl_success) {
    return error;
  }

  ghl_m1_sources EF_sources = { 0 };
  double ignored_N_source = 0.0;
  error = ghl_m1_neutrino_sources_from_closure_validated(
        m1_params, nu_params, metric, prims, state_in, &rad_state, &closure, rates,
        &EF_sources, &ignored_N_source, NULL);
  if(error != ghl_success) {
    return error;
  }

  ghl_m1_neutrino_state candidate = *state_in;
  bool retry;
  error = ghl_m1_neutrino_thin_trial(
        m1_params, metric, prims, &EF_sources, dt_alpha, &candidate, &retry);
  if(retry) {
    *thin_inequalities_hold = 0;
  }
  if(error != ghl_success || retry) {
    return error;
  }

  /*
   * The explicit source increment can move a near-streaming state a few
   * ulps outside the realizability cone even when the input was repaired.
   * Repair the entire state together so the diagnostics
   * record changes to both E/F and N.
   */
  error = ghl_m1_repair_neutrino_state(
        m1_params, nu_params, metric, &candidate, candidate_diagnostics_ptr);
  if(error != ghl_success) {
    return error;
  }

  /*
   * The implicit source route updates N after the explicit E/F endpoint.
   * Gamma_N therefore belongs to the repaired endpoint current, and the
   * number update is backward Euler with the same frozen rates used for E/F.
   * The endpoint closure depends only on E/F, so solve it once and derive
   * both endpoint currents from it.
   */
  const ghl_m1_rad_state endpoint_rad = ghl_m1_neutrino_project_rad_state(&candidate);
  ghl_m1_closure endpoint_closure;
  error = ghl_m1_compute_closure_with_primitives(
        m1_params, metric, prims, &endpoint_rad, &endpoint_closure);
  if(error != ghl_success) {
    return error;
  }
  ghl_m1_neutrino_current endpoint_current;
  error = ghl_m1_neutrino_derive_current_from_closure(
        m1_params, nu_params, metric, prims, &candidate, &endpoint_closure,
        &endpoint_current);
  if(error != ghl_success) {
    return error;
  }

  bool number_projected = false;
  error = ghl_m1_neutrino_update_endpoint_number_with_policy(
        nu_params, rates, dt, dt_alpha, -1.0, state_in, &endpoint_current, &candidate.N,
        &number_projected);
  if(error != ghl_success) {
    return error;
  }
  const double physical_number_endpoint = candidate.N;

  // Apply the configured number floor before constructing the exchange packet.
  // E/F are already repaired above; this second repair is consequently an
  // N-only operation for the successful thin branch.
  const double pre_repair_EF[4]
        = { candidate.E, candidate.F[0], candidate.F[1], candidate.F[2] };
  error = ghl_m1_repair_neutrino_state(
        m1_params, nu_params, metric, &candidate, candidate_diagnostics_ptr);
  if(error != ghl_success) {
    return error;
  }

  // The repaired closure above stays valid exactly while E/F are unchanged;
  // a repair that nevertheless mutates E/F falls back to a fresh derive.
  if(candidate.E == pre_repair_EF[0] && candidate.F[0] == pre_repair_EF[1]
     && candidate.F[1] == pre_repair_EF[2] && candidate.F[2] == pre_repair_EF[3]) {
    error = ghl_m1_neutrino_derive_current_from_closure(
          m1_params, nu_params, metric, prims, &candidate, &endpoint_closure,
          &endpoint_current);
  }
  else {
    error = ghl_m1_neutrino_derive_current(
          m1_params, nu_params, metric, prims, &candidate, &endpoint_current);
  }
  if(error != ghl_success) {
    return error;
  }
  error = ghl_m1_neutrino_check_EN_bounds(&candidate, nu_params, &endpoint_current);
  if(error != ghl_success) {
    return error;
  }

  // Use the un-repaired backward-Euler endpoint for charged-current exchange.
  // Changes due to the number floor are numerical corrections and must not be
  // counted again as a physical matter-lepton source.
  const double dL_rad_cc = ghl_m1_neutrino_backward_euler_lepton_delta_validated(
        rates->lepton_weight, state_in->N, physical_number_endpoint);
  error = ghl_m1_neutrino_assemble_exchange(
        state_in, &candidate, rates, dL_rad_cc, metric->sqrt_detgamma, n_b_cons,
        exchange);
  if(error != ghl_success) {
    return error;
  }

  *state_out = candidate;
  if(diagnostics != NULL) {
    *diagnostics = candidate_diagnostics;
  }
  return ghl_success;
}

ghl_error_codes_t ghl_m1_try_neutrino_explicit_thin_update(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_rates *restrict rates,
      const double dt,
      const double n_b_cons,
      const ghl_m1_neutrino_state *restrict state_in,
      int *restrict thin_inequalities_hold,
      ghl_m1_neutrino_state *restrict state_out,
      ghl_m1_neutrino_exchange *restrict exchange) {
  return ghl_m1_try_neutrino_explicit_thin_update_with_diagnostics(
        m1_params, nu_params, metric, prims, rates, dt, n_b_cons, state_in,
        thin_inequalities_hold, state_out, exchange, NULL);
}

typedef struct {
  ghl_m1_neutrino_implicit_context validated;
  double dt_sub;
  double U_base[4];
  bool *closure_fallback_observed;
  ghl_m1_closure *trial_closure;
  double *physical_residual;
  double balance[4], gain, momentum_scale;
} ghl_m1_neutrino_newton_context;

static ghl_error_codes_t ghl_m1_neutrino_newton_residual(
      const void *restrict context,
      const double U[4],
      double residual[4]) {

  const ghl_m1_neutrino_newton_context *restrict solve_context = context;
  return ghl_m1_neutrino_compute_implicit_residual_validated_with_closure(
        &solve_context->validated, solve_context->dt_sub, solve_context->U_base, U,
        solve_context->closure_fallback_observed, solve_context->trial_closure,
        residual);
}

static ghl_error_codes_t ghl_m1_neutrino_newton_jacobian(
      const void *restrict context,
      const double U[4],
      const double residual[4],
      double jacobian[4][4]) {

  const ghl_m1_neutrino_newton_context *restrict solve_context = context;
  /*
   * Analytic first: the implicit-function-theorem derivative needs only the
   * closure at the trial state, replacing the perturbed residual evaluations.
   * Finite differences remain the fallback for trial states whose closure
   * leaves the regular branch. The residual callback sets this attempt's flag
   * whenever its closure solve lands on a fallback branch, so skipping the
   * analytic attempt when the flag is set avoids a doomed closure solve and
   * derivative assembly on a non-regular state. The flag is sticky within an
   * attempt, so a rejected line-search trial may also route to FD; that is
   * conservative and correct in both directions.
   */
  // The driver calls the Jacobian after a successful residual at U, or
  // after promoting the last accepted line-search trial to U. In both cases
  // the most recent residual supplied the closure for this iterate.
  if(solve_context->validated.use_analytic_jacobian
     && !*solve_context->closure_fallback_observed
     && ghl_m1_neutrino_compute_implicit_jacobian_analytic_with_closure(
           &solve_context->validated, solve_context->dt_sub, U,
           solve_context->trial_closure, jacobian)) {
    return ghl_success;
  }
  return ghl_m1_neutrino_compute_implicit_jacobian_validated(
        &solve_context->validated, solve_context->dt_sub, solve_context->U_base, U,
        residual, jacobian);
}

/*
 * At high scattering depth, roundoff in H_i is multiplied by h*kappa_tr
 * in the momentum residual. Scale those equations, but keep the independent
 * energy balance resolved. For h = alpha*dt, C = E - V.F, Q = eta - a*J,
 * a = kappa_a_E and b = a/kappa_tr, backward Euler gives
 *
 *   delta C = h Q/W,   delta F_i = h (W Q V_i - kappa_tr H_i).
 *
 * Eliminating V.H = W(C-J) gives the exact affine equation
 *   (1-b+b/W^2) delta E - (1-b) V.delta F = h (eta-a*C)/W.
 * Its derivative needs no differences of stiff Jacobian rows. The public
 * residual remains in Eulerian units, as does the input to the FD Jacobian.
 */
static ghl_error_codes_t
stiff_residual(const void *context, const double U[4], double residual[4]) {
  const ghl_m1_neutrino_newton_context *solve = context;
  const ghl_error_codes_t error
        = ghl_m1_neutrino_newton_residual(context, U, solve->physical_residual);
  if(error != ghl_success) {
    return error;
  }
  residual[0] = solve->balance[0] * (U[0] - solve->U_base[0]) - solve->gain;
  for(int i = 1; i < 4; ++i) {
    residual[0] = fma(solve->balance[i], U[i] - solve->U_base[i], residual[0]);
    residual[i] = solve->physical_residual[i] * solve->momentum_scale;
  }
  return ghl_success;
}

static ghl_error_codes_t stiff_jacobian(
      const void *context,
      const double U[4],
      const double residual[4],
      double jacobian[4][4]) {
  (void)residual;
  const ghl_m1_neutrino_newton_context *solve = context;
  const ghl_error_codes_t error = ghl_m1_neutrino_newton_jacobian(
        context, U, solve->physical_residual, jacobian);
  if(error != ghl_success) {
    return error;
  }
  for(int j = 0; j < 4; ++j) {
    jacobian[0][j] = solve->balance[j];
    for(int i = 1; i < 4; ++i) {
      jacobian[i][j] *= solve->momentum_scale;
    }
  }
  return ghl_success;
}

ghl_error_codes_t ghl_m1_neutrino_build_EF_initial_guess(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims_frozen,
      const ghl_m1_neutrino_rates *restrict rates,
      const double dt_sub,
      const double U_in[4],
      double U_initial[4],
      bool *restrict closure_fallback_observed) {
  // The checked Newton entry supplies this private predictor's pointers.
  *closure_fallback_observed = false;
  for(int i = 0; i < 4; ++i) {
    U_initial[i] = U_in[i];
  }

  if(!isfinite(dt_sub) || dt_sub <= 0.0 || U_in[1] != 0.0 || U_in[2] != 0.0
     || U_in[3] != 0.0) {
    return ghl_success;
  }

  if(!isfinite(metric->lapse * dt_sub) || metric->lapse <= 0.0) {
    return ghl_error_m1_invalid_state;
  }

  ghl_m1_rad_state rad_state;
  ghl_error_codes_t error = ghl_m1_neutrino_build_trial_state(metric, U_in, &rad_state);
  if(error != ghl_success) {
    return error;
  }
  bool source_closure_fallback_observed = false;
  ghl_m1_sources sources;
  error = ghl_m1_neutrino_compute_EF_interaction_sources_validated(
        m1_params, metric, prims_frozen, &rad_state, rates,
        &source_closure_fallback_observed, &sources);
  if(error != ghl_success) {
    return error;
  }
  *closure_fallback_observed = source_closure_fallback_observed;
  U_initial[0] += ghl_m1_densitized_source(metric, dt_sub, sources.S_E);
  for(int i = 0; i < 3; ++i) {
    U_initial[i + 1] += ghl_m1_densitized_source(metric, dt_sub, sources.S[i]);
  }
  for(int i = 0; i < 4; ++i) {
    if(!isfinite(U_initial[i])) {
      return ghl_error_m1_invalid_state;
    }
  }

  ghl_m1_rad_state predicted_state;
  error = ghl_m1_neutrino_build_trial_state(metric, U_initial, &predicted_state);
  if(error != ghl_success
     || ghl_m1_neutrino_check_trial_admissibility(m1_params, metric, &predicted_state)
              != ghl_success) {
    for(int i = 0; i < 4; ++i) {
      U_initial[i] = U_in[i];
    }
  }
  return ghl_success;
}

static ghl_error_codes_t ghl_m1_neutrino_attempt_newton_step_with_initial_guess(
      const ghl_m1_neutrino_implicit_context *restrict validated_context,
      const double dt_sub,
      const double U_in[4],
      const double U_initial[4],
      double U_out[4],
      ghl_m1_newton_diagnostics *restrict diagnostics,
      bool *restrict closure_fallback_observed) {
  bool solve_closure_fallback_observed = false;
  ghl_m1_closure trial_closure;
  ghl_m1_neutrino_newton_context solve_context
        = { .validated = *validated_context,
            .dt_sub = dt_sub,
            .U_base = { U_in[0], U_in[1], U_in[2], U_in[3] },
            .closure_fallback_observed = &solve_closure_fallback_observed,
            .trial_closure = &trial_closure };
  ghl_m1_newton_callbacks callbacks = { .residual = ghl_m1_neutrino_newton_residual,
                                        .jacobian = ghl_m1_neutrino_newton_jacobian };
  const ghl_metric_quantities *metric = validated_context->metric;
  const ghl_m1_neutrino_rates *rates = validated_context->rates;
  const double h = metric->lapse * dt_sub;
  const double depth = h * rates->kappa_tr;
  double physical_residual[4], V[3], W;
  // Limit amplification of moment roundoff to the requested relative
  // tolerance, allowing 32 eps for the contractions forming J and H.
  // Leave ordinary depths, exact rest and nonlinear pair gains unchanged.
  const double tolerance = validated_context->m1_params->newton_tolerance;
  const double limit = fmax(1.0, tolerance / (32.0 * DBL_EPSILON));
  if(depth > limit && isfinite(depth) && !validated_context->pair_emission
     && ghl_m1_compute_eulerian_velocity_validated(
              metric, validated_context->prims_frozen, V, NULL, &W)
              == ghl_success
     && W > 1.0) {
    // Only absorption stiffens the balance row. Scaling it with the
    // scattering depth would discard the conserved mode as kappa_s grows.
    const double b = rates->kappa_a_E / rates->kappa_tr;
    const double absorption = h * rates->kappa_a_E / W;
    const double scale = limit / fmax(limit, absorption);
    const double common = scale * (1.0 - b) + scale * absorption;
    const double C_base = U_in[0] - ghl_m1_compensated_dot3(V, U_in + 1);
    solve_context.balance[0] = common + scale * b / (W * W);
    for(int i = 0; i < 3; ++i) {
      solve_context.balance[i + 1] = -common * V[i];
    }
    solve_context.gain
          = ghl_m1_densitized_source(metric, dt_sub, scale * rates->eta_E / W)
            - (scale * absorption) * C_base;
    solve_context.momentum_scale = limit / depth;
    solve_context.physical_residual = physical_residual;
    callbacks.residual = stiff_residual;
    callbacks.jacobian = stiff_jacobian;
  }
  const ghl_error_codes_t error = ghl_m1_newton_solve_4d_with_initial_guess(
        validated_context->m1_params, validated_context->metric, &callbacks,
        &solve_context, U_in, U_initial, U_out, diagnostics);

  // The merit describes the equations Newton solved. Retain the raw
  // Eulerian residual norm of the accepted trial for host diagnostics.
  if(error == ghl_success && solve_context.physical_residual != NULL) {
    diagnostics->residual_max_norm = 0.0;
    for(int i = 0; i < 4; ++i) {
      diagnostics->residual_max_norm
            = fmax(diagnostics->residual_max_norm, fabs(physical_residual[i]));
    }
  }
  *closure_fallback_observed = solve_closure_fallback_observed;
  return error;
}

static ghl_error_codes_t ghl_m1_neutrino_attempt_newton_step(
      const ghl_m1_neutrino_implicit_context *restrict validated_context,
      const double dt_sub,
      const double U_in[4],
      double U_out[4],
      ghl_m1_newton_diagnostics *restrict diagnostics,
      bool *restrict closure_fallback_observed) {
  double U_initial[4];
  bool predictor_fallback_observed = false;
  const ghl_error_codes_t guess_error = ghl_m1_neutrino_build_EF_initial_guess(
        validated_context->m1_params, validated_context->metric,
        validated_context->prims_frozen, validated_context->rates, dt_sub, U_in,
        U_initial, &predictor_fallback_observed);
  if(guess_error != ghl_success) {
    for(int i = 0; i < 4; ++i) {
      U_initial[i] = U_in[i];
    }
  }
  bool newton_fallback_observed = false;
  const ghl_error_codes_t error = ghl_m1_neutrino_attempt_newton_step_with_initial_guess(
        validated_context, dt_sub, U_in, U_initial, U_out, diagnostics,
        &newton_fallback_observed);
  *closure_fallback_observed = predictor_fallback_observed || newton_fallback_observed;
  return error;
}

static ghl_error_codes_t ghl_m1_neutrino_newton_step_callback(
      const void *context,
      const double dt_sub,
      const double U_in[4],
      double U_out[4],
      ghl_m1_newton_diagnostics *diagnostics,
      bool *closure_fallback_observed) {
  return ghl_m1_neutrino_attempt_newton_step(
        context, dt_sub, U_in, U_out, diagnostics, closure_fallback_observed);
}

ghl_error_codes_t ghl_m1_neutrino_run_schedules(
      bool host_retries,
      const double dt,
      const double U_in[4],
      const ghl_m1_neutrino_step_callback step_callback,
      const void *step_context,
      ghl_m1_neutrino_schedule_result *result) {
  if(U_in == NULL || step_callback == NULL || result == NULL) {
    return ghl_error_m1_null_pointer;
  }

  const int limit = ghl_m1_neutrino_max_substeps(host_retries);
  *result = (ghl_m1_neutrino_schedule_result){
    .U_final = { U_in[0], U_in[1], U_in[2], U_in[3] },
    .residual_max_norm = INFINITY,
    .residual_scaled_norm = INFINITY,
  };

  bool any_projection = false;
  bool any_closure_fallback = false;
  bool any_backtracking = false;

  for(int num_substeps = 1; num_substeps <= limit; num_substeps *= 2) {
    result->last_schedule_substeps = num_substeps;
    const double dt_sub = dt / (double)num_substeps;

    double U_current[4] = { U_in[0], U_in[1], U_in[2], U_in[3] };
    int step_iterations = 0;
    int step_backtracks = 0;
    double step_residual_norm = INFINITY;
    double step_residual_scaled_norm = INFINITY;
    bool solve_failed = false;

    for(int step = 0; step < num_substeps; step++) {
      double U_next[4] = { 0.0, 0.0, 0.0, 0.0 };
      ghl_m1_newton_diagnostics step_diagnostics = { 0 };
      bool closure_fallback_used = false;
      const ghl_error_codes_t error = step_callback(
            step_context, dt_sub, U_current, U_next, &step_diagnostics,
            &closure_fallback_used);
      any_backtracking |= step_diagnostics.backtracks > 0;
      any_projection |= step_diagnostics.used_projection;
      any_closure_fallback |= closure_fallback_used;
      if(error != ghl_success) {
        if(!ghl_m1_schedule_error_allows_retry(error)) {
          return error;
        }
        solve_failed = true;
        break;
      }

      step_iterations += step_diagnostics.iterations;
      step_backtracks += step_diagnostics.backtracks;
      step_residual_norm = step_diagnostics.residual_max_norm;
      step_residual_scaled_norm = step_diagnostics.residual_weighted_merit;

      for(int i = 0; i < 4; i++) {
        U_current[i] = U_next[i];
      }
    }

    if(!solve_failed) {
      for(int i = 0; i < 4; i++) {
        result->U_final[i] = U_current[i];
      }
      result->total_iterations = step_iterations;
      result->total_backtracks = step_backtracks;
      result->residual_max_norm = step_residual_norm;
      result->residual_scaled_norm = step_residual_scaled_norm;
      result->successful_substeps = num_substeps;
      result->solution_path_flags
            = (num_substeps == 1 ? ghl_m1_solution_path_primary_convergence
                                 : ghl_m1_solution_path_substepping)
              | (any_backtracking ? ghl_m1_solution_path_line_search_backtracking : 0u)
              | (any_projection ? ghl_m1_solution_path_projection : 0u)
              | (any_closure_fallback ? ghl_m1_solution_path_closure_fallback : 0u)
              | ghl_m1_solution_path_endpoint_acceptance;
      return ghl_success;
    }
  }

  result->solution_path_flags
        = (host_retries ? 0u : ghl_m1_solution_path_substepping)
          | ghl_m1_solution_path_terminal_failure
          | (any_backtracking ? ghl_m1_solution_path_line_search_backtracking : 0u)
          | (any_projection ? ghl_m1_solution_path_projection : 0u)
          | (any_closure_fallback ? ghl_m1_solution_path_closure_fallback : 0u);
  return ghl_success;
}

ghl_error_codes_t ghl_m1_neutrino_attempt_EF_newton_step_with_predictor(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims_frozen,
      const ghl_m1_neutrino_rates *restrict rates,
      const double dt_sub,
      const double U_in[4],
      const double *U_predictor,
      const ghl_m1_pair_emission *pair_emission,
      double U_out[4],
      ghl_m1_newton_diagnostics *restrict diagnostics,
      bool *restrict closure_fallback_observed) {
  if(m1_params == NULL || metric == NULL || prims_frozen == NULL || rates == NULL
     || U_in == NULL || U_out == NULL || diagnostics == NULL
     || closure_fallback_observed == NULL) {
    return ghl_error_m1_null_pointer;
  }
  if(!isfinite(metric->lapse) || metric->lapse <= 0.0 || !isfinite(metric->sqrt_detgamma)
     || metric->sqrt_detgamma <= 0.0) {
    return ghl_error_m1_invalid_metric;
  }
  const ghl_m1_neutrino_implicit_context context
        = { .m1_params = m1_params,
            .metric = metric,
            .prims_frozen = prims_frozen,
            .rates = rates,
            .use_analytic_jacobian
            = !pair_emission || pair_emission->tiny_extinction.mantissa == 0.0,
            .pair_emission = pair_emission };
  // The candidate goes through the original checked nonlinear solve.
  // Projection or failure retries the original starting point.
  if(U_predictor != NULL) {
    double candidate[4];
    ghl_m1_newton_diagnostics trial_diagnostics;
    bool trial_fallback = false;
    const ghl_error_codes_t error
          = ghl_m1_neutrino_attempt_newton_step_with_initial_guess(
                &context, dt_sub, U_in, U_predictor, candidate, &trial_diagnostics,
                &trial_fallback);
    if(error == ghl_success && !trial_diagnostics.used_projection) {
      for(int i = 0; i < 4; ++i) {
        U_out[i] = candidate[i];
      }
      *diagnostics = trial_diagnostics;
      *closure_fallback_observed = trial_fallback;
      return ghl_success;
    }
  }
  return ghl_m1_neutrino_attempt_newton_step(
        &context, dt_sub, U_in, U_out, diagnostics, closure_fallback_observed);
}

ghl_error_codes_t ghl_m1_neutrino_attempt_EF_newton_step(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims_frozen,
      const ghl_m1_neutrino_rates *restrict rates,
      const double dt_sub,
      const double U_in[4],
      double U_out[4],
      ghl_m1_newton_diagnostics *restrict diagnostics,
      bool *restrict closure_fallback_observed) {
  return ghl_m1_neutrino_attempt_EF_newton_step_with_predictor(
        m1_params, metric, prims_frozen, rates, dt_sub, U_in, NULL, NULL, U_out,
        diagnostics, closure_fallback_observed);
}

/*
 * Populate the comoving mean-energy diagnostic fields of
 * ghl_m1_neutrino_diagnostics. Called once per solve in both the
 * success and terminal-fallback paths.
 *
 * The comoving mean energy is J * Gamma_N / N. Consistency checks use
 * the fixed relative tolerance |a - b| / b < 1e-3. The diagnostic is
 * invalid when N is at or below the number floor, where this ratio
 * is not meaningful.
 */
void ghl_m1_neutrino_populate_mean_energy_diagnostics(
      const ghl_m1_neutrino_state *restrict state_out,
      const ghl_m1_neutrino_current *restrict current,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_m1_neutrino_rates *restrict rates,
      ghl_m1_neutrino_diagnostics *restrict neutrino_diagnostics) {

  if(neutrino_diagnostics == NULL || state_out == NULL || current == NULL
     || nu_params == NULL || rates == NULL) {
    return;
  }

  neutrino_diagnostics->mean_energy_diag = 0.0;
  neutrino_diagnostics->mean_energy_consistent = 0;
  neutrino_diagnostics->Jeq_over_neq_consistent = 0;
  neutrino_diagnostics->mean_energy_diag_invalid = 1;
  const double tol_meandiff = 1.0e-3;

  // The post-update comoving grey mean energy is J Gamma_N / N.
  if(!isfinite(state_out->N) || state_out->N <= nu_params->N_floor
     || !isfinite(current->J) || !isfinite(current->Gamma_N)) {
    return;
  }

  const double mean_energy_diag = current->J * current->Gamma_N / state_out->N;
  if(!isfinite(mean_energy_diag)) {
    return;
  }
  neutrino_diagnostics->mean_energy_diag = mean_energy_diag;
  neutrino_diagnostics->mean_energy_diag_invalid = 0;

  if(!isfinite(rates->mean_energy) || rates->mean_energy <= 0.0) {
    return;
  }

  const double ref = rates->mean_energy;
  const double rel = fabs(mean_energy_diag - ref) / ref;
  neutrino_diagnostics->mean_energy_consistent = rel < tol_meandiff;

  if(rates->n_eq > 0.0 && rates->J_eq > 0.0) {
    const double Jeq_over_neq = rates->J_eq / rates->n_eq;
    if(isfinite(Jeq_over_neq)) {
      const double rel_eq = fabs(Jeq_over_neq - ref) / ref;
      neutrino_diagnostics->Jeq_over_neq_consistent = rel_eq < tol_meandiff;
    }
  }
}

static ghl_error_codes_t solve_neutrino_implicit_homogeneous_update(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims_frozen,
      const ghl_m1_neutrino_rates *restrict rates,
      const double dt,
      const double n_b_cons,
      const double thermalized_number_threshold,
      const bool use_analytic_jacobian,
      const bool rates_validated,
      const ghl_m1_neutrino_state *restrict state_in,
      ghl_m1_neutrino_state *restrict state_out,
      ghl_m1_neutrino_exchange *restrict exchange,
      ghl_m1_implicit_solve_diagnostics *restrict solve_diagnostics,
      ghl_m1_neutrino_diagnostics *restrict neutrino_diagnostics) {

  if(m1_params == NULL || nu_params == NULL || metric == NULL || prims_frozen == NULL
     || rates == NULL || state_in == NULL || state_out == NULL || exchange == NULL
     || solve_diagnostics == NULL || neutrino_diagnostics == NULL) {
    return ghl_error_m1_null_pointer;
  }

  if(ghl_m1_uses_transported_opacity(nu_params, rates) || rates->inelastic_scattering) {
    if(thermalized_number_threshold >= 0.0 || !isfinite(thermalized_number_threshold)) {
      *state_out = *state_in;
      *exchange = (ghl_m1_neutrino_exchange){ 0 };
      ghl_m1_initialize_implicit_solve_diagnostics(solve_diagnostics);
      return ghl_m1_neutrino_publish_hard_failure(
            ghl_error_m1_invalid_state, neutrino_diagnostics);
    }
    return ghl_m1_solve_neutrino_spectral_update_internal(
          m1_params, nu_params, metric, prims_frozen, rates, rates_validated, dt,
          n_b_cons, state_in, state_out, exchange, solve_diagnostics,
          neutrino_diagnostics);
  }

  /*
   * Initialize the outputs before checking the state so that a failed solve
   * returns the input state, zero exchange and initialized solve diagnostics.
   * Count hard failures in source_failures and exhausted retry schedules in
   * source_terminal_fallbacks.
   */
  *state_out = *state_in;
  *exchange = (ghl_m1_neutrino_exchange){ 0 };
  ghl_m1_initialize_implicit_solve_diagnostics(solve_diagnostics);

  ghl_m1_implicit_solve_diagnostics candidate_solve_diagnostics;
  ghl_m1_initialize_implicit_solve_diagnostics(&candidate_solve_diagnostics);
  ghl_m1_neutrino_diagnostics candidate_neutrino_diagnostics = *neutrino_diagnostics;

  // Validate basic inputs.
  if(!isfinite(dt) || dt < 0.0 || !isfinite(n_b_cons) || n_b_cons <= 0.0
     || !isfinite(thermalized_number_threshold)) {
    return ghl_m1_neutrino_publish_hard_failure(
          ghl_error_m1_invalid_state, neutrino_diagnostics);
  }

  if(!isfinite(metric->lapse) || metric->lapse <= 0.0 || !isfinite(metric->sqrt_detgamma)
     || metric->sqrt_detgamma <= 0.0) {
    return ghl_m1_neutrino_publish_hard_failure(
          ghl_error_m1_invalid_metric, neutrino_diagnostics);
  }

  const double dt_alpha = metric->lapse * dt;
  // dt is finite and nonnegative above and the lapse is finite and positive.
  // Their product can only be nonfinite here when it overflows, so retain
  // that distinct validation.
  if(!isfinite(dt_alpha)) {
    return ghl_m1_neutrino_publish_hard_failure(
          ghl_error_m1_invalid_state, neutrino_diagnostics);
  }

  if(!isfinite(state_in->N) || !isfinite(state_in->E)) {
    return ghl_m1_neutrino_publish_hard_failure(
          ghl_error_m1_invalid_state, neutrino_diagnostics);
  }
  for(int i = 0; i < 3; i++) {
    if(!isfinite(state_in->F[i])) {
      return ghl_m1_neutrino_publish_hard_failure(
            ghl_error_m1_invalid_state, neutrino_diagnostics);
    }
  }

  const ghl_error_codes_t rates_error
        = rates_validated ? ghl_success
                          : ghl_m1_neutrino_validate_single_species_rates(rates, NULL);
  if(rates_error != ghl_success) {
    return ghl_m1_neutrino_publish_hard_failure(rates_error, neutrino_diagnostics);
  }

  /*
   * The public solver takes a full N/E/F state. Check that state with
   * the shared fresh-current path before entering Newton so a nonrepairable
   * input failure is deterministic and cannot be converted into a fallback
   * solve failure. The endpoint current is recomputed after E/F converges.
   */
  ghl_m1_neutrino_current input_current;
  const ghl_error_codes_t input_current_error = ghl_m1_neutrino_derive_current(
        m1_params, nu_params, metric, prims_frozen, state_in, &input_current);
  if(input_current_error != ghl_success) {
    return ghl_m1_neutrino_publish_hard_failure(
          input_current_error, neutrino_diagnostics);
  }

  const ghl_m1_neutrino_implicit_context validated_context
        = { .m1_params = m1_params,
            .metric = metric,
            .prims_frozen = prims_frozen,
            .rates = rates,
            .use_analytic_jacobian = use_analytic_jacobian };

  const double sqrt_detgamma = metric->sqrt_detgamma;

  // Densitized input unknowns U_in = (tildeE, tildeF_i).
  double U_in[4] = { 0.0, 0.0, 0.0, 0.0 };
  U_in[0] = state_in->E * sqrt_detgamma;
  for(int i = 0; i < 3; i++) {
    U_in[i + 1] = state_in->F[i] * sqrt_detgamma;
  }

  ghl_m1_neutrino_schedule_result schedule_result;
  const ghl_error_codes_t schedule_error = ghl_m1_neutrino_run_schedules(
        m1_params->host_owns_source_retries, dt, U_in,
        ghl_m1_neutrino_newton_step_callback, &validated_context, &schedule_result);
  if(schedule_error != ghl_success) {
    return ghl_m1_neutrino_publish_hard_failure(schedule_error, neutrino_diagnostics);
  }
  const double *U_final = schedule_result.U_final;
  const int successful_substeps = schedule_result.successful_substeps;

  if(successful_substeps > 0) {
    ghl_m1_neutrino_state candidate = *state_in;
    ghl_m1_neutrino_exchange candidate_exchange = { 0 };
    // Undensitize the converged E/F_i.
    const double inv_sqrt_detgamma = 1.0 / sqrt_detgamma;
    candidate.E = U_final[0] * inv_sqrt_detgamma;
    for(int i = 0; i < 3; i++) {
      candidate.F[i] = U_final[i + 1] * inv_sqrt_detgamma;
    }

    /*
     * Apply the selected endpoint-number policy with dt_alpha = dt*lapse and
     * the fresh endpoint current normalization. Gamma_N is not a fluid
     * Lorentz factor. A negative threshold selects ordinary backward Euler.
     * The endpoint closure depends only on E/F, so solve it once and derive
     * both endpoint currents from it.
     */
    double N_out = 0.0;
    const ghl_m1_rad_state endpoint_rad = ghl_m1_neutrino_project_rad_state(&candidate);
    ghl_m1_closure endpoint_closure;
    ghl_error_codes_t n_error = ghl_m1_compute_closure_with_primitives(
          m1_params, metric, prims_frozen, &endpoint_rad, &endpoint_closure);
    if(n_error != ghl_success) {
      return ghl_m1_neutrino_publish_hard_failure(n_error, neutrino_diagnostics);
    }
    ghl_m1_neutrino_current endpoint_current;
    n_error = ghl_m1_neutrino_derive_current_from_closure(
          m1_params, nu_params, metric, prims_frozen, &candidate, &endpoint_closure,
          &endpoint_current);
    if(n_error != ghl_success) {
      return ghl_m1_neutrino_publish_hard_failure(n_error, neutrino_diagnostics);
    }
    const double number_endpoint_gamma = endpoint_current.Gamma_N;
    bool number_projected = false;
    n_error = ghl_m1_neutrino_update_endpoint_number_with_policy(
          nu_params, rates, dt, dt_alpha, thermalized_number_threshold, state_in,
          &endpoint_current, &N_out, &number_projected);
    if(n_error != ghl_success) {
      return ghl_m1_neutrino_publish_hard_failure(n_error, neutrino_diagnostics);
    }
    const double physical_number_endpoint = N_out;
    candidate.N = N_out;

    // A finite endpoint can still overflow an accumulated repair budget.
    const double pre_repair_EF[4]
          = { candidate.E, candidate.F[0], candidate.F[1], candidate.F[2] };
    n_error = ghl_m1_repair_neutrino_state(
          m1_params, nu_params, metric, &candidate, &candidate_neutrino_diagnostics);
    if(n_error != ghl_success) {
      return ghl_m1_neutrino_publish_hard_failure(n_error, neutrino_diagnostics);
    }

    /*
     * Repair may have changed N. Compute the final diagnostics from the returned
     * candidate, while charged-current exchange below uses the un-repaired
     * physical endpoint selected by the number policy. The repaired closure
     * stays valid exactly while E/F are unchanged; a repair that mutates E/F
     * falls back to a fresh derive.
     */
    if(candidate.E == pre_repair_EF[0] && candidate.F[0] == pre_repair_EF[1]
       && candidate.F[1] == pre_repair_EF[2] && candidate.F[2] == pre_repair_EF[3]) {
      n_error = ghl_m1_neutrino_derive_current_from_closure(
            m1_params, nu_params, metric, prims_frozen, &candidate, &endpoint_closure,
            &endpoint_current);
    }
    else {
      n_error = ghl_m1_neutrino_derive_current(
            m1_params, nu_params, metric, prims_frozen, &candidate, &endpoint_current);
    }
    if(n_error != ghl_success) {
      return ghl_m1_neutrino_publish_hard_failure(n_error, neutrino_diagnostics);
    }

    // The bound applies to the final repaired endpoint.  Check it before
    // computing the exchange so a rejected state returns no
    // derived source data.
    ghl_m1_neutrino_populate_mean_energy_diagnostics(
          &candidate, &endpoint_current, nu_params, rates,
          &candidate_neutrino_diagnostics);
    const ghl_error_codes_t en_error
          = ghl_m1_neutrino_check_EN_bounds(&candidate, nu_params, &endpoint_current);
    if(en_error != ghl_success) {
      return ghl_m1_neutrino_publish_hard_failure(en_error, neutrino_diagnostics);
    }

    // Populate dYe_matter from the signed charged-current packet only. The
    // explicit n_b_cons argument fixes the host's baryon-number convention.
    double dL_rad_cc = 0.0;
    const ghl_error_codes_t cc_error = ghl_m1_neutrino_charged_current_lepton_delta(
          rates, dt_alpha, state_in->N, number_projected, physical_number_endpoint,
          number_endpoint_gamma, &dL_rad_cc);
    if(cc_error != ghl_success) {
      return ghl_m1_neutrino_publish_hard_failure(cc_error, neutrino_diagnostics);
    }
    const ghl_error_codes_t ye_error = ghl_m1_neutrino_assemble_exchange(
          state_in, &candidate, rates, dL_rad_cc, sqrt_detgamma, n_b_cons,
          &candidate_exchange);
    if(ye_error != ghl_success) {
      return ghl_m1_neutrino_publish_hard_failure(ye_error, neutrino_diagnostics);
    }

    // Update diagnostics.
    candidate_neutrino_diagnostics.source_converged++;

    candidate_solve_diagnostics.newton_iterations = schedule_result.total_iterations;
    candidate_solve_diagnostics.line_search_backtracks
          = schedule_result.total_backtracks;
    candidate_solve_diagnostics.fallback_substeps = successful_substeps;
    candidate_solve_diagnostics.used_fallback_substepping = successful_substeps > 1;
    candidate_solve_diagnostics.residual_max_norm = schedule_result.residual_max_norm;
    candidate_solve_diagnostics.residual_scaled_norm
          = schedule_result.residual_scaled_norm;
    candidate_solve_diagnostics.solution_path_flags
          = schedule_result.solution_path_flags;

    *state_out = candidate;
    *exchange = candidate_exchange;
    *solve_diagnostics = candidate_solve_diagnostics;
    *neutrino_diagnostics = candidate_neutrino_diagnostics;
    return ghl_success;
  }

  candidate_neutrino_diagnostics.source_terminal_fallbacks++;
  ghl_m1_neutrino_populate_mean_energy_diagnostics(
        state_in, &input_current, nu_params, rates, &candidate_neutrino_diagnostics);
  candidate_solve_diagnostics.fallback_substeps = schedule_result.last_schedule_substeps;
  candidate_solve_diagnostics.used_fallback_substepping = true;
  candidate_solve_diagnostics.solution_path_flags = schedule_result.solution_path_flags;
  *solve_diagnostics = candidate_solve_diagnostics;
  *neutrino_diagnostics = candidate_neutrino_diagnostics;
  return ghl_error_m1_implicit_terminal_fallback;
}

ghl_error_codes_t ghl_m1_solve_neutrino_implicit_homogeneous_update_with_number_policy(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims_frozen,
      const ghl_m1_neutrino_rates *restrict rates,
      const double dt,
      const double n_b_cons,
      const double thermalized_number_threshold,
      const ghl_m1_neutrino_state *restrict state_in,
      ghl_m1_neutrino_state *restrict state_out,
      ghl_m1_neutrino_exchange *restrict exchange,
      ghl_m1_implicit_solve_diagnostics *restrict solve_diagnostics,
      ghl_m1_neutrino_diagnostics *restrict neutrino_diagnostics) {
  // Use the analytic Jacobian for homogeneous updates. The residual
  // path still routes non-regular closure states to finite differences.
  return solve_neutrino_implicit_homogeneous_update(
        m1_params, nu_params, metric, prims_frozen, rates, dt, n_b_cons,
        thermalized_number_threshold, true, true, state_in, state_out, exchange,
        solve_diagnostics, neutrino_diagnostics);
}

ghl_error_codes_t ghl_m1_neutrino_frozen_spectral_predictor(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_rates *restrict rates,
      const double dt,
      const ghl_m1_neutrino_state *restrict initial,
      ghl_m1_neutrino_state *restrict guess) {
  ghl_m1_neutrino_parameters frozen = *nu_params;
  frozen.transported_spectrum = false;
  ghl_m1_neutrino_rates frozen_rates = *rates;
  frozen_rates.inelastic_scattering = false;
  ghl_m1_neutrino_exchange ignored_exchange;
  ghl_m1_implicit_solve_diagnostics ignored_solve;
  ghl_m1_neutrino_diagnostics ignored_neutrino = { 0 };

  if(rates->inelastic_scattering
     && solve_neutrino_implicit_homogeneous_update(
              m1_params, &frozen, metric, prims, &frozen_rates, dt, 1.0, -1.0, true,
              false, initial, guess, &ignored_exchange, &ignored_solve,
              &ignored_neutrino)
              == ghl_success) {
    return ghl_success;
  }
  ignored_neutrino = (ghl_m1_neutrino_diagnostics){ 0 };
  return solve_neutrino_implicit_homogeneous_update(
        m1_params, &frozen, metric, prims, &frozen_rates, dt, 1.0, -1.0, false, false,
        initial, guess, &ignored_exchange, &ignored_solve, &ignored_neutrino);
}

ghl_error_codes_t ghl_m1_solve_neutrino_implicit_homogeneous_update(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims_frozen,
      const ghl_m1_neutrino_rates *restrict rates,
      const double dt,
      const double n_b_cons,
      const ghl_m1_neutrino_state *restrict state_in,
      ghl_m1_neutrino_state *restrict state_out,
      ghl_m1_neutrino_exchange *restrict exchange,
      ghl_m1_implicit_solve_diagnostics *restrict solve_diagnostics,
      ghl_m1_neutrino_diagnostics *restrict neutrino_diagnostics) {
  return solve_neutrino_implicit_homogeneous_update(
        m1_params, nu_params, metric, prims_frozen, rates, dt, n_b_cons, -1.0, true,
        false, state_in, state_out, exchange, solve_diagnostics, neutrino_diagnostics);
}
