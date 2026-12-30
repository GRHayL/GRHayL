#include "ghl_m1_neutrino_spectral_solve.h"
#include "../ghl_m1_utils.h"
#include "ghl_m1_dense_solver.h"
#include <float.h>
#include <string.h>

static ghl_m1_neutrino_state
ghl_m1_spectral_unpack_state(const ghl_m1_spectral_context *context, const double x[5]) {
  const bool conserve_number = context->rates->inelastic_scattering
                               && context->rates->eta_N == 0.0
                               && context->rates->kappa_a_N == 0.0;
  ghl_m1_neutrino_state state = { .E = x[0] * context->energy_scale,
                                  .N = conserve_number ? context->conserved_number
                                                       : x[4] * context->number_scale };
  for(int i = 0; i < 3; ++i) {
    state.F[i] = x[i + 1] * context->energy_scale;
  }
  return state;
}

static void ghl_m1_spectral_pack_state(
      const ghl_m1_spectral_context *context,
      const ghl_m1_neutrino_state *state,
      double x[5]) {
  x[0] = state->E / context->energy_scale;
  for(int i = 0; i < 3; ++i) {
    x[i + 1] = state->F[i] / context->energy_scale;
  }
  x[4] = state->N / context->number_scale;
}

ghl_error_codes_t ghl_m1_spectral_compute_residual(
      ghl_m1_spectral_context *c,
      const double x[5],
      double r[5]) {
  for(int i = 0; i < 5; ++i) {
    if(!isfinite(x[i])) {
      return ghl_error_m1_implicit_admissibility;
    }
  }
  ghl_m1_neutrino_state state = ghl_m1_spectral_unpack_state(c, x);
  if(!isfinite(state.N) || state.N < c->nu->N_floor) {
    return ghl_error_m1_implicit_admissibility;
  }
  const ghl_m1_rad_state rad = ghl_m1_neutrino_project_rad_state(&state);
  ghl_error_codes_t error
        = ghl_m1_validate_realizability_state(c->m1, c->metric, &rad, 0.0, NULL);
  if(error != ghl_success) {
    return ghl_error_m1_implicit_admissibility;
  }
  ghl_m1_closure closure;
  error = ghl_m1_compute_closure_with_primitives(
        c->m1, c->metric, c->prims, &rad, &closure);
  if(error != ghl_success) {
    return error;
  }
  c->closure_fallback |= ghl_m1_neutrino_closure_fallback_status(&closure);
  /*
   * At Eulerian rest the closure drops out of J and Gamma_N. Group each
   * residual about its representable BE ratio to avoid amplifying a rounded
   * emissivity-minus-absorption cancellation in stiff problems. Opacities
   * still depend on this trial and are differentiated by the Jacobian.
   */
  if(c->prims->vU[0] + c->metric->betaU[0] == 0.0
     && c->prims->vU[1] + c->metric->betaU[1] == 0.0
     && c->prims->vU[2] + c->metric->betaU[2] == 0.0) {
    ghl_m1_neutrino_opacities opacity;
    ghl_m1_tiny_opacities tiny = { 0 };
    error = ghl_m1_neutrino_spectral_opacities_validated(
          c->nu, c->rates, state.E, state.N, &opacity, &tiny);
    if(error != ghl_success) {
      return error;
    }
    ghl_m1_neutrino_inelastic_coefficients inelastic = { 0 };
    if(c->rates->inelastic_scattering) {
      error = ghl_m1_neutrino_inelastic_coefficients_validated(
            c->rates, state.E, state.N, &inelastic, &c->inelastic_workspace);
      if(error != ghl_success) {
        return error;
      }
    }
    double coefficient[5]
          = { 1.0 + c->h * (opacity.kappa_a_E + inelastic.energy_relaxation),
              1.0 + c->h * (opacity.kappa_tr + inelastic.momentum_relaxation),
              1.0 + c->h * (opacity.kappa_tr + inelastic.momentum_relaxation),
              1.0 + c->h * (opacity.kappa_tr + inelastic.momentum_relaxation),
              1.0 + c->h * opacity.kappa_a_N };
    if(tiny.energy.mantissa || tiny.scattering.mantissa || tiny.number.mantissa) {
      const double energy = ghl_scaled_to_double_times(
            tiny.energy.mantissa, tiny.energy.exponent, c->h);
      const double drag
            = energy
              + ghl_scaled_to_double_times(
                    tiny.scattering.mantissa, tiny.scattering.exponent, c->h);
      coefficient[0] += energy;
      for(int i = 1; i <= 3; ++i) {
        coefficient[i] += drag;
      }
      coefficient[4] += ghl_scaled_to_double_times(
            tiny.number.mantissa, tiny.number.exponent, c->h);
    }
    const double rhs[5]
          = { c->base[0]
                    + c->h
                            * (c->rates->eta_E / c->energy_scale
                               + inelastic.energy_relaxation
                                       * (inelastic.J_eq_number / c->energy_scale)),
              c->base[1], c->base[2], c->base[3],
              c->base[4] + c->h * (c->rates->eta_N / c->number_scale) };
    for(int i = 0; i < 5; ++i) {
      if(!isfinite(coefficient[i]) || !isfinite(rhs[i])) {
        return ghl_error_m1_invalid_state;
      }
      r[i] = coefficient[i] * (x[i] - rhs[i] / coefficient[i]);
    }
  }
  else {
    ghl_m1_comoving comoving;
    double V[3], VD[3], W;
    error = ghl_m1_compute_comoving_moments_with_velocity(
          c->m1, c->metric, c->prims, &rad, &closure, &comoving, V, VD, &W);
    if(error != ghl_success) {
      return error;
    }
    ghl_m1_neutrino_current current;
    error = ghl_m1_neutrino_build_current_with_pressure(
          c->prims, c->metric, c->nu, &state, &comoving, &closure, V, W, &current);
    if(error != ghl_success) {
      return error;
    }
    ghl_m1_sources source;
    double number_source;
    error = ghl_m1_neutrino_project_interaction_sources_validated(
          c->nu, &state, c->rates, &comoving, &current, VD, W, &source, &number_source,
          NULL, &c->inelastic_workspace);
    if(error != ghl_success) {
      return error;
    }
    r[0] = x[0] - c->base[0] - c->h * (source.S_E / c->energy_scale);
    for(int i = 0; i < 3; ++i) {
      r[i + 1] = x[i + 1] - c->base[i + 1] - c->h * (source.S[i] / c->energy_scale);
    }
    r[4] = x[4] - c->base[4] - c->h * (number_source / c->number_scale);
  }
  for(int i = 0; i < 5; ++i) {
    if(!isfinite(r[i])) {
      return ghl_error_m1_invalid_state;
    }
  }
  return ghl_success;
}

/*
 * This is the ordinary mixed tolerance in undensitized units. The number
 * equation's absolute tolerance is the energy tolerance divided by the fixed
 * equilibrium mean energy; its relative tolerance uses number density.
 */
static double ghl_m1_spectral_compute_merit(
      const ghl_m1_spectral_context *c,
      const double x[5],
      const double r[5],
      double *norm) {
  double value = 0.0;
  *norm = 0.0;
  const double e
        = fmax(fmax(fabs(x[0]), fabs(c->base[0])), c->m1->E_floor / c->energy_scale);
  for(int i = 0; i < 5; ++i) {
    double scale = fmax(fabs(x[i]), fabs(c->base[i]));
    const double unit = i == 4 ? c->number_scale : c->energy_scale;
    double absolute = c->m1->newton_absolute_tolerance / unit;
    if(i == 4) {
      scale = fmax(scale, c->nu->N_floor / unit);
      absolute /= c->rates->mean_energy;
    }
    else {
      scale = fmax(scale, e);
    }
    const double denominator = absolute + c->m1->newton_tolerance * scale;
    if(denominator == 0.0 && r[i] == 0.0) {
      continue;
    }
    // The residual evaluator already checked r[i].
    if(!isfinite(denominator) || denominator <= 0.0) {
      return INFINITY;
    }
    value = fmax(value, fabs(r[i]) / denominator);
    // Diagnostics express all components in densitized energy units.
    double dimensional = fabs(r[i]) * unit;
    if(i == 4) {
      dimensional *= c->rates->mean_energy;
    }
    *norm = fmax(*norm, dimensional * c->metric->sqrt_detgamma);
  }
  return value;
}

/*
 * Reuse GRHayL's pivoted dense solver; the nonlinear variables are already
 * nondimensionalized by fixed physical energy and number scales.
 */
static bool ghl_m1_spectral_compute_newton_step(
      double jac[5][5],
      const double r[5],
      double step[5]) {
  double rhs[5];
  for(int i = 0; i < 5; ++i) {
    rhs[i] = -r[i];
  }
  return ghl_m1_dense_linear_solve_checked(5, jac[0], rhs, step) == ghl_success;
}

ghl_error_codes_t ghl_m1_spectral_compute_jacobian(
      ghl_m1_spectral_context *c,
      const double x[5],
      const double r[5],
      double jac[5][5]) {
  const bool base_omitted = c->inelastic_workspace.omitted_outside_radiation_domain;
  for(int column = 0; column < 5; ++column) {
    const double unit = column == 4 ? c->number_scale : c->energy_scale;
    double absolute = c->m1->fd_epsilon_abs / unit;
    if(column == 4) {
      absolute /= c->rates->mean_energy;
    }
    double delta = fmax(c->m1->fd_epsilon_rel * fabs(x[column]), absolute);
    delta = fmax(delta, 8.0 * DBL_EPSILON * fmax(fabs(x[column]), 1.0));
    bool found = false;
    for(int retry = 0; retry < 12 && !found; ++retry, delta *= 0.5) {
      double plus[5], minus[5], rp[5], rm[5];
      memcpy(plus, x, sizeof(plus));
      memcpy(minus, x, sizeof(minus));
      plus[column] += delta;
      minus[column] -= delta;
      // Each derivative uses the same scattering branch as the base residual.
      // The line search still evaluates the full source at every trial.
      const bool good_plus
            = plus[column] != x[column]
              && ghl_m1_spectral_compute_residual(c, plus, rp) == ghl_success
              && c->inelastic_workspace.omitted_outside_radiation_domain == base_omitted;
      const bool good_minus
            = minus[column] != x[column]
              && ghl_m1_spectral_compute_residual(c, minus, rm) == ghl_success
              && c->inelastic_workspace.omitted_outside_radiation_domain == base_omitted;
      if(!good_plus && !good_minus) {
        continue;
      }
      const double displacement
            = good_plus && good_minus
                    ? plus[column] - minus[column]
                    : (good_plus ? plus[column] - x[column] : x[column] - minus[column]);
      for(int row = 0; row < 5; ++row) {
        jac[row][column] = good_plus && good_minus
                                 ? (rp[row] - rm[row]) / displacement
                                 : (good_plus ? (rp[row] - r[row]) / displacement
                                              : (r[row] - rm[row]) / displacement);
        if(!isfinite(jac[row][column])) {
          return ghl_error_m1_invalid_implicit_jacobian;
        }
      }
      found = true;
    }
    if(!found) {
      return ghl_error_m1_invalid_implicit_jacobian;
    }
  }
  c->inelastic_workspace.omitted_outside_radiation_domain = base_omitted;
  return ghl_success;
}

ghl_error_codes_t ghl_m1_spectral_iterate_from_guess(
      ghl_m1_spectral_context *c,
      double x[5],
      double r[5],
      ghl_m1_neutrino_state *endpoint,
      ghl_m1_implicit_solve_diagnostics *diag) {
  double jac[5][5];
  const int max_iterations = c->m1->newton_max_iterations;
  // Evaluate the initial guess, then each accepted Newton step, including the last.
  for(int remaining = max_iterations; remaining >= 0; --remaining) {
    if(remaining < max_iterations) {
      double step[5], trial[5], trial_r[5], trial_norm;
      ghl_error_codes_t error = ghl_m1_spectral_compute_jacobian(c, x, r, jac);
      if(error != ghl_success) {
        return error;
      }
      if(!ghl_m1_spectral_compute_newton_step(jac, r, step)) {
        return ghl_error_m1_invalid_implicit_jacobian;
      }
      bool accepted = false;
      for(double factor = 1.0; factor >= 1.0 / 1024.0; factor *= 0.5) {
        for(int i = 0; i < 5; ++i) {
          trial[i] = x[i] + factor * step[i];
        }
        error = ghl_m1_spectral_compute_residual(c, trial, trial_r);
        if(error == ghl_success
           && ghl_m1_spectral_compute_merit(c, trial, trial_r, &trial_norm)
                    < diag->residual_scaled_norm) {
          memcpy(x, trial, sizeof(trial));
          memcpy(r, trial_r, sizeof(trial_r));
          accepted = true;
          break;
        }
        ++diag->line_search_backtracks;
      }
      ++diag->newton_iterations;
      if(!accepted) {
        break;
      }
    }
    diag->residual_scaled_norm
          = ghl_m1_spectral_compute_merit(c, x, r, &diag->residual_max_norm);
    if(diag->residual_scaled_norm <= 1.0) {
      *endpoint = ghl_m1_spectral_unpack_state(c, x);
      return ghl_success;
    }
  }
  return ghl_error_m1_implicit_solve_failure;
}

bool ghl_m1_spectral_thermal_guess(
      ghl_m1_spectral_context *c,
      const ghl_m1_neutrino_state *initial,
      double x[5],
      double r[5]) {
  ghl_m1_neutrino_state guess;
  ghl_m1_neutrino_current current;
  ghl_m1_neutrino_inelastic_coefficients inelastic;
  double V[3], VD[3], W;
  if(ghl_m1_neutrino_derive_current_with_velocity(
           c->m1, c->nu, c->metric, c->prims, initial, NULL, &current, NULL, V, VD, &W)
           != ghl_success
     || ghl_m1_neutrino_inelastic_coefficients_validated(
              c->rates, current.J, current.n_com, &inelastic, &c->inelastic_workspace)
              != ghl_success
     || inelastic.energy_source <= 0.0) {
    return false;
  }
  // Boost an isotropic spectrum at the initial comoving thermal target.
  // Newton recomputes the number current and target at the trial state.
  const double J = inelastic.J_eq_number;
  const double enthalpy_W2 = (4.0 / 3.0) * J * W * W;
  guess.E = J + (4.0 / 3.0) * J * (W - 1.0) * (W + 1.0);
  for(int i = 0; i < 3; ++i) {
    guess.F[i] = enthalpy_W2 * VD[i];
  }
  guess.N = initial->N;
  ghl_m1_spectral_pack_state(c, &guess, x);
  if(ghl_m1_spectral_compute_residual(c, x, r) != ghl_success
     || c->inelastic_workspace.omitted_outside_radiation_domain) {
    return false;
  }
  return true;
}

static ghl_error_codes_t ghl_m1_spectral_solve_step(
      ghl_m1_spectral_context *c,
      const ghl_m1_neutrino_state *initial,
      ghl_m1_neutrino_state *endpoint,
      ghl_m1_implicit_solve_diagnostics *diag) {
  c->conserved_number = initial->N;
  ghl_m1_spectral_pack_state(c, initial, c->base);
  double x[5], r[5];
  memcpy(x, c->base, sizeof(x));
  ghl_error_codes_t error = ghl_m1_spectral_compute_residual(c, x, r);
  if(error != ghl_success) {
    // At Eulerian rest elastic scattering conserves E and N, so even the
    // transported opacity is constant over the substep. If h*kappa exceeds
    // binary64, solve the flux equation directly in the original units.
    if(error == ghl_error_m1_invalid_state && !c->rates->inelastic_scattering
       && c->rates->kappa_a_E == 0.0 && c->rates->kappa_a_N == 0.0
       && c->prims->vU[0] + c->metric->betaU[0] == 0.0
       && c->prims->vU[1] + c->metric->betaU[1] == 0.0
       && c->prims->vU[2] + c->metric->betaU[2] == 0.0) {
      ghl_m1_neutrino_opacities opacity;
      if(ghl_m1_neutrino_spectral_opacities_validated(
               c->nu, c->rates, initial->E, initial->N, &opacity, NULL)
               == ghl_success
         && isinf(c->h * opacity.kappa_tr)) {
        *endpoint = *initial;
        for(int i = 0; i < 3; ++i) {
          ghl_m1_neutrino_compute_be_damping(
                initial->F[i], c->h, opacity.kappa_tr, &endpoint->F[i]);
        }
        diag->residual_scaled_norm = diag->residual_max_norm = 0.0;
        return ghl_success;
      }
    }
    return error;
  }
  diag->residual_scaled_norm
        = ghl_m1_spectral_compute_merit(c, x, r, &diag->residual_max_norm);
  if(diag->residual_scaled_norm <= 1.0) {
    *endpoint = *initial;
    return ghl_success;
  }

  // Reuse the existing frozen-rate solver only as a predictor. Its result is
  // never accepted without the full radiation-dependent residual test.
  ghl_m1_neutrino_state guess;
  if(c->h > 0.0
     && ghl_m1_neutrino_frozen_spectral_predictor(
              c->m1, c->nu, c->metric, c->prims, c->rates, c->h / c->metric->lapse,
              initial, &guess)
              == ghl_success) {
    double candidate[5], candidate_r[5], ignored_norm;
    const bool base_omitted = c->inelastic_workspace.omitted_outside_radiation_domain;
    ghl_m1_spectral_pack_state(c, &guess, candidate);
    if(ghl_m1_spectral_compute_residual(c, candidate, candidate_r) == ghl_success
       && ghl_m1_spectral_compute_merit(c, candidate, candidate_r, &ignored_norm)
                < diag->residual_scaled_norm) {
      memcpy(x, candidate, sizeof(x));
      memcpy(r, candidate_r, sizeof(r));
    }
    else {
      c->inelastic_workspace.omitted_outside_radiation_domain = base_omitted;
    }
  }

  error = ghl_m1_spectral_iterate_from_guess(c, x, r, endpoint, diag);
  if(error == ghl_success || !c->rates->inelastic_scattering) {
    return error;
  }

  // In cold spectra the heating rate can increase with energy. Newton
  // started on that side can step away from the hotter BE root. Retry
  // from isotropic, fixed-number thermal equilibrium in the fluid frame.
  if(!ghl_m1_spectral_thermal_guess(c, initial, x, r)) {
    return error;
  }
  return ghl_m1_spectral_iterate_from_guess(c, x, r, endpoint, diag);
}

ghl_error_codes_t ghl_m1_solve_neutrino_spectral_update_internal(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims_frozen,
      const ghl_m1_neutrino_rates *restrict rates,
      bool rates_validated,
      const double dt,
      const double n_b_cons,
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
  *state_out = *state_in;
  *exchange = (ghl_m1_neutrino_exchange){ 0 };
  ghl_m1_initialize_implicit_solve_diagnostics(solve_diagnostics);
  ghl_error_codes_t error = ghl_error_m1_invalid_state;
  if(!isfinite(dt) || dt < 0.0 || !isfinite(n_b_cons) || n_b_cons <= 0.0) {
    goto hard_failure;
  }
  if(!isfinite(metric->lapse) || metric->lapse <= 0.0 || !isfinite(metric->sqrt_detgamma)
     || metric->sqrt_detgamma <= 0.0) {
    error = ghl_error_m1_invalid_metric;
    goto hard_failure;
  }
  error = rates_validated ? ghl_success
                          : ghl_m1_neutrino_validate_single_species_rates(rates, NULL);
  if(error != ghl_success) {
    goto hard_failure;
  }
  ghl_m1_neutrino_current current;
  error = ghl_m1_neutrino_derive_current(
        m1_params, nu_params, metric, prims_frozen, state_in, &current);
  if(error != ghl_success) {
    goto hard_failure;
  }
  // N_floor is an endpoint repair, not a bound on the physical collision
  // solution. Keep physical N nonnegative during all substeps and repair only
  // after convergence, separately from charged-current lepton exchange.
  ghl_m1_neutrino_parameters physical_nu = *nu_params;
  physical_nu.N_floor = 0.0;
  ghl_m1_spectral_context c = { .m1 = m1_params,
                                .nu = &physical_nu,
                                .metric = metric,
                                .prims = prims_frozen,
                                .rates = rates,
                                .energy_scale = fmax(state_in->E, rates->J_eq),
                                .number_scale = fmax(state_in->N, rates->n_eq),
                                .closure_fallback = false };
  // Positive admission permits exact vacuum. With zero LTE targets,
  // Kirchhoff balance forces zero emission and scattering has no seeds.
  if(!isfinite(dt * metric->lapse)) {
    error = ghl_error_m1_invalid_state;
    goto hard_failure;
  }
  if(c.energy_scale == 0.0 && c.number_scale == 0.0) {
    error = ghl_m1_neutrino_check_EN_bounds(state_in, nu_params, &current);
    if(error != ghl_success) {
      goto hard_failure;
    }
    solve_diagnostics->residual_scaled_norm = solve_diagnostics->residual_max_norm = 0.0;
    solve_diagnostics->solution_path_flags = ghl_m1_solution_path_primary_convergence
                                             | ghl_m1_solution_path_endpoint_acceptance;
    ++neutrino_diagnostics->source_converged;
    ghl_m1_neutrino_populate_mean_energy_diagnostics(
          state_in, &current, nu_params, rates, neutrino_diagnostics);
    return ghl_success;
  }
  if(c.number_scale == 0.0) {
    c.number_scale = c.energy_scale / rates->mean_energy;
  }
  if(c.energy_scale <= 0.0 || !isfinite(c.number_scale) || c.number_scale <= 0.0) {
    error = ghl_error_m1_invalid_state;
    goto hard_failure;
  }
  const int limit = ghl_m1_neutrino_max_substeps(m1_params->host_owns_source_retries);
  for(int count = 1; count <= limit; count *= 2) {
    ghl_m1_neutrino_state endpoint = *state_in;
    ghl_m1_implicit_solve_diagnostics candidate;
    ghl_m1_initialize_implicit_solve_diagnostics(&candidate);
    c.h = (dt / count) * metric->lapse;
    bool success = true;
    for(int step = 0; step < count; ++step) {
      ghl_m1_neutrino_state next;
      error = ghl_m1_spectral_solve_step(&c, &endpoint, &next, &candidate);
      if(error != ghl_success) {
        success = false;
        break;
      }
      // Scaling and unpacking can change an invariant by one ulp.
      if(rates->eta_N == 0.0 && rates->kappa_a_N == 0.0) {
        next.N = endpoint.N;
      }
      if(!rates->inelastic_scattering && rates->kappa_a_E == 0.0
         && prims_frozen->vU[0] + metric->betaU[0] == 0.0
         && prims_frozen->vU[1] + metric->betaU[1] == 0.0
         && prims_frozen->vU[2] + metric->betaU[2] == 0.0) {
        next.E = endpoint.E;
      }
      endpoint = next;
    }
    candidate.fallback_substeps = count;
    candidate.used_fallback_substepping = count > 1;
    candidate.solution_path_flags
          = (count > 1 ? ghl_m1_solution_path_substepping : 0u)
            | (c.closure_fallback ? ghl_m1_solution_path_closure_fallback : 0u)
            | (candidate.line_search_backtracks
                     ? ghl_m1_solution_path_line_search_backtracking
                     : 0u);
    *solve_diagnostics = candidate;
    if(!success) {
      // Overflow in a scaled residual can be step-dependent. A material
      // table failure, in contrast, cannot be cured by halving the step.
      if(error != ghl_error_m1_invalid_state
         && !ghl_m1_schedule_error_allows_retry(error)) {
        goto hard_failure;
      }
      continue;
    }
    const double dL = ghl_m1_neutrino_backward_euler_lepton_delta_validated(
          rates->lepton_weight, state_in->N, endpoint.N);
    ghl_m1_neutrino_diagnostics candidate_neutrino = *neutrino_diagnostics;
    error = ghl_m1_repair_neutrino_state(
          m1_params, nu_params, metric, &endpoint, &candidate_neutrino);
    if(error != ghl_success) {
      goto hard_failure;
    }
    ghl_m1_neutrino_current endpoint_current;
    error = ghl_m1_neutrino_derive_current(
          m1_params, nu_params, metric, prims_frozen, &endpoint, &endpoint_current);
    if(error != ghl_success) {
      goto hard_failure;
    }
    error = ghl_m1_neutrino_check_EN_bounds(&endpoint, nu_params, &endpoint_current);
    if(error != ghl_success) {
      goto hard_failure;
    }
    ghl_m1_neutrino_exchange packet;
    error = ghl_m1_neutrino_assemble_exchange(
          state_in, &endpoint, rates, dL, metric->sqrt_detgamma, n_b_cons, &packet);
    if(error != ghl_success) {
      goto hard_failure;
    }
    *state_out = endpoint;
    *exchange = packet;
    solve_diagnostics->solution_path_flags
          |= ghl_m1_solution_path_endpoint_acceptance
             | (count == 1 ? ghl_m1_solution_path_primary_convergence : 0u);
    ++candidate_neutrino.source_converged;
    ghl_m1_neutrino_populate_mean_energy_diagnostics(
          &endpoint, &endpoint_current, nu_params, rates, &candidate_neutrino);
    *neutrino_diagnostics = candidate_neutrino;
    return ghl_success;
  }
  solve_diagnostics->solution_path_flags |= ghl_m1_solution_path_terminal_failure;
  ++neutrino_diagnostics->source_terminal_fallbacks;
  ghl_m1_neutrino_populate_mean_energy_diagnostics(
        state_in, &current, nu_params, rates, neutrino_diagnostics);
  return ghl_error_m1_implicit_terminal_fallback;
hard_failure:
  ++neutrino_diagnostics->source_failures;
  return error;
}

ghl_error_codes_t ghl_m1_solve_neutrino_spectral_update(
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
  return ghl_m1_solve_neutrino_spectral_update_internal(
        m1_params, nu_params, metric, prims_frozen, rates, false, dt, n_b_cons, state_in,
        state_out, exchange, solve_diagnostics, neutrino_diagnostics);
}
