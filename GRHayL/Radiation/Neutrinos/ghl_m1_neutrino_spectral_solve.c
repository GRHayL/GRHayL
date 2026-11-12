#include "../ghl_m1_utils.h"
#include "ghl_m1_neutrino_implicit.h"
#include <float.h>
#include "ghl_m1_dense_solver.h"
#include <string.h>

/* The transported spectrum couples N to E/F. Solve all five backward-Euler
 * equations at the same endpoint. Baseline rates and matter are immutable;
 * the public source routine derives the trial spectrum afresh. In particular,
 * the finite-difference Jacobian differentiates the complete source operator.
 * No frozen-opacity Jacobian or thermalized-number projection is used here. */
typedef struct {
  const ghl_m1_parameters *m1;
  const ghl_m1_neutrino_parameters *nu;
  const ghl_metric_quantities *metric;
  const ghl_primitive_quantities *prims;
  const ghl_m1_neutrino_rates *rates;
  double h;
  double energy_scale;
  double number_scale;
  double base[5];
  bool closure_fallback;
} spectral_context;

static ghl_m1_neutrino_state unpack(const spectral_context *c, const double x[5]) {
  const ghl_m1_neutrino_state state = {
    .E = x[0] * c->energy_scale,
    .F = { x[1] * c->energy_scale, x[2] * c->energy_scale,
           x[3] * c->energy_scale },
    .N = x[4] * c->number_scale
  };
  return state;
}

static void pack(const spectral_context *c, const ghl_m1_neutrino_state *s,
                 double x[5]) {
  x[0] = s->E / c->energy_scale;
  for(int i = 0; i < 3; ++i) x[i + 1] = s->F[i] / c->energy_scale;
  x[4] = s->N / c->number_scale;
}

static ghl_error_codes_t residual(spectral_context *c, const double x[5], double r[5]) {
  for(int i = 0; i < 5; ++i)
    if(!isfinite(x[i])) return ghl_error_m1_implicit_admissibility;
  const ghl_m1_neutrino_state state = unpack(c, x);
  if(!isfinite(state.N) || state.N < c->nu->N_floor)
    return ghl_error_m1_implicit_admissibility;
  const ghl_m1_rad_state rad = ghl_m1_neutrino_project_rad_state(&state);
  ghl_error_codes_t error = ghl_m1_validate_realizability_state(
        c->m1, c->metric, &rad, 0.0, NULL);
  if(error != ghl_success) return ghl_error_m1_implicit_admissibility;
  ghl_m1_closure closure;
  error = ghl_m1_compute_closure_with_primitives(c->m1, c->metric, c->prims,
                                               &rad, &closure);
  if(error != ghl_success) return error;
  c->closure_fallback |= closure.solve_status == ghl_m1_closure_solve_endpoint_fallback
                     || closure.solve_status == ghl_m1_closure_solve_iteration_exhausted;
  /* At Eulerian rest the closure drops out of J and Gamma_N. Group each
   * residual about its representable BE ratio to avoid amplifying a rounded
   * emissivity-minus-absorption cancellation in stiff problems. Opacities
   * still depend on this trial and are differentiated by the Jacobian. */
  if(c->prims->vU[0] + c->metric->betaU[0] == 0.0
     && c->prims->vU[1] + c->metric->betaU[1] == 0.0
     && c->prims->vU[2] + c->metric->betaU[2] == 0.0) {
    ghl_m1_neutrino_opacities opacity;
    error = ghl_m1_compute_neutrino_spectral_opacities(
          c->nu, c->rates, state.E, state.N, &opacity);
    if(error != ghl_success) return error;
    const double coefficient[5] = {
      1.0 + c->h * opacity.kappa_a_E, 1.0 + c->h * opacity.kappa_tr,
      1.0 + c->h * opacity.kappa_tr, 1.0 + c->h * opacity.kappa_tr,
      1.0 + c->h * opacity.kappa_a_N
    };
    const double rhs[5] = {
      c->base[0] + c->h * (c->rates->eta_E / c->energy_scale),
      c->base[1], c->base[2], c->base[3],
      c->base[4] + c->h * (c->rates->eta_N / c->number_scale)
    };
    for(int i = 0; i < 5; ++i) {
      if(!isfinite(coefficient[i]) || !isfinite(rhs[i]))
        return ghl_error_m1_invalid_state;
      r[i] = coefficient[i] * (x[i] - rhs[i] / coefficient[i]);
    }
  } else {
    ghl_m1_sources source;
    double number_source;
    error = ghl_m1_compute_neutrino_interaction_sources_from_closure(
          c->m1, c->nu, c->metric, c->prims, &state, &closure, c->rates,
          &source, &number_source);
    if(error != ghl_success) return error;
    r[0] = x[0] - c->base[0] - c->h * (source.S_E / c->energy_scale);
    for(int i = 0; i < 3; ++i)
      r[i + 1] = x[i + 1] - c->base[i + 1]
               - c->h * (source.S[i] / c->energy_scale);
    r[4] = x[4] - c->base[4] - c->h * (number_source / c->number_scale);
  }
  for(int i = 0; i < 5; ++i)
    if(!isfinite(r[i])) return ghl_error_m1_invalid_state;
  return ghl_success;
}

/* This is the ordinary mixed tolerance in undensitized units. The number
 * equation's absolute tolerance is the energy tolerance divided by the fixed
 * equilibrium mean energy; its relative tolerance uses number density. */
static double merit(const spectral_context *c, const double x[5], const double r[5],
                    double *norm) {
  double value = 0.0;
  *norm = 0.0;
  const double e = fmax(fmax(fabs(x[0]), fabs(c->base[0])),
                        c->m1->E_floor / c->energy_scale);
  for(int i = 0; i < 5; ++i) {
    double scale = fmax(fabs(x[i]), fabs(c->base[i]));
    const double unit = i == 4 ? c->number_scale : c->energy_scale;
    double absolute = c->m1->newton_absolute_tolerance / unit;
    if(i == 4) {
      scale = fmax(scale, c->nu->N_floor / unit);
      absolute /= c->rates->mean_energy;
    } else scale = fmax(scale, e);
    const double denominator = absolute + c->m1->newton_tolerance * scale;
    if(denominator == 0.0 && r[i] == 0.0) continue;
    if(!isfinite(denominator) || denominator <= 0.0 || !isfinite(r[i])) return INFINITY;
    value = fmax(value, fabs(r[i]) / denominator);
    /* Diagnostics express all components in densitized energy units. */
    double dimensional = fabs(r[i]) * unit;
    if(i == 4) dimensional *= c->rates->mean_energy;
    *norm = fmax(*norm, dimensional * c->metric->sqrt_detgamma);
  }
  return value;
}

/* Reuse GRHayL's pivoted dense solver; the nonlinear variables are already
 * nondimensionalized by fixed physical energy and number scales. */
static bool linear_step(const double jac[5][5], const double r[5], double step[5]) {
  double matrix[5][5], rhs[5];
  memcpy(matrix, jac, sizeof(matrix));
  for(int i = 0; i < 5; ++i) rhs[i] = -r[i];
  return ghl_m1_dense_linear_solve(5, matrix, rhs, step) != 0;
}

static ghl_error_codes_t jacobian(spectral_context *c, const double x[5],
                                  const double r[5], double jac[5][5]) {
  for(int column = 0; column < 5; ++column) {
    const double unit = column == 4 ? c->number_scale : c->energy_scale;
    double absolute = c->m1->fd_epsilon_abs / unit;
    if(column == 4) absolute /= c->rates->mean_energy;
    double delta = fmax(c->m1->fd_epsilon_rel * fabs(x[column]), absolute);
    delta = fmax(delta, 8.0 * DBL_EPSILON * fmax(fabs(x[column]), 1.0));
    bool found = false;
    for(int retry = 0; retry < 12 && !found; ++retry, delta *= 0.5) {
      double plus[5], minus[5], rp[5], rm[5];
      memcpy(plus, x, sizeof(plus)); memcpy(minus, x, sizeof(minus));
      plus[column] += delta; minus[column] -= delta;
      const bool good_plus = plus[column] != x[column]
            && residual(c, plus, rp) == ghl_success;
      const bool good_minus = minus[column] != x[column]
            && residual(c, minus, rm) == ghl_success;
      if(!good_plus && !good_minus) continue;
      const double displacement = good_plus && good_minus ? plus[column] - minus[column]
                                  : (good_plus ? plus[column] - x[column]
                                               : x[column] - minus[column]);
      for(int row = 0; row < 5; ++row) {
        jac[row][column] = good_plus && good_minus ? (rp[row] - rm[row]) / displacement
                          : (good_plus ? (rp[row] - r[row]) / displacement
                                       : (r[row] - rm[row]) / displacement);
        if(!isfinite(jac[row][column])) return ghl_error_m1_invalid_implicit_jacobian;
      }
      found = true;
    }
    if(!found) return ghl_error_m1_invalid_implicit_jacobian;
  }
  return ghl_success;
}

static ghl_error_codes_t solve_step(spectral_context *c,
                                    const ghl_m1_neutrino_state *initial,
                                    ghl_m1_neutrino_state *endpoint,
                                    ghl_m1_implicit_solve_diagnostics *diag) {
  pack(c, initial, c->base);
  double x[5], r[5]; memcpy(x, c->base, sizeof(x));
  ghl_error_codes_t error = residual(c, x, r);
  if(error != ghl_success) return error;
  diag->residual_scaled_norm = merit(c, x, r, &diag->residual_max_norm);
  if(diag->residual_scaled_norm <= 1.0) { *endpoint = *initial; return ghl_success; }

  /* Reuse the existing frozen-rate solver only as a predictor. Its result is
   * never accepted without the full radiation-dependent residual test. */
  ghl_m1_neutrino_parameters frozen = *c->nu;
  frozen.transported_spectrum = false;
  ghl_m1_neutrino_state guess;
  ghl_m1_neutrino_exchange ignored_exchange;
  ghl_m1_implicit_solve_diagnostics ignored_solve;
  ghl_m1_neutrino_diagnostics ignored_neutrino = { 0 };
  if(c->h > 0.0 && ghl_m1_solve_neutrino_implicit_homogeneous_update(
        c->m1, &frozen, c->metric, c->prims, c->rates, c->h / c->metric->lapse,
        1.0, initial, &guess, &ignored_exchange, &ignored_solve, &ignored_neutrino)
        == ghl_success) {
    double candidate[5], candidate_r[5], ignored_norm;
    pack(c, &guess, candidate);
    if(residual(c, candidate, candidate_r) == ghl_success
       && merit(c, candidate, candidate_r, &ignored_norm) < merit(c, x, r, &ignored_norm)) {
      memcpy(x, candidate, sizeof(x)); memcpy(r, candidate_r, sizeof(r));
    }
  }

  for(int iteration = 0; iteration <= c->m1->newton_max_iterations; ++iteration) {
    const double m = merit(c, x, r, &diag->residual_max_norm);
    diag->residual_scaled_norm = m;
    if(m <= 1.0) { *endpoint = unpack(c, x); return ghl_success; }
    if(iteration == c->m1->newton_max_iterations) break;
    double jac[5][5], step[5];
    error = jacobian(c, x, r, jac);
    if(error != ghl_success) return error;
    if(!linear_step(jac, r, step)) return ghl_error_m1_invalid_implicit_jacobian;
    bool accepted = false;
    for(double factor = 1.0; factor >= 1.0 / 1024.0; factor *= 0.5) {
      double trial[5], trial_r[5], trial_norm;
      for(int i = 0; i < 5; ++i) trial[i] = x[i] + factor * step[i];
      error = residual(c, trial, trial_r);
      if(error == ghl_success && merit(c, trial, trial_r, &trial_norm) < m) {
        memcpy(x, trial, sizeof(x)); memcpy(r, trial_r, sizeof(r));
        accepted = true; break;
      }
      ++diag->line_search_backtracks;
    }
    ++diag->newton_iterations;
    if(!accepted) break;
  }
  return ghl_error_m1_implicit_solve_failure;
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
  if(m1_params == NULL || nu_params == NULL || metric == NULL || prims_frozen == NULL
     || rates == NULL || state_in == NULL || state_out == NULL || exchange == NULL
     || solve_diagnostics == NULL || neutrino_diagnostics == NULL)
    return ghl_error_m1_null_pointer;
  *state_out = *state_in;
  *exchange = (ghl_m1_neutrino_exchange){ 0 };
  ghl_m1_initialize_implicit_solve_diagnostics(solve_diagnostics);
  ghl_error_codes_t error = ghl_error_m1_invalid_state;
  if(!isfinite(dt) || dt < 0.0 || !isfinite(n_b_cons) || n_b_cons <= 0.0)
    goto hard_failure;
  if(!isfinite(metric->lapse) || metric->lapse <= 0.0
     || !isfinite(metric->sqrt_detgamma) || metric->sqrt_detgamma <= 0.0) {
    error = ghl_error_m1_invalid_metric; goto hard_failure;
  }
  error = ghl_m1_neutrino_validate_single_species_rates(rates, NULL);
  if(error != ghl_success) goto hard_failure;
  ghl_m1_neutrino_current current;
  error = ghl_m1_neutrino_derive_current(m1_params, nu_params, metric, prims_frozen,
                                       state_in, &current);
  if(error != ghl_success) goto hard_failure;
  /* N_floor is an endpoint repair, not a bound on the physical collision
   * solution. Keep physical N nonnegative during all substeps and repair only
   * after convergence, separately from charged-current lepton exchange. */
  ghl_m1_neutrino_parameters physical_nu = *nu_params;
  physical_nu.N_floor = 0.0;
  spectral_context c = {
    .m1 = m1_params, .nu = &physical_nu, .metric = metric, .prims = prims_frozen,
    .rates = rates, .energy_scale = fmax(state_in->E, rates->J_eq),
    .number_scale = fmax(state_in->N, rates->n_eq), .closure_fallback = false
  };
  if(c.number_scale == 0.0) c.number_scale = c.energy_scale / rates->mean_energy;
  if(!isfinite(c.energy_scale) || c.energy_scale <= 0.0
     || !isfinite(c.number_scale) || c.number_scale <= 0.0
     || !isfinite(dt * metric->lapse)) {
    error = ghl_error_m1_invalid_state; goto hard_failure;
  }
  for(int count = 1; count <= 16; count *= 2) {
    ghl_m1_neutrino_state endpoint = *state_in;
    ghl_m1_implicit_solve_diagnostics candidate;
    ghl_m1_initialize_implicit_solve_diagnostics(&candidate);
    c.h = (dt / count) * metric->lapse;
    bool success = true;
    for(int step = 0; step < count; ++step) {
      ghl_m1_neutrino_state next;
      error = solve_step(&c, &endpoint, &next, &candidate);
      if(error != ghl_success) { success = false; break; }
      endpoint = next;
    }
    candidate.fallback_substeps = count;
    candidate.used_fallback_substepping = count > 1;
    candidate.solution_path_flags = (count > 1 ? ghl_m1_solution_path_substepping : 0u)
        | (c.closure_fallback ? ghl_m1_solution_path_closure_fallback : 0u)
        | (candidate.line_search_backtracks ? ghl_m1_solution_path_line_search_backtracking : 0u);
    *solve_diagnostics = candidate;
    if(!success) continue;
    const double dL = ghl_m1_neutrino_backward_euler_lepton_delta_validated(
          rates->lepton_weight, state_in->N, endpoint.N);
    ghl_m1_neutrino_diagnostics candidate_neutrino = *neutrino_diagnostics;
    error = ghl_m1_repair_neutrino_state(
          m1_params, nu_params, metric, &endpoint, &candidate_neutrino);
    if(error != ghl_success) goto hard_failure;
    error = ghl_m1_neutrino_derive_current(m1_params, nu_params, metric, prims_frozen,
                                          &endpoint, &current);
    if(error != ghl_success) goto hard_failure;
    error = ghl_m1_neutrino_check_EN_bounds(&endpoint, nu_params, &current);
    if(error != ghl_success) goto hard_failure;
    ghl_m1_neutrino_exchange packet;
    error = ghl_m1_neutrino_assemble_exchange(state_in, &endpoint, rates, dL,
                                             metric->sqrt_detgamma, n_b_cons, &packet);
    if(error != ghl_success) goto hard_failure;
    *state_out = endpoint; *exchange = packet;
    solve_diagnostics->solution_path_flags |= ghl_m1_solution_path_endpoint_acceptance
          | (count == 1 ? ghl_m1_solution_path_primary_convergence : 0u);
    ++candidate_neutrino.source_converged;
    ghl_m1_neutrino_populate_mean_energy_diagnostics(
          &endpoint, &current, nu_params, rates, &candidate_neutrino);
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
