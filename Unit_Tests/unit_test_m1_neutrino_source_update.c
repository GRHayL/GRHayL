#include "../GRHayL/Radiation/ghl_m1_utils.h"
#include "m1_helpers/m1_source_checks.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <string.h>

/*
 * Check the local neutrino source update with reproducible radiation
 * states and frozen rates. Verify that failed updates leave the outputs
 * unchanged.
 */

void require_zero_exchange(
      const ghl_m1_neutrino_exchange *restrict exchange,
      const char *restrict operation,
      const int case_index) {
  M1_TEST_REQUIRE_CLOSE(exchange->dN_rad_total, 0.0, 0.0, 0.0, operation, case_index);
  M1_TEST_REQUIRE_CLOSE(exchange->dL_rad_cc, 0.0, 0.0, 0.0, operation, case_index);
  M1_TEST_REQUIRE_CLOSE(exchange->dE_rad, 0.0, 0.0, 0.0, operation, case_index);
  M1_TEST_REQUIRE_CLOSE(exchange->dTau_matter, 0.0, 0.0, 0.0, operation, case_index);
  M1_TEST_REQUIRE_CLOSE(exchange->dYe_matter, 0.0, 0.0, 0.0, operation, case_index);
  for(int direction = 0; direction < 3; ++direction) {
    M1_TEST_REQUIRE_CLOSE(
          exchange->dF_rad[direction], 0.0, 0.0, 0.0, operation, case_index);
    M1_TEST_REQUIRE_CLOSE(
          exchange->dS_matter[direction], 0.0, 0.0, 0.0, operation, case_index);
  }
}

void require_state_finite_and_admissible(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_m1_neutrino_state *restrict state,
      const int case_index) {
  M1_TEST_REQUIRE(
        isfinite(state->N) && isfinite(state->E), "published state has nonfinite N or E",
        case_index);
  M1_TEST_REQUIRE(
        state->N >= nu_params->N_floor && state->E >= m1_params->E_floor,
        "published state violates configured floors", case_index);
  double flux_squared = 0.0;
  for(int i = 0; i < 3; ++i) {
    M1_TEST_REQUIRE(
          isfinite(state->F[i]), "published state has a nonfinite flux", case_index);
    for(int j = 0; j < 3; ++j) {
      flux_squared += metric->gammaUU[i][j] * state->F[i] * state->F[j];
    }
  }
  M1_TEST_REQUIRE(
        isfinite(flux_squared) && flux_squared >= 0.0, "published flux norm is invalid",
        case_index);
  M1_TEST_REQUIRE(
        flux_squared <= state->E * state->E * (1.0 - m1_params->epsilon_c) + 1.0e-12,
        "published state violates the realizability cone", case_index);
}

void require_exchange_contract(
      const ghl_m1_neutrino_state *restrict state_transport,
      const ghl_m1_neutrino_state *restrict state_out,
      const ghl_m1_neutrino_exchange *restrict exchange,
      const ghl_metric_quantities *restrict metric,
      const double n_b_cons,
      const int case_index) {
  M1_TEST_REQUIRE_CLOSE(
        exchange->dN_rad_total, state_out->N - state_transport->N, 1.0e-11, 1.0e-13,
        "total number exchange", case_index);
  M1_TEST_REQUIRE_CLOSE(
        exchange->dE_rad, state_out->E - state_transport->E, 1.0e-11, 1.0e-13,
        "energy exchange", case_index);
  M1_TEST_REQUIRE_CLOSE(
        exchange->dTau_matter, -metric->sqrt_detgamma * exchange->dE_rad, 1.0e-11,
        1.0e-13, "matter energy exchange", case_index);
  for(int direction = 0; direction < 3; ++direction) {
    M1_TEST_REQUIRE_CLOSE(
          exchange->dF_rad[direction],
          state_out->F[direction] - state_transport->F[direction], 1.0e-11, 1.0e-13,
          "flux exchange", case_index);
    M1_TEST_REQUIRE_CLOSE(
          exchange->dS_matter[direction],
          -metric->sqrt_detgamma * exchange->dF_rad[direction], 1.0e-11, 1.0e-13,
          "matter momentum exchange", case_index);
  }
  M1_TEST_REQUIRE_CLOSE(
        exchange->dYe_matter, -exchange->dL_rad_cc / n_b_cons, 1.0e-11, 1.0e-13,
        "electron-fraction exchange", case_index);
}

ghl_m1_neutrino_source_options branched_options(void) {
  return (ghl_m1_neutrino_source_options){
    .policy = ghl_m1_neutrino_source_branched_compatibility,
    .thick_equilibrium_threshold = 0.5,
    .scattering_threshold = 0.5,
    .thermalized_number_threshold = -1.0,
    .allow_closure_fallback = true,
    .interaction_sources_already_applied = false,
    .ye_policy = ghl_m1_neutrino_ye_from_charged_current
  };
}

static void test_source_regimes(
      const ghl_m1_parameters *restrict m1_params,
      m1_test_rng *restrict rng) {
  static const ghl_m1_neutrino_source_path_t expected_paths[4]
        = { ghl_m1_neutrino_source_path_thin_explicit,
            ghl_m1_neutrino_source_path_thick_equilibrium,
            ghl_m1_neutrino_source_path_scattering_dominated,
            ghl_m1_neutrino_source_path_general_implicit };
  static const double kappa_a_E[4] = { 0.10, 4.0, 0.0, 2.0 };
  static const double kappa_s[4] = { 0.10, 1.0, 4.0, 0.10 };

  for(int case_index = 0; case_index < SOURCE_RANDOM_CASES; ++case_index) {
    const int regime = case_index % 4;
    ghl_metric_quantities metric;
    make_metric(rng, m1_test_rng_between(rng, 0.55, 1.45), &metric);
    ghl_primitive_quantities prims;
    make_primitives(&prims);
    ghl_m1_neutrino_parameters nu_params;
    make_neutrino_parameters(&nu_params);
    ghl_m1_neutrino_rates rates;
    make_rates(
          ghl_m1_neutrino_nue, 0.08, kappa_a_E[regime], kappa_s[regime], 1.0, 2.0, 0.0,
          0.0, &rates);
    ghl_m1_neutrino_state state_input, state_transport, state_out;
    make_state(rng, &metric, &state_transport);
    state_input = state_transport;
    // Use distinct states to check that the source step starts from state_transport.
    state_input.E *= 0.73;
    state_input.N *= 1.17;
    for(int i = 0; i < 3; ++i) {
      state_input.F[i] *= 0.73;
    }

    ghl_m1_neutrino_exchange exchange;
    ghl_m1_neutrino_source_diagnostics diagnostics;
    ghl_m1_neutrino_diagnostics neutrino_diagnostics;
    ghl_m1_neutrino_diagnostics_initialize(&neutrino_diagnostics);
    ghl_m1_neutrino_source_options options = branched_options();
    if(regime == 3) {
      options.thick_equilibrium_threshold = 0.0;
      options.scattering_threshold = 0.0;
    }
    ghl_error_codes_t error = ghl_m1_solve_neutrino_source_update(
          &options, m1_params, &nu_params, &metric, &prims, &rates, &state_input,
          &state_transport, 1.0, 3.0, &state_out, &exchange, &diagnostics,
          &neutrino_diagnostics);
    M1_TEST_REQUIRE_ERROR(error, ghl_success, "source regime update", case_index);
    M1_TEST_REQUIRE(
          diagnostics.path == expected_paths[regime], "unexpected source-regime path",
          case_index);
    M1_TEST_REQUIRE(
          !diagnostics.terminal_no_update, "source regime unexpectedly terminal",
          case_index);
    require_state_finite_and_admissible(
          m1_params, &nu_params, &metric, &state_out, case_index);
    require_exchange_contract(
          &state_transport, &state_out, &exchange, &metric, 3.0, case_index);
    M1_TEST_REQUIRE(
          neutrino_diagnostics.source_converged > 0,
          "successful source path did not record convergence", case_index);
  }
}

static void test_combined_flux_damping(const ghl_m1_parameters *params) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  const ghl_primitive_quantities rest = { .u0 = 1.0 };
  ghl_m1_neutrino_parameters nu;
  make_neutrino_parameters(&nu);
  ghl_m1_neutrino_rates rates;
  make_rates(ghl_m1_neutrino_nue, 0.0, 0.75, 0.75, 1.0, 1.0, 0.0, 0.0, &rates);
  const ghl_m1_neutrino_state state = { .N = 1.0, .E = 1.0, .F = { 0.2, 0, 0 } };
  ghl_m1_neutrino_state out;
  ghl_m1_neutrino_exchange exchange;
  ghl_m1_neutrino_source_diagnostics diag;
  ghl_m1_neutrino_source_options options = branched_options();
  ghl_m1_neutrino_diagnostics nd;
  ghl_m1_neutrino_diagnostics_initialize(&nd);
  options.thick_equilibrium_threshold = options.scattering_threshold = 0.0;
  ghl_abort_if_error(ghl_m1_solve_neutrino_source_update(
        &options, params, &nu, &metric, &rest, &rates, &state, &state, 1.0, 1.0, &out,
        &exchange, &diag, &nd));
  // Backward Euler gives F/(1 + dt*kappa_tr).
  M1_TEST_REQUIRE_CLOSE(out.F[0], 0.08, 1.e-10, 1.e-12, "combined flux damping", 1000);

  // A nonfinite repair budget rejects the explicit trial before publishing it.
  ghl_m1_neutrino_diagnostics broken_budget = { .repair_dN = INFINITY };
  int admitted;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_try_neutrino_explicit_thin_update_with_diagnostics(
              params, &nu, &metric, &rest, &rates, .1, 1., &state, &admitted, &out,
              &exchange, &broken_budget),
        ghl_error_m1_invalid_state, "invalid thin-trial repair budget", 1000);
  M1_TEST_REQUIRE(
        admitted && !memcmp(&out, &state, sizeof state),
        "failed thin trial published state", 1000);
  require_zero_exchange(&exchange, "failed thin trial published exchange", 1000);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              &options, params, &nu, &metric, &rest, &rates, &state, &state, .1, 1.,
              &out, &exchange, &diag, &broken_budget),
        ghl_error_m1_invalid_state, "invalid dispatched repair budget", 1000);
  M1_TEST_REQUIRE(
        !memcmp(&out, &state, sizeof state) && broken_budget.source_failures == 1,
        "failed dispatcher published trial", 1000);
  require_zero_exchange(&exchange, "failed dispatcher published exchange", 1000);

  // A counterpropagating beam sees dt*kappa*W*(1+v) = 1.5.
  ghl_m1_parameters beam_params = *params;
  beam_params.epsilon_c = 0.0;
  const ghl_primitive_quantities moving = { .u0 = 1.25, .vU = { 0.6 } };
  const ghl_m1_neutrino_state beam = { .N = 1, .E = 1, .F = { -1, 0, 0 } };
  make_rates(ghl_m1_neutrino_nue, 0.75, 0.75, 0., 0., 1., 0., 0., &rates);
  int thin;
  ghl_abort_if_error(ghl_m1_try_neutrino_explicit_thin_update(
        &beam_params, &nu, &metric, &moving, &rates, 1., 1., &beam, &thin, &out,
        &exchange));
  M1_TEST_REQUIRE(
        thin == 0 && out.E == beam.E && out.F[0] == beam.F[0] && out.N == beam.N,
        "counterpropagating beam thin trial", 1001);
  ghl_abort_if_error(ghl_m1_solve_neutrino_source_update(
        &options, &beam_params, &nu, &metric, &moving, &rates, &beam, &beam, 1., 1.,
        &out, &exchange, &diag, &nd));
  M1_TEST_REQUIRE(
        diag.path == ghl_m1_neutrino_source_path_general_implicit,
        "counterpropagating beam implicit retry", 1001);
  M1_TEST_REQUIRE_CLOSE(out.E, 0.4, 1.e-10, 0.0, "implicit beam energy", 1001);
  M1_TEST_REQUIRE_CLOSE(out.F[0], -0.4, 1.e-10, 0.0, "implicit beam flux", 1001);

  const ghl_primitive_quantities transverse_fluid
        = { .u0 = 1.0 / sqrt(.91), .vU = { .3 } };
  const ghl_m1_neutrino_state transverse = { .E = 1, .N = 1, .F = { -.5, .01, 0 } };
  make_rates(ghl_m1_neutrino_nue, 0, 0, 1, 1, 1, 0, 0, &rates);
  for(int i = 0; i < 2; ++i) {
    ghl_abort_if_error(ghl_m1_try_neutrino_explicit_thin_update(
          params, &nu, &metric, &transverse_fluid, &rates, i ? .1 : .9, 1, &transverse,
          &thin, &out, &exchange));
    M1_TEST_REQUIRE(thin == i && out.F[1] > 0, "transverse scattering flux", 1002);
  }

  ghl_metric_quantities bad_metric = metric;
  bad_metric.gammaUU[0][0] = NAN;
  const ghl_m1_sources scatter = { .S = { .1 } };
  bool retry;
  out = transverse;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_thin_trial(
              params, &bad_metric, &transverse_fluid, &scatter, .1, &out, &retry),
        ghl_error_m1_invalid_metric, "invalid metric in moving thin trial", 1002);

  for(int axis = 0; axis < 3; ++axis) {
    ghl_primitive_quantities fluid = { .u0 = transverse_fluid.u0 };
    fluid.vU[axis] = .3;
    const int perpendicular = (axis + 1) % 3;
    ghl_m1_sources reversal = { 0 };
    reversal.S[perpendicular] = -.2;
    out = (ghl_m1_neutrino_state){ .E = 1, .N = 1 };
    out.F[perpendicular] = .1;
    ghl_abort_if_error(ghl_m1_neutrino_thin_trial(
          params, &metric, &fluid, &reversal, 1, &out, &retry));
    M1_TEST_REQUIRE(retry, "transverse reversal in rotated frame", 1002);
  }
  // The covariant velocity can round to zero in a stretched coordinate.
  ghl_metric_quantities stretched;
  ghl_initialize_metric(1., 0., 0., 0., 0x1p-500, 0., 0., 1., 0., 1., &stretched);
  const ghl_primitive_quantities slow = { .u0 = 1., .vU = { 0x1p-600 } };
  const ghl_m1_sources unchanged = { 0 };
  out = (ghl_m1_neutrino_state){ .E = 1., .N = 1., .F = { 0., .1 } };
  ghl_abort_if_error(ghl_m1_neutrino_thin_trial(
        params, &stretched, &slow, &unchanged, 1., &out, &retry));
  M1_TEST_REQUIRE(!retry && out.F[1] == .1, "unresolved covariant velocity", 1002);
  // For a diagonal velocity the transverse projection is F_y - F_x.
  const ghl_primitive_quantities diagonal
        = { .u0 = 1. / sqrt(.875), .vU = { .25, .25 } };
  const double small = DBL_EPSILON, large = 64 * DBL_EPSILON;
  const struct {
    double before, after;
    bool retry;
  } offsets[] = { { small, -large, false },
                  { large, -small, false },
                  { large, -large, true } };
  for(int i = 0; i < 3; ++i) {
    out = (ghl_m1_neutrino_state){ .E = 1,
                                   .N = 1,
                                   .F = { .25, .25 + offsets[i].before } };
    const ghl_m1_sources change = { .S = { 0, offsets[i].after - offsets[i].before } };
    ghl_abort_if_error(ghl_m1_neutrino_thin_trial(
          params, &metric, &diagonal, &change, 1., &out, &retry));
    M1_TEST_REQUIRE(
          retry == offsets[i].retry, "roundoff at transverse flux reversal", 1002);
  }
  ghl_m1_parameters positive = *params;
  positive.state_admission = ghl_m1_state_admission_positive;
  for(int initial_energy = 0; initial_energy <= 1; ++initial_energy) {
    out = (ghl_m1_neutrino_state){ .E = initial_energy };
    const ghl_m1_sources drain = { .S_E = -out.E };
    ghl_abort_if_error(ghl_m1_neutrino_thin_trial(
          &positive, &metric, &diagonal, &drain, 1., &out, &retry));
    M1_TEST_REQUIRE(
          retry == (initial_energy > 0), "moving thin trial at zero energy", 1002);
  }
  for(int component = 0; component < 4; ++component) {
    ghl_m1_sources invalid = { 0 };
    if(component == 0) {
      invalid.S_E = NAN;
    }
    else {
      invalid.S[component - 1] = NAN;
    }
    out = transverse;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_neutrino_thin_trial(
                params, &metric, &transverse_fluid, &invalid, 1, &out, &retry),
          ghl_error_m1_invalid_state, "nonfinite thin trial", 1002);
  }

  const double opacity = .21 * DBL_MAX;
  make_rates(ghl_m1_neutrino_nue, 0, opacity, 0, 0, 1, 0, 0, &rates);
  ghl_m1_sources source;
  double number;
  ghl_abort_if_error(ghl_m1_compute_neutrino_interaction_sources(
        &beam_params, &nu, &metric, &moving, &beam, &rates, &source, &number));
  M1_TEST_REQUIRE_CLOSE(
        source.S_E / opacity, -2, 1.e-14, 0, "beam absorption energy", 1003);
  M1_TEST_REQUIRE_CLOSE(
        source.S[0] / opacity, 2, 1.e-14, 0, "beam absorption momentum", 1003);
}

static void test_source_base_and_lapse_scaling(
      const ghl_m1_parameters *restrict m1_params,
      m1_test_rng *restrict rng) {
  ghl_metric_quantities metric_half, metric_one;
  make_metric(rng, 0.5, &metric_half);
  metric_one = metric_half;
  metric_one.lapse = 1.0;
  metric_one.lapseinv = 1.0;
  metric_one.lapseinv2 = 1.0;
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_parameters nu_params;
  make_neutrino_parameters(&nu_params);
  ghl_m1_neutrino_rates rates;
  make_rates(ghl_m1_neutrino_nue, 0.12, 0.20, 0.10, 1.0, 2.0, 0.0, 0.0, &rates);
  ghl_m1_neutrino_state state_transport;
  make_state(rng, &metric_half, &state_transport);
  ghl_m1_neutrino_state state_input = state_transport;
  state_input.E *= 0.4;
  state_input.N *= 1.6;
  for(int i = 0; i < 3; ++i) {
    state_input.F[i] *= 0.4;
  }
  ghl_m1_neutrino_source_options options = branched_options();
  options.thick_equilibrium_threshold = 0.0;
  options.scattering_threshold = 0.0;
  ghl_m1_neutrino_state out_half, out_one, out_zero;
  ghl_m1_neutrino_exchange exchange_half, exchange_one, exchange_zero;
  ghl_m1_neutrino_source_diagnostics diagnostics_half, diagnostics_one, diagnostics_zero;
  ghl_m1_neutrino_diagnostics nd_half, nd_one, nd_zero;
  ghl_m1_neutrino_diagnostics_initialize(&nd_half);
  ghl_m1_neutrino_diagnostics_initialize(&nd_one);
  ghl_m1_neutrino_diagnostics_initialize(&nd_zero);

  ghl_error_codes_t error = ghl_m1_solve_neutrino_source_update(
        &options, m1_params, &nu_params, &metric_half, &prims, &rates, &state_input,
        &state_transport, 0.4, 3.0, &out_half, &exchange_half, &diagnostics_half,
        &nd_half);
  M1_TEST_REQUIRE_ERROR(error, ghl_success, "half-lapse source update", 1000);
  error = ghl_m1_solve_neutrino_source_update(
        &options, m1_params, &nu_params, &metric_one, &prims, &rates, &state_input,
        &state_transport, 0.2, 3.0, &out_one, &exchange_one, &diagnostics_one, &nd_one);
  M1_TEST_REQUIRE_ERROR(error, ghl_success, "unit-lapse source update", 1001);
  for(int component = 0; component < 3; ++component) {
    M1_TEST_REQUIRE_CLOSE(
          out_half.F[component], out_one.F[component], 2.0e-10, 2.0e-12,
          "lapse-scaled flux", 1002);
  }
  M1_TEST_REQUIRE_CLOSE(
        out_half.N, out_one.N, 2.0e-10, 2.0e-12, "lapse-scaled number", 1002);
  M1_TEST_REQUIRE_CLOSE(
        out_half.E, out_one.E, 2.0e-10, 2.0e-12, "lapse-scaled energy", 1002);

  error = ghl_m1_solve_neutrino_source_update(
        &options, m1_params, &nu_params, &metric_half, &prims, &rates, &state_input,
        &state_transport, 0.0, 3.0, &out_zero, &exchange_zero, &diagnostics_zero,
        &nd_zero);
  M1_TEST_REQUIRE_ERROR(error, ghl_success, "zero-timestep source update", 1003);
  M1_TEST_REQUIRE(
        memcmp(&out_zero, &state_transport, sizeof(out_zero)) == 0,
        "zero-timestep update changed the source base", 1003);
  require_zero_exchange(&exchange_zero, "zero-timestep exchange", 1003);
}

static void test_scaled_ratio_underflow_consumers(void) {
  const double true_min = ldexp(DBL_MIN, -52);
  ghl_m1_neutrino_parameters nu_params = { 0 };
  ghl_m1_neutrino_rates rates = { 0 };
  rates.kappa_a_N = 1.0;
  rates.n_eq = 1.0;
  rates.J_eq = true_min;
  rates.mean_energy = true_min;
  const ghl_m1_neutrino_state state_base = { .N = 1.0 };
  double N_out = -1.0;

  // If the final quotient itself is not representable, the endpoint must
  // be rejected if it would round to zero.
  rates.mean_energy = DBL_MAX;
  const ghl_m1_neutrino_current nonrepresentable_current
        = { .J = DBL_MIN, .Gamma_N = DBL_MIN };
  N_out = -2.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_update_endpoint_number_with_policy(
              &nu_params, &rates, 0.0, 0.0, 0.0, &state_base, &nonrepresentable_current,
              &N_out, NULL),
        ghl_error_m1_invalid_state, "nonrepresentable projected endpoint", 1211);
  M1_TEST_REQUIRE(N_out == -2.0, "failed projected endpoint changed its output", 1211);
}

static void
test_thermalized_number_projection(const ghl_m1_parameters *restrict m1_params) {
  m1_test_rng rng = { .state = UINT64_C(0x4d315f544845524d) };
  ghl_metric_quantities metric;
  make_metric(&rng, 1.0, &metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_parameters nu_params;
  make_neutrino_parameters(&nu_params);
  ghl_m1_neutrino_rates rates;
  make_rates(ghl_m1_neutrino_nue, 1.0, 0.0, 0.0, 1.0, 2.0, 0.0, 0.0, &rates);
  const ghl_m1_neutrino_state state_transport
        = { .N = 0.25, .E = 2.0, .F = { 0.0, 0.0, 0.0 } };
  const ghl_m1_neutrino_state state_input = state_transport;
  ghl_m1_neutrino_source_options ordinary_options = branched_options();
  ghl_m1_neutrino_source_options projection_options = ordinary_options;
  projection_options.thermalized_number_threshold = 0.0;
  ghl_m1_neutrino_state ordinary_out, projection_out;
  ghl_m1_neutrino_exchange ordinary_exchange, projection_exchange;
  ghl_m1_neutrino_source_diagnostics ordinary_diagnostics, projection_diagnostics;
  ghl_m1_neutrino_diagnostics ordinary_nd, projection_nd;
  ghl_m1_neutrino_diagnostics_initialize(&ordinary_nd);
  ghl_m1_neutrino_diagnostics_initialize(&projection_nd);

  ghl_error_codes_t error = ghl_m1_solve_neutrino_source_update(
        &ordinary_options, m1_params, &nu_params, &metric, &prims, &rates, &state_input,
        &state_transport, 0.0, 3.0, &ordinary_out, &ordinary_exchange,
        &ordinary_diagnostics, &ordinary_nd);
  M1_TEST_REQUIRE_ERROR(error, ghl_success, "ordinary number endpoint", 1100);
  error = ghl_m1_solve_neutrino_source_update(
        &projection_options, m1_params, &nu_params, &metric, &prims, &rates,
        &state_input, &state_transport, 0.0, 3.0, &projection_out, &projection_exchange,
        &projection_diagnostics, &projection_nd);
  M1_TEST_REQUIRE_ERROR(error, ghl_success, "thermalized number endpoint", 1101);
  M1_TEST_REQUIRE(
        ordinary_diagnostics.path == ghl_m1_neutrino_source_path_thin_explicit
              && projection_diagnostics.path
                       == ghl_m1_neutrino_source_path_thin_explicit,
        "thermalized number case did not use the thin endpoint", 1101);
  /*
   * Even without Newton iterations, the solver must return a consistent
   * implicit record: ghl_m1_implicit_solve_diagnostics documents that success
   * implies residual_scaled_norm <= 1, so the initializer's INFINITY sentinels
   * must not survive beside the convergence flags.
   */
  M1_TEST_REQUIRE(
        isfinite(ordinary_diagnostics.implicit.residual_scaled_norm)
              && ordinary_diagnostics.implicit.residual_scaled_norm <= 1.0
              && isfinite(ordinary_diagnostics.implicit.residual_max_norm)
              && ordinary_diagnostics.implicit.newton_iterations == 0
              && ordinary_diagnostics.implicit.line_search_backtracks == 0
              && ordinary_diagnostics.implicit.fallback_substeps == 1
              && !ordinary_diagnostics.implicit.used_fallback_substepping,
        "thin branch published an incoherent implicit solve record", 1102);
  M1_TEST_REQUIRE(
        isfinite(projection_diagnostics.implicit.residual_scaled_norm)
              && projection_diagnostics.implicit.residual_scaled_norm <= 1.0
              && projection_diagnostics.implicit.newton_iterations == 0,
        "projected thin branch published an incoherent implicit solve record", 1102);

  M1_TEST_REQUIRE_CLOSE(
        ordinary_out.N, state_transport.N, 0.0, 0.0, "ordinary number endpoint", 1100);
  M1_TEST_REQUIRE_CLOSE(
        projection_out.N, 1.0, 1.0e-12, 1.0e-12, "thermalized number projection", 1101);
  M1_TEST_REQUIRE(
        projection_out.N != ordinary_out.N, "thermalized number threshold had no effect",
        1101);
  require_exchange_contract(
        &state_transport, &projection_out, &projection_exchange, &metric, 3.0, 1101);
}

static void test_branched_general_thermalized_number_projection(
      const ghl_m1_parameters *restrict m1_params) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_parameters nu_params;
  make_neutrino_parameters(&nu_params);
  ghl_m1_neutrino_rates rates;
  make_rates(ghl_m1_neutrino_nue, 1.0, 2.0, 0.0, 1.0, 2.0, 0.0, 0.0, &rates);

  const ghl_m1_neutrino_state state_transport
        = { .N = 0.5, .E = 4.0, .F = { 0.0, 0.0, 0.0 } };
  const ghl_m1_neutrino_state state_input = state_transport;

  // Make both stiff shortcuts ineligible without testing their private
  // selector order. The flat/rest-frame E/F endpoint is independently
  // (4 + 1*4)/(1 + 1*2) = 8/3.
  ghl_m1_neutrino_source_options projected_options = branched_options();
  projected_options.thick_equilibrium_threshold = DBL_MAX;
  projected_options.scattering_threshold = DBL_MAX;
  projected_options.thermalized_number_threshold = 0.0;
  ghl_m1_neutrino_source_options disabled_options = projected_options;
  disabled_options.thermalized_number_threshold = -1.0;
  const ghl_m1_neutrino_source_options *const options[3]
        = { &disabled_options, NULL, &projected_options };
  const double expected_N[3] = { 0.75, 0.75, 4.0 / 3.0 };
  const double expected_dL_rad_cc[3] = { 0.25, 0.25, -1.0 / 3.0 };
  const double expected_dYe_matter[3] = { -1.0 / 12.0, -1.0 / 12.0, 1.0 / 9.0 };
  const char *const labels[3] = { "branched general disabled thermalized endpoint",
                                  "default implicit disabled thermalized endpoint",
                                  "branched general thermalized endpoint" };

  for(int case_index = 0; case_index < 3; ++case_index) {
    ghl_m1_neutrino_state state_out;
    ghl_m1_neutrino_exchange exchange;
    ghl_m1_neutrino_source_diagnostics diagnostics;
    ghl_m1_neutrino_diagnostics neutrino_diagnostics;
    ghl_m1_neutrino_diagnostics_initialize(&neutrino_diagnostics);
    const ghl_error_codes_t error = ghl_m1_solve_neutrino_source_update(
          options[case_index], m1_params, &nu_params, &metric, &prims, &rates,
          &state_input, &state_transport, 1.0, 3.0, &state_out, &exchange, &diagnostics,
          &neutrino_diagnostics);
    M1_TEST_REQUIRE_ERROR(error, ghl_success, labels[case_index], 1102 + case_index);
    M1_TEST_REQUIRE(
          diagnostics.path == ghl_m1_neutrino_source_path_general_implicit
                && !diagnostics.terminal_no_update,
          "thermalized general case did not use the general endpoint",
          1102 + case_index);
    M1_TEST_REQUIRE_CLOSE(
          state_out.E, 8.0 / 3.0, 2.0e-11, 2.0e-13,
          "thermalized general energy endpoint", 1102 + case_index);
    M1_TEST_REQUIRE_CLOSE(
          state_out.N, expected_N[case_index], 2.0e-11, 2.0e-13,
          "thermalized general number endpoint", 1102 + case_index);
    for(int direction = 0; direction < 3; ++direction) {
      M1_TEST_REQUIRE_CLOSE(
            state_out.F[direction], 0.0, 0.0, 0.0, "thermalized general flux endpoint",
            1102 + case_index);
    }
    require_exchange_contract(
          &state_transport, &state_out, &exchange, &metric, 3.0, 1102 + case_index);
    M1_TEST_REQUIRE_CLOSE(
          exchange.dL_rad_cc, expected_dL_rad_cc[case_index], 2.0e-11, 2.0e-13,
          "thermalized endpoint charged-current exchange", 1102 + case_index);
    M1_TEST_REQUIRE_CLOSE(
          exchange.dYe_matter, expected_dYe_matter[case_index], 2.0e-11, 2.0e-13,
          "thermalized endpoint Y_e exchange", 1102 + case_index);
  }
}

static void
test_stiff_branch_arithmetic_boundaries(const ghl_m1_parameters *restrict m1_params) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_parameters nu_params;
  make_neutrino_parameters(&nu_params);
  const ghl_m1_neutrino_state state_transport
        = { .N = 1.0, .E = 2.0, .F = { 0.0, 0.0, 0.0 } };
  const ghl_m1_neutrino_state state_input = state_transport;

  // Powers of two make the products exact before the
  // intermediate overflows or underflows. The rates for all three species remain
  // finite and satisfy the public rate identities.
  const double opacity_large = ldexp(1.0, 600);
  const double dt_large = ldexp(1.0, 600);
  const double dt_small = ldexp(1.0, -600);
  M1_TEST_REQUIRE(
        isfinite(opacity_large) && isfinite(dt_large) && isfinite(dt_small),
        "stiff arithmetic fixture is not finite", 1290);

  ghl_m1_neutrino_rates rates[2];
  make_rates(
        ghl_m1_neutrino_nue, 0.0, opacity_large, 0.0, 1.0, 1.0, 0.0, 0.0, &rates[0]);
  make_rates(
        ghl_m1_neutrino_nue, 0.0, 0.0, opacity_large, 1.0, 1.0, 0.0, 0.0, &rates[1]);
  const double dt[2] = { dt_small, dt_large };
  const double expected_E[2] = { 1.5, 2.0 };
  const ghl_m1_neutrino_source_path_t expected_path[2]
        = { ghl_m1_neutrino_source_path_thick_equilibrium,
            ghl_m1_neutrino_source_path_scattering_dominated };
  const char *const labels[2]
        = { "thick opacity-product overflow", "scattering optical-depth overflow" };

  for(int case_index = 0; case_index < 2; ++case_index) {
    ghl_m1_neutrino_source_options options = branched_options();
    ghl_m1_neutrino_state state_out;
    ghl_m1_neutrino_exchange exchange;
    ghl_m1_neutrino_source_diagnostics diagnostics;
    ghl_m1_neutrino_diagnostics neutrino_diagnostics;
    ghl_m1_neutrino_diagnostics_initialize(&neutrino_diagnostics);
    const ghl_error_codes_t error = ghl_m1_solve_neutrino_source_update(
          &options, m1_params, &nu_params, &metric, &prims, &rates[case_index],
          &state_input, &state_transport, dt[case_index], 3.0, &state_out, &exchange,
          &diagnostics, &neutrino_diagnostics);
    M1_TEST_REQUIRE_ERROR(error, ghl_success, labels[case_index], 1291 + case_index);
    M1_TEST_REQUIRE(
          diagnostics.path == expected_path[case_index]
                && !diagnostics.terminal_no_update,
          "stiff arithmetic selected the wrong public path", 1291 + case_index);
    M1_TEST_REQUIRE_CLOSE(
          state_out.N, state_transport.N, 0.0, 0.0, "stiff arithmetic number endpoint",
          1291 + case_index);
    M1_TEST_REQUIRE_CLOSE(
          state_out.E, expected_E[case_index], 2.0e-11, 2.0e-13,
          "stiff arithmetic energy endpoint", 1291 + case_index);
    for(int direction = 0; direction < 3; ++direction) {
      M1_TEST_REQUIRE_CLOSE(
            state_out.F[direction], 0.0, 0.0, 0.0, "stiff arithmetic flux endpoint",
            1291 + case_index);
    }
    require_exchange_contract(
          &state_transport, &state_out, &exchange, &metric, 3.0, 1291 + case_index);
  }

  /*
   * The endpoint below is genuinely above DBL_MAX, not merely an overflowing
   * intermediate. In flat space with v=3/5 and chi=1/3, the independent
   * isotropic Lorentz transformation gives W^2(1+v^2/3)=7/4,
   * J_transport=(7/8) DBL_MAX, J_endpoint=(67/72) DBL_MAX, and
   * E_endpoint=(469/288) DBL_MAX. The margins are wide enough
   * that the failure does not depend on compiler expression contraction.
   */
  prims.vU[0] = 0.6;
  prims.u0 = 1.25;
  const long double velocity = 0.6L;
  const long double W_squared = 1.0L / (1.0L - velocity * velocity);
  const long double isotropic_boost_factor
        = W_squared * (1.0L + velocity * velocity / 3.0L);
  const long double J_transport_over_max = 0.5L * isotropic_boost_factor;
  const long double dtau = 4.0L / 5.0L;
  const long double J_endpoint_over_max = (J_transport_over_max + dtau) / (1.0L + dtau);
  const long double E_endpoint_over_max = isotropic_boost_factor * J_endpoint_over_max;
  M1_TEST_REQUIRE(
        E_endpoint_over_max > 1.5L,
        "nonrepresentable endpoint oracle is not above DBL_MAX", 1295);

  ghl_m1_neutrino_rates nonrepresentable_rates;
  make_rates(
        ghl_m1_neutrino_nue, 0.0, 1.0, 0.0, DBL_MAX, 1.0, 0.0, 0.0,
        &nonrepresentable_rates);
  const ghl_m1_neutrino_state nonrepresentable_state
        = { .N = 1.0, .E = 0.5 * DBL_MAX, .F = { 0.0, 0.0, 0.0 } };
  ghl_m1_neutrino_source_options nonrepresentable_options = branched_options();
  ghl_m1_neutrino_state state_out
        = { .N = -41.0, .E = -42.0, .F = { -43.0, -44.0, -45.0 } };
  ghl_m1_neutrino_exchange exchange = { .dN_rad_total = -46.0,
                                        .dL_rad_cc = -47.0,
                                        .dE_rad = -48.0,
                                        .dF_rad = { -49.0, -50.0, -51.0 },
                                        .dTau_matter = -52.0,
                                        .dS_matter = { -53.0, -54.0, -55.0 },
                                        .dYe_matter = -56.0 };
  ghl_m1_neutrino_source_diagnostics diagnostics;
  ghl_m1_neutrino_diagnostics neutrino_diagnostics;
  ghl_m1_neutrino_diagnostics_initialize(&neutrino_diagnostics);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              &nonrepresentable_options, m1_params, &nu_params, &metric, &prims,
              &nonrepresentable_rates, &nonrepresentable_state, &nonrepresentable_state,
              1.0, 3.0, &state_out, &exchange, &diagnostics, &neutrino_diagnostics),
        ghl_error_m1_invalid_state, "genuinely nonrepresentable thick endpoint", 1295);
  M1_TEST_REQUIRE(
        memcmp(&state_out, &nonrepresentable_state, sizeof(state_out)) == 0,
        "nonrepresentable thick endpoint changed state", 1295);
  require_zero_exchange(&exchange, "nonrepresentable thick endpoint exchange", 1295);
  M1_TEST_REQUIRE(
        diagnostics.path == ghl_m1_neutrino_source_path_hard_failure
              && !diagnostics.terminal_no_update
              && neutrino_diagnostics.source_failures == 1,
        "nonrepresentable endpoint failure was not transactional", 1295);

  // A positive thick threshold with both opacities zero selects no thick
  // branch: the scaled stiffness product is exactly zero and must compare
  // below the threshold without saturating.
  ghl_m1_neutrino_rates zero_opacity_rates;
  make_rates(
        ghl_m1_neutrino_nue, 0.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, &zero_opacity_rates);
  ghl_m1_neutrino_source_options zero_opacity_options = branched_options();
  zero_opacity_options.thick_equilibrium_threshold = 0.5;
  ghl_m1_neutrino_state zero_opacity_out;
  ghl_m1_neutrino_exchange zero_opacity_exchange;
  ghl_m1_neutrino_source_diagnostics zero_opacity_diagnostics;
  ghl_m1_neutrino_diagnostics zero_opacity_nd;
  ghl_m1_neutrino_diagnostics_initialize(&zero_opacity_nd);
  const ghl_error_codes_t zero_opacity_error = ghl_m1_solve_neutrino_source_update(
        &zero_opacity_options, m1_params, &nu_params, &metric, &prims,
        &zero_opacity_rates, &state_input, &state_transport, 1.0, 3.0, &zero_opacity_out,
        &zero_opacity_exchange, &zero_opacity_diagnostics, &zero_opacity_nd);
  M1_TEST_REQUIRE_ERROR(
        zero_opacity_error, ghl_success, "zero-opacity thick selection", 1296);
  M1_TEST_REQUIRE(
        zero_opacity_diagnostics.path == ghl_m1_neutrino_source_path_thin_explicit,
        "zero-opacity stiffness did not skip the thick branch", 1296);
  require_state_finite_and_admissible(
        m1_params, &nu_params, &metric, &zero_opacity_out, 1296);
  require_exchange_contract(
        &state_transport, &zero_opacity_out, &zero_opacity_exchange, &metric, 3.0, 1296);

  /*
   * A thick-selected step whose dtau*kappa_a_E overflows takes the ratio's
   * scaled-denominator fallback inside the predictor while the endpoint stays
   * at the representable equilibrium. Restore the rest fluid first: the
   * calculation above uses v = 3/5.
   */
  make_primitives(&prims);
  ghl_m1_neutrino_rates overflow_predictor_rates;
  make_rates(
        ghl_m1_neutrino_nue, 0.0, opacity_large, 0.0, 1.0, 1.0, 0.0, 0.0,
        &overflow_predictor_rates);
  ghl_m1_neutrino_source_options overflow_predictor_options = branched_options();
  overflow_predictor_options.thick_equilibrium_threshold = 0.5;
  ghl_m1_neutrino_state overflow_predictor_out;
  ghl_m1_neutrino_exchange overflow_predictor_exchange;
  ghl_m1_neutrino_source_diagnostics overflow_predictor_diagnostics;
  ghl_m1_neutrino_diagnostics overflow_predictor_nd;
  ghl_m1_neutrino_diagnostics_initialize(&overflow_predictor_nd);
  const ghl_error_codes_t overflow_predictor_error = ghl_m1_solve_neutrino_source_update(
        &overflow_predictor_options, m1_params, &nu_params, &metric, &prims,
        &overflow_predictor_rates, &state_input, &state_transport, dt_large, 3.0,
        &overflow_predictor_out, &overflow_predictor_exchange,
        &overflow_predictor_diagnostics, &overflow_predictor_nd);
  M1_TEST_REQUIRE_ERROR(
        overflow_predictor_error, ghl_success, "thick predictor denominator overflow",
        1297);
  M1_TEST_REQUIRE(
        overflow_predictor_diagnostics.path
              == ghl_m1_neutrino_source_path_thick_equilibrium,
        "thick predictor overflow selected the wrong path", 1297);
  require_state_finite_and_admissible(
        m1_params, &nu_params, &metric, &overflow_predictor_out, 1297);
  require_exchange_contract(
        &state_transport, &overflow_predictor_out, &overflow_predictor_exchange, &metric,
        3.0, 1297);

  // A predictor whose dtau*kappa overflows while dtau*eta stays finite takes
  // the ratio's denominator fallback and still lands on the equilibrium.
  make_primitives(&prims);
  ghl_m1_neutrino_rates denominator_overflow_rates;
  make_rates(
        ghl_m1_neutrino_nue, 0.0, opacity_large, 0.0, 1.0, dt_small, 0.0, 0.0,
        &denominator_overflow_rates);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_validate_neutrino_rates(&denominator_overflow_rates, NULL), ghl_success,
        "denominator-overflow predictor rates", 1298);
  ghl_m1_neutrino_source_options denominator_overflow_options = branched_options();
  denominator_overflow_options.thick_equilibrium_threshold = 0.5;
  ghl_m1_neutrino_state denominator_overflow_out;
  ghl_m1_neutrino_exchange denominator_overflow_exchange;
  ghl_m1_neutrino_source_diagnostics denominator_overflow_diagnostics;
  ghl_m1_neutrino_diagnostics denominator_overflow_nd;
  ghl_m1_neutrino_diagnostics_initialize(&denominator_overflow_nd);
  const ghl_error_codes_t denominator_overflow_error
        = ghl_m1_solve_neutrino_source_update(
              &denominator_overflow_options, m1_params, &nu_params, &metric, &prims,
              &denominator_overflow_rates, &state_input, &state_transport, dt_large, 3.0,
              &denominator_overflow_out, &denominator_overflow_exchange,
              &denominator_overflow_diagnostics, &denominator_overflow_nd);
  M1_TEST_REQUIRE_ERROR(
        denominator_overflow_error, ghl_success, "thick predictor denominator overflow",
        1298);
  M1_TEST_REQUIRE(
        denominator_overflow_diagnostics.path
              == ghl_m1_neutrino_source_path_thick_equilibrium,
        "denominator overflow selected the wrong path", 1298);
  require_state_finite_and_admissible(
        m1_params, &nu_params, &metric, &denominator_overflow_out, 1298);
  require_exchange_contract(
        &state_transport, &denominator_overflow_out, &denominator_overflow_exchange,
        &metric, 3.0, 1298);
}

static void
test_reachable_scaled_ratio_failure(const ghl_m1_parameters *restrict m1_params) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_parameters nu_params;
  make_neutrino_parameters(&nu_params);

  /*
   * The one-ULP excess in eta_E is within the provider validator's stated
   * representational slack, but makes the exact endpoint eta_E/kappa_a_E
   * exceed DBL_MAX.  The direct BE products overflow, so the public thick
   * branch must use the scaled fallback and reject that nonrepresentable
   * quotient, restoring the transport state and clearing the exchange.
   */
  ghl_m1_neutrino_rates rates;
  make_rates(ghl_m1_neutrino_nux, 0.0, 0.5, 0.0, DBL_MAX, 1.0, 0.0, 0.0, &rates);
  rates.eta_E = nextafter(0.5 * DBL_MAX, INFINITY);
  ghl_m1_neutrino_diagnostics rate_diagnostics;
  ghl_m1_neutrino_diagnostics_initialize(&rate_diagnostics);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_validate_neutrino_rates(&rates, &rate_diagnostics), ghl_success,
        "representational-slack rates were rejected", 1297);

  const ghl_m1_neutrino_state state_transport
        = { .N = 1.0, .E = DBL_MAX, .F = { 0.0, 0.0, 0.0 } };
  const ghl_m1_neutrino_state state_input = state_transport;
  ghl_m1_neutrino_source_options options = branched_options();
  ghl_m1_neutrino_state state_out
        = { .N = -41.0, .E = -42.0, .F = { -43.0, -44.0, -45.0 } };
  ghl_m1_neutrino_exchange exchange = { .dN_rad_total = -46.0,
                                        .dL_rad_cc = -47.0,
                                        .dE_rad = -48.0,
                                        .dF_rad = { -49.0, -50.0, -51.0 },
                                        .dTau_matter = -52.0,
                                        .dS_matter = { -53.0, -54.0, -55.0 },
                                        .dYe_matter = -56.0 };
  ghl_m1_neutrino_source_diagnostics diagnostics;
  ghl_m1_neutrino_diagnostics neutrino_diagnostics;
  ghl_m1_neutrino_diagnostics_initialize(&neutrino_diagnostics);

  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              &options, m1_params, &nu_params, &metric, &prims, &rates, &state_input,
              &state_transport, DBL_MAX, 3.0, &state_out, &exchange, &diagnostics,
              &neutrino_diagnostics),
        ghl_error_m1_invalid_state, "representational-slack thick endpoint was accepted",
        1297);
  M1_TEST_REQUIRE(
        memcmp(&state_out, &state_transport, sizeof(state_out)) == 0,
        "scaled-ratio failure changed the state", 1297);
  require_zero_exchange(&exchange, "scaled-ratio failure exchange", 1297);
  M1_TEST_REQUIRE(
        diagnostics.path == ghl_m1_neutrino_source_path_hard_failure
              && !diagnostics.terminal_no_update
              && neutrino_diagnostics.source_failures == 1,
        "scaled-ratio failure was not published transactionally", 1297);
}

static void test_repairs_and_transactional_failures(
      const ghl_m1_parameters *restrict m1_params,
      m1_test_rng *restrict rng) {
  ghl_metric_quantities metric;
  make_metric(rng, 1.0, &metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_parameters nu_params;
  make_neutrino_parameters(&nu_params);
  ghl_m1_neutrino_parameters repair_nu_params = nu_params;
  repair_nu_params.N_floor = 1.0;
  ghl_m1_neutrino_state repair_state = { .N = 0.25,
                                         .E = 0.5 * m1_params->E_floor,
                                         .F = { 2.0 * m1_params->E_floor, 0.0, 0.0 } };
  ghl_m1_neutrino_diagnostics repair_diagnostics;
  ghl_m1_neutrino_diagnostics_initialize(&repair_diagnostics);
  repair_diagnostics.repair_stage = ghl_m1_neutrino_repair_stage_post_source;
  repair_diagnostics.repair_lepton_weight = 1.0;
  const ghl_error_codes_t repair_error = ghl_m1_repair_neutrino_state(
        m1_params, &repair_nu_params, &metric, &repair_state, &repair_diagnostics);
  M1_TEST_REQUIRE_ERROR(repair_error, ghl_success, "neutrino state repair", 3000);
  M1_TEST_REQUIRE_CLOSE(
        repair_state.N, repair_nu_params.N_floor, 0.0, 0.0, "number floor repair", 3000);
  M1_TEST_REQUIRE_CLOSE(
        repair_state.E, m1_params->E_floor, 0.0, 0.0, "energy floor repair", 3000);
  M1_TEST_REQUIRE(
        repair_diagnostics.N_floor_repairs == 1 && repair_diagnostics.EF_repairs == 1,
        "repair diagnostics did not record both repairs", 3000);
  M1_TEST_REQUIRE(
        repair_diagnostics.repair_dN > 0.0 && repair_diagnostics.repair_dE > 0.0,
        "repair magnitude budget was not updated", 3000);

  ghl_m1_neutrino_rates rates;
  make_rates(ghl_m1_neutrino_nue, 0.10, 0.10, 0.10, 1.0, 2.0, 0.0, 0.0, &rates);
  ghl_m1_neutrino_state state_transport;
  make_state(rng, &metric, &state_transport);
  ghl_m1_neutrino_state state_input = state_transport;
  ghl_m1_neutrino_state state_out = { .N = -9.0, .E = -8.0, .F = { -7.0, -6.0, -5.0 } };
  ghl_m1_neutrino_exchange exchange = { .dN_rad_total = -1.0,
                                        .dL_rad_cc = -2.0,
                                        .dE_rad = -3.0,
                                        .dF_rad = { -4.0, -5.0, -6.0 },
                                        .dTau_matter = -7.0,
                                        .dS_matter = { -8.0, -9.0, -10.0 },
                                        .dYe_matter = -11.0 };
  ghl_m1_neutrino_source_diagnostics diagnostics;
  ghl_m1_neutrino_diagnostics neutrino_diagnostics;
  ghl_m1_neutrino_diagnostics_initialize(&neutrino_diagnostics);
  rates.eta_N = -1.0;
  const ghl_error_codes_t rate_error = ghl_m1_solve_neutrino_source_update(
        NULL, m1_params, &nu_params, &metric, &prims, &rates, &state_input,
        &state_transport, 0.1, 3.0, &state_out, &exchange, &diagnostics,
        &neutrino_diagnostics);
  M1_TEST_REQUIRE_ERROR(
        rate_error, ghl_error_m1_microphysics_failure, "invalid-rate source update",
        3001);
  M1_TEST_REQUIRE(
        memcmp(&state_out, &state_transport, sizeof(state_out)) == 0,
        "invalid-rate failure changed output state", 3001);
  require_zero_exchange(&exchange, "invalid-rate transactional exchange", 3001);
  M1_TEST_REQUIRE(
        diagnostics.path == ghl_m1_neutrino_source_path_hard_failure,
        "invalid-rate failure path was not reported", 3001);

  make_rates(ghl_m1_neutrino_nue, 0.10, 0.10, 0.10, 1.0, 2.0, 0.0, 0.0, &rates);
  state_input.E = NAN;
  state_out = (ghl_m1_neutrino_state){ .N = -1.0, .E = -2.0, .F = { -3.0, -4.0, -5.0 } };
  exchange.dE_rad = -13.0;
  const ghl_error_codes_t state_error = ghl_m1_solve_neutrino_source_update(
        NULL, m1_params, &nu_params, &metric, &prims, &rates, &state_input,
        &state_transport, 0.1, 3.0, &state_out, &exchange, &diagnostics,
        &neutrino_diagnostics);
  M1_TEST_REQUIRE_ERROR(
        state_error, ghl_error_m1_invalid_state, "invalid-state source update", 3002);
  M1_TEST_REQUIRE(
        memcmp(&state_out, &state_transport, sizeof(state_out)) == 0,
        "invalid-state failure changed output state", 3002);
  require_zero_exchange(&exchange, "invalid-state transactional exchange", 3002);

  state_input = state_transport;
  ghl_m1_neutrino_source_options double_application = branched_options();
  double_application.interaction_sources_already_applied = true;
  state_out = (ghl_m1_neutrino_state){ .N = -1.0, .E = -2.0, .F = { -3.0, -4.0, -5.0 } };
  const ghl_error_codes_t double_error = ghl_m1_solve_neutrino_source_update(
        &double_application, m1_params, &nu_params, &metric, &prims, &rates,
        &state_input, &state_transport, 0.1, 3.0, &state_out, &exchange, &diagnostics,
        &neutrino_diagnostics);
  M1_TEST_REQUIRE_ERROR(
        double_error, ghl_error_m1_source_double_application,
        "double-application source update", 3003);
  M1_TEST_REQUIRE(
        memcmp(&state_out, &state_transport, sizeof(state_out)) == 0,
        "double-application failure changed output state", 3003);
  require_zero_exchange(&exchange, "double-application exchange", 3003);
}

static void
test_stiff_charged_current_conservation(const ghl_m1_parameters *restrict m1_params) {
  m1_test_rng rng = { .state = UINT64_C(0x43435f5354494646) };
  ghl_metric_quantities metric;
  make_metric(&rng, 1.0, &metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_parameters nu_params;
  make_neutrino_parameters(&nu_params);
  const ghl_m1_neutrino_source_options branched = branched_options();
  const ghl_m1_neutrino_state input = { .N = 0.5, .E = 1.0, .F = { 0.0, 0.0, 0.0 } };
  for(int species = ghl_m1_neutrino_nue; species <= ghl_m1_neutrino_anue; ++species) {
    for(int route = 0; route < 4; ++route) {
      ghl_m1_neutrino_rates rates;
      make_rates(
            species, 1.0e16, route == 2 ? 1.0 : 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, &rates);
      ghl_m1_neutrino_state output;
      ghl_m1_neutrino_exchange exchange;
      ghl_m1_neutrino_diagnostics nd;
      ghl_m1_neutrino_diagnostics_initialize(&nd);
      ghl_error_codes_t error;
      if(route == 3) {
        ghl_m1_implicit_solve_diagnostics diagnostics;
        error = ghl_m1_solve_neutrino_implicit_homogeneous_update(
              m1_params, &nu_params, &metric, &prims, &rates, 1.0, 2.0, &input, &output,
              &exchange, &diagnostics, &nd);
      }
      else {
        ghl_m1_neutrino_source_diagnostics diagnostics;
        error = ghl_m1_solve_neutrino_source_update(
              route == 0 ? NULL : &branched, m1_params, &nu_params, &metric, &prims,
              &rates, &input, &input, 1.0, 2.0, &output, &exchange, &diagnostics, &nd);
        const ghl_m1_neutrino_source_path_t expected[]
              = { ghl_m1_neutrino_source_path_general_implicit,
                  ghl_m1_neutrino_source_path_thin_explicit,
                  ghl_m1_neutrino_source_path_thick_equilibrium };
        M1_TEST_REQUIRE(
              diagnostics.path == expected[route], "stiff charged-current route", route);
      }
      M1_TEST_REQUIRE_ERROR(error, ghl_success, "stiff charged-current update", route);
      M1_TEST_REQUIRE_CLOSE(
            output.N, 1.0, 1.0e-12, 1.0e-13, "stiff charged-current number endpoint",
            route);
      M1_TEST_REQUIRE_CLOSE(
            exchange.dL_rad_cc, rates.lepton_weight * (output.N - input.N), 1.0e-12,
            1.0e-13, "stiff charged-current conservation", route);
      M1_TEST_REQUIRE_CLOSE(
            2.0 * exchange.dYe_matter + exchange.dL_rad_cc, 0.0, 0.0, 1.0e-13,
            "stiff matter-lepton compensation", route);
    }
  }
}

static void test_number_floor_charged_current_accounting(
      const ghl_m1_parameters *restrict m1_params) {
  ghl_metric_quantities metric;
  m1_test_rng rng = { .state = UINT64_C(0x4d315f464c4f4f52) };
  make_metric(&rng, 1.0, &metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);

  ghl_m1_neutrino_parameters nu_params;
  make_neutrino_parameters(&nu_params);
  nu_params.N_floor = 0.9;

  ghl_m1_neutrino_rates rates;
  make_rates(ghl_m1_neutrino_nue, 1.0, 0.0, 0.0, 0.1, 1.0, 0.0, 0.0, &rates);
  ghl_m1_neutrino_rates thick_rates;
  make_rates(ghl_m1_neutrino_nue, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0, 0.0, &thick_rates);

  const ghl_m1_neutrino_state state_transport
        = { .N = 1.0, .E = 1.0, .F = { 0.0, 0.0, 0.0 } };
  const ghl_m1_neutrino_state state_input = state_transport;
  const double expected_number_endpoint
        = (state_transport.N + rates.eta_N) / (1.0 + rates.kappa_a_N);
  const double expected_dL_rad_cc
        = rates.lepton_weight
          * (rates.eta_N_cc - rates.kappa_a_N_cc * expected_number_endpoint);
  const double expected_repair = nu_params.N_floor - expected_number_endpoint;
  const ghl_m1_neutrino_source_options branched = branched_options();
  const ghl_m1_neutrino_source_options *const option_cases[3]
        = { NULL, &branched, &branched };
  const ghl_m1_neutrino_rates *const rate_cases[3] = { &rates, &rates, &thick_rates };
  const double expected_endpoints[3]
        = { expected_number_endpoint, expected_number_endpoint, 0.5 };
  const double expected_dL_rad_cc_cases[3]
        = { expected_dL_rad_cc, expected_dL_rad_cc, -0.5 };
  const double expected_repairs[3] = { expected_repair, expected_repair,
                                       nu_params.N_floor - expected_endpoints[2] };
  const ghl_m1_neutrino_source_path_t expected_paths[3]
        = { ghl_m1_neutrino_source_path_general_implicit,
            ghl_m1_neutrino_source_path_thin_explicit,
            ghl_m1_neutrino_source_path_thick_equilibrium };

  for(int case_index = 0; case_index < 3; ++case_index) {
    ghl_m1_neutrino_state state_out;
    ghl_m1_neutrino_exchange exchange;
    ghl_m1_neutrino_source_diagnostics diagnostics;
    ghl_m1_neutrino_diagnostics neutrino_diagnostics;
    ghl_m1_neutrino_diagnostics_initialize(&neutrino_diagnostics);
    neutrino_diagnostics.repair_lepton_weight = rate_cases[case_index]->lepton_weight;

    const ghl_error_codes_t error = ghl_m1_solve_neutrino_source_update(
          option_cases[case_index], m1_params, &nu_params, &metric, &prims,
          rate_cases[case_index], &state_input, &state_transport, 1.0, 1.0, &state_out,
          &exchange, &diagnostics, &neutrino_diagnostics);
    M1_TEST_REQUIRE_ERROR(
          error, ghl_success, "number-floor source update", 3050 + case_index);
    M1_TEST_REQUIRE(
          diagnostics.path == expected_paths[case_index], "number-floor source path",
          3050 + case_index);
    M1_TEST_REQUIRE_CLOSE(
          state_out.N, nu_params.N_floor, 1.0e-12, 1.0e-13, "number-floor endpoint",
          3050 + case_index);
    M1_TEST_REQUIRE_CLOSE(
          exchange.dL_rad_cc, expected_dL_rad_cc_cases[case_index], 1.0e-12, 1.0e-13,
          "charged-current exchange before repair", 3050 + case_index);
    M1_TEST_REQUIRE_CLOSE(
          exchange.dYe_matter, -expected_dL_rad_cc_cases[case_index], 1.0e-12, 1.0e-13,
          "matter lepton exchange", 3050 + case_index);
    M1_TEST_REQUIRE_CLOSE(
          neutrino_diagnostics.repair_dN, expected_repairs[case_index], 1.0e-12, 1.0e-13,
          "number-floor repair budget", 3050 + case_index);
    M1_TEST_REQUIRE_CLOSE(
          neutrino_diagnostics.repair_dL_e, expected_repairs[case_index], 1.0e-12,
          1.0e-13, "lepton repair budget", 3050 + case_index);
    M1_TEST_REQUIRE_CLOSE(
          exchange.dN_rad_total + exchange.dYe_matter, expected_repairs[case_index],
          1.0e-12, 1.0e-13, "radiation-matter lepton accounting", 3050 + case_index);
  }
}

static void test_lepton_policies(
      const ghl_m1_parameters *restrict m1_params,
      m1_test_rng *restrict rng) {
  ghl_metric_quantities metric;
  make_metric(rng, 1.0, &metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_parameters nu_params;
  make_neutrino_parameters(&nu_params);
  ghl_m1_neutrino_state state;
  make_state(rng, &metric, &state);
  ghl_m1_neutrino_rates rates;
  ghl_m1_neutrino_state output;
  ghl_m1_neutrino_exchange exchange;
  ghl_m1_neutrino_source_diagnostics diagnostics;
  ghl_m1_neutrino_diagnostics nd;

  for(int species = ghl_m1_neutrino_nue; species <= ghl_m1_neutrino_anue; ++species) {
    make_rates(
          (ghl_m1_neutrino_species_t)species, 0.12, 0.20, 0.10, 1.0, 2.0, 0.0, 0.0,
          &rates);
    ghl_m1_neutrino_diagnostics_initialize(&nd);
    ghl_m1_neutrino_source_options options = branched_options();
    options.thick_equilibrium_threshold = 0.0;
    options.scattering_threshold = 0.0;
    ghl_error_codes_t error = ghl_m1_solve_neutrino_source_update(
          &options, m1_params, &nu_params, &metric, &prims, &rates, &state, &state, 0.1,
          4.0, &output, &exchange, &diagnostics, &nd);
    M1_TEST_REQUIRE_ERROR(
          error, ghl_success, "lepton-policy source update", 3100 + species);
    require_exchange_contract(&state, &output, &exchange, &metric, 4.0, 3100 + species);
    M1_TEST_REQUIRE(
          (species == ghl_m1_neutrino_nue && rates.lepton_weight == 1.0)
                || (species == ghl_m1_neutrino_anue && rates.lepton_weight == -1.0),
          "wrong electron-flavor lepton weight", 3100 + species);

    options.ye_policy = ghl_m1_neutrino_ye_from_signed_total_number;
    ghl_m1_neutrino_diagnostics_initialize(&nd);
    ghl_m1_neutrino_exchange signed_exchange;
    error = ghl_m1_solve_neutrino_source_update(
          &options, m1_params, &nu_params, &metric, &prims, &rates, &state, &state, 0.1,
          4.0, &output, &signed_exchange, &diagnostics, &nd);
    M1_TEST_REQUIRE_ERROR(
          error, ghl_success, "signed-total lepton policy", 3110 + species);
    M1_TEST_REQUIRE_CLOSE(
          signed_exchange.dYe_matter, exchange.dYe_matter, 2.0e-9, 2.0e-12,
          "charged-current versus signed-total Ye", 3110 + species);
  }

  make_rates(ghl_m1_neutrino_nux, 0.12, 0.20, 0.10, 1.0, 2.0, 0.0, 0.0, &rates);
  ghl_m1_neutrino_diagnostics_initialize(&nd);
  ghl_m1_neutrino_source_options options = branched_options();
  options.ye_policy = ghl_m1_neutrino_ye_from_signed_total_number;
  options.thick_equilibrium_threshold = 0.0;
  options.scattering_threshold = 0.0;
  const ghl_error_codes_t error = ghl_m1_solve_neutrino_source_update(
        &options, m1_params, &nu_params, &metric, &prims, &rates, &state, &state, 0.1,
        4.0, &output, &exchange, &diagnostics, &nd);
  M1_TEST_REQUIRE_ERROR(error, ghl_success, "heavy-flavor lepton policy", 3120);
  M1_TEST_REQUIRE_CLOSE(
        exchange.dL_rad_cc, 0.0, 0.0, 0.0, "heavy-flavor charged-current exchange",
        3120);
  M1_TEST_REQUIRE_CLOSE(
        exchange.dYe_matter, 0.0, 0.0, 0.0, "heavy-flavor electron-fraction exchange",
        3120);
}

static void test_retry_and_terminal_no_update(
      const ghl_m1_parameters *restrict initialized_params,
      m1_test_rng *restrict rng) {
  ghl_metric_quantities metric;
  make_metric(rng, 1.0, &metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_parameters nu_params;
  make_neutrino_parameters(&nu_params);
  ghl_m1_neutrino_rates rates;
  make_rates(ghl_m1_neutrino_nue, 40.0, 80.0, 40.0, 1.0, 2.0, 0.0, 0.0, &rates);
  ghl_m1_neutrino_state state;
  make_state(rng, &metric, &state);
  ghl_m1_neutrino_state output;
  ghl_m1_neutrino_exchange exchange;
  ghl_m1_neutrino_source_diagnostics diagnostics;
  ghl_m1_neutrino_diagnostics nd;

  // Limit Newton iterations to exercise the bounded implicit solve
  // while retaining a valid successful endpoint. The terminal case below
  // covers the exhausted retry schedule.
  ghl_m1_parameters retry_params = *initialized_params;
  retry_params.newton_max_iterations = 2;
  retry_params.newton_tolerance = 1.0e-12;
  retry_params.newton_absolute_tolerance = 1.0e-14;
  ghl_m1_neutrino_diagnostics_initialize(&nd);
  ghl_error_codes_t error = ghl_m1_solve_neutrino_source_update(
        NULL, &retry_params, &nu_params, &metric, &prims, &rates, &state, &state, 0.5,
        3.0, &output, &exchange, &diagnostics, &nd);
  M1_TEST_REQUIRE_ERROR(error, ghl_success, "retrying implicit source update", 3200);
  M1_TEST_REQUIRE(
        diagnostics.implicit.fallback_substeps >= 1
              && diagnostics.implicit.newton_iterations > 0
              && isfinite(diagnostics.implicit.residual_scaled_norm),
        "bounded implicit solve diagnostics are invalid", 3200);
  require_state_finite_and_admissible(
        initialized_params, &nu_params, &metric, &output, 3200);

  // Make convergence effectively impossible while retaining a valid M1
  // configuration. Every schedule must then return the expected terminal
  // no-update status and preserve the transport state with zero exchange.
  ghl_m1_parameters terminal_params = *initialized_params;
  terminal_params.newton_max_iterations = 1;
  terminal_params.newton_tolerance = DBL_MIN;
  terminal_params.newton_absolute_tolerance = DBL_MIN;
  ghl_m1_neutrino_diagnostics_initialize(&nd);
  output = (ghl_m1_neutrino_state){ .N = -1.0, .E = -2.0, .F = { -3.0, -4.0, -5.0 } };
  exchange.dE_rad = -3.0;
  error = ghl_m1_solve_neutrino_source_update(
        NULL, &terminal_params, &nu_params, &metric, &prims, &rates, &state, &state, 0.5,
        3.0, &output, &exchange, &diagnostics, &nd);
  M1_TEST_REQUIRE_ERROR(
        error, ghl_error_m1_implicit_terminal_fallback,
        "terminal implicit source update", 3201);
  M1_TEST_REQUIRE(
        diagnostics.path == ghl_m1_neutrino_source_path_terminal_no_update
              && diagnostics.terminal_no_update,
        "terminal source path was not reported", 3201);
  M1_TEST_REQUIRE(
        memcmp(&output, &state, sizeof(output)) == 0,
        "terminal fallback changed the transport state", 3201);
  require_zero_exchange(&exchange, "terminal fallback exchange", 3201);
  M1_TEST_REQUIRE(
        nd.source_terminal_fallbacks > 0, "terminal fallback was not counted", 3201);

  terminal_params.host_owns_source_retries = true;
  ghl_m1_neutrino_diagnostics_initialize(&nd);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              NULL, &terminal_params, &nu_params, &metric, &prims, &rates, &state,
              &state, 0.5, 3.0, &output, &exchange, &diagnostics, &nd),
        ghl_error_m1_implicit_terminal_fallback, "host retry after failed Newton step",
        3203);
  M1_TEST_REQUIRE(
        diagnostics.implicit.fallback_substeps == 1
              && !(diagnostics.implicit.solution_path_flags
                   & ghl_m1_solution_path_substepping)
              && (diagnostics.implicit.solution_path_flags
                  & ghl_m1_solution_path_terminal_failure)
              && !memcmp(&output, &state, sizeof state),
        "host retry must return the transport state after one attempt", 3203);
  require_zero_exchange(&exchange, "host retry exchange", 3203);
  terminal_params.host_owns_source_retries = false;

  // The paired operation must propagate an independent-stage terminal
  // failure atomically across both species, before its pair stage runs.
  ghl_m1_neutrino_parameters pair_params[2] = { nu_params, nu_params };
  ghl_m1_neutrino_rates pair_rates[2] = { rates, rates };
  pair_rates[1].species = ghl_m1_neutrino_anue;
  pair_rates[1].lepton_weight = -1.0;
  const ghl_m1_neutrino_state pair_input[2] = { state, state };
  ghl_m1_neutrino_state pair_output[2];
  ghl_m1_neutrino_exchange pair_exchange[2];
  ghl_m1_neutrino_source_diagnostics pair_diagnostics[2];
  ghl_m1_neutrino_diagnostics pair_nd[2] = { { 0 }, { 0 } };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              &terminal_params, pair_params, &metric, &prims, pair_rates, pair_input,
              pair_input, 0.5, 3.0, pair_output, pair_exchange, pair_diagnostics,
              pair_nd),
        ghl_error_m1_implicit_terminal_fallback,
        "pair independent-stage terminal fallback", 3202);
  for(int species = 0; species < 2; ++species) {
    M1_TEST_REQUIRE(
          memcmp(&pair_output[species], &pair_input[species], sizeof(state)) == 0
                && pair_diagnostics[species].terminal_no_update
                && pair_diagnostics[species].path
                         == ghl_m1_neutrino_source_path_terminal_no_update
                && pair_nd[species].source_terminal_fallbacks == 1,
          "pair independent-stage terminal failure was not atomic", 3202);
    require_zero_exchange(&pair_exchange[species], "pair terminal exchange", 3202);
  }
}

static void
test_implicit_predictor_recovery(const ghl_m1_parameters *restrict initialized_params) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_parameters nu_params;
  make_neutrino_parameters(&nu_params);

  // With zero flux, E=4 and J_eq=2, the explicit predictor is E*=0 while
  // the implicit endpoint is 8/3. This is a supported homogeneous-solver
  // input and selects the predictor reset before Newton starts.
  ghl_m1_neutrino_rates reset_rates;
  make_rates(ghl_m1_neutrino_nue, 0.0, 2.0, 0.0, 1.0, 2.0, 0.0, 0.0, &reset_rates);
  const ghl_m1_neutrino_state reset_input
        = { .N = 1.0, .E = 4.0, .F = { 0.0, 0.0, 0.0 } };
  ghl_m1_neutrino_state reset_output
        = { .N = -1.0, .E = -2.0, .F = { -3.0, -4.0, -5.0 } };
  ghl_m1_neutrino_exchange reset_exchange = { .dE_rad = -6.0 };
  ghl_m1_implicit_solve_diagnostics reset_solve_diagnostics;
  ghl_m1_neutrino_diagnostics reset_neutrino_diagnostics;
  ghl_m1_initialize_implicit_solve_diagnostics(&reset_solve_diagnostics);
  ghl_m1_neutrino_diagnostics_initialize(&reset_neutrino_diagnostics);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_implicit_homogeneous_update(
              initialized_params, &nu_params, &metric, &prims, &reset_rates, 1.0, 1.0,
              &reset_input, &reset_output, &reset_exchange, &reset_solve_diagnostics,
              &reset_neutrino_diagnostics),
        ghl_success, "implicit predictor reset recovery", 3302);
  M1_TEST_REQUIRE_CLOSE(
        reset_output.E, 8.0 / 3.0, 2.0e-9, 2.0e-12,
        "implicit predictor reset endpoint energy", 3302);
  M1_TEST_REQUIRE_CLOSE(
        reset_output.N, reset_input.N, 0.0, 0.0,
        "implicit predictor reset endpoint number", 3302);
  M1_TEST_REQUIRE(
        reset_output.F[0] == 0.0 && reset_output.F[1] == 0.0 && reset_output.F[2] == 0.0
              && reset_solve_diagnostics.newton_iterations > 0
              && reset_neutrino_diagnostics.source_converged == 1,
        "implicit predictor reset did not publish a converged endpoint", 3302);

  /*
   * This finite SPD metric is rejected by the public current-state/closure
   * validation before Newton is entered: lapse-squared and densitization
   * overflow during validation. The solver must report
   * the hard failure without modifying its output state or exchange.
   */
  const double spatial_scale = ldexp(1.0, 500);
  ghl_metric_quantities overflow_metric = { 0 };
  overflow_metric.lapse = ldexp(1.0, 600);
  overflow_metric.lapseinv = ldexp(1.0, -600);
  overflow_metric.lapseinv2 = ldexp(1.0, -1200);
  overflow_metric.detgamma = ldexp(1.0, 1000);
  overflow_metric.sqrt_detgamma = spatial_scale;
  overflow_metric.gammaDD[0][0] = spatial_scale;
  overflow_metric.gammaDD[1][1] = spatial_scale;
  overflow_metric.gammaDD[2][2] = 1.0;
  overflow_metric.gammaUU[0][0] = ldexp(1.0, -500);
  overflow_metric.gammaUU[1][1] = ldexp(1.0, -500);
  overflow_metric.gammaUU[2][2] = 1.0;
  const ghl_m1_neutrino_state overflow_input
        = { .N = 1.0, .E = 1.0, .F = { 0.0, 0.0, 0.0 } };
  ghl_m1_neutrino_rates transparent_rates;
  make_rates(ghl_m1_neutrino_nue, 0.0, 0.0, 0.0, 1.0, 2.0, 0.0, 0.0, &transparent_rates);
  ghl_m1_neutrino_state overflow_output
        = { .N = -7.0, .E = -8.0, .F = { -9.0, -10.0, -11.0 } };
  ghl_m1_neutrino_exchange overflow_exchange = { .dE_rad = -12.0 };
  ghl_m1_implicit_solve_diagnostics overflow_solve_diagnostics;
  ghl_m1_neutrino_diagnostics overflow_neutrino_diagnostics;
  ghl_m1_initialize_implicit_solve_diagnostics(&overflow_solve_diagnostics);
  ghl_m1_neutrino_diagnostics_initialize(&overflow_neutrino_diagnostics);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_implicit_homogeneous_update(
              initialized_params, &nu_params, &overflow_metric, &prims,
              &transparent_rates, 1.0, 1.0, &overflow_input, &overflow_output,
              &overflow_exchange, &overflow_solve_diagnostics,
              &overflow_neutrino_diagnostics),
        ghl_error_m1_invalid_state, "implicit predictor error reset", 3303);
  M1_TEST_REQUIRE(
        memcmp(&overflow_output, &overflow_input, sizeof(overflow_output)) == 0
              && memcmp(
                       &overflow_exchange, &(ghl_m1_neutrino_exchange){ 0 },
                       sizeof(overflow_exchange))
                       == 0
              && overflow_neutrino_diagnostics.source_failures == 1,
        "implicit predictor error was not transactional", 3303);
}

int main(void) {
  check_source_arithmetic();
  ghl_m1_parameters m1_params;
  ghl_error_codes_t error = ghl_m1_initialize_with_newton_tolerances(
        1.0e-10, 1.0e-10, 1.0e-6, 1.0e-8, 1.0e-10, 40, 1.0e-10, 1.0e-12, &m1_params);
  if(error != ghl_success) {
    ghl_error("ghl_m1_initialize_with_newton_tolerances returned %d\n", (int)error);
  }

  // The original interpolation can return an accepted exhausted root
  // or an Eulerian pressure fallback. Exercise both source policies.
  ghl_m1_parameters legacy = m1_params;
  legacy.comoving_minerbo = false;
  check_source_limits(&legacy);
  check_pair_limits(&m1_params);
  m1_test_rng rng = { .state = UINT64_C(0x4d315f534f555243) };
  test_source_regimes(&m1_params, &rng);
  test_source_base_and_lapse_scaling(&m1_params, &rng);
  test_scaled_ratio_underflow_consumers();
  test_combined_flux_damping(&m1_params);
  test_thermalized_number_projection(&m1_params);
  test_stiff_branch_arithmetic_boundaries(&legacy);
  test_reachable_scaled_ratio_failure(&m1_params);
  test_branched_general_thermalized_number_projection(&m1_params);
  check_source_api(&legacy, rng);
  check_pair_conservation(&legacy, &rng);
  test_repairs_and_transactional_failures(&m1_params, &rng);
  test_stiff_charged_current_conservation(&m1_params);
  test_number_floor_charged_current_accounting(&m1_params);
  test_lepton_policies(&m1_params, &rng);
  test_retry_and_terminal_no_update(&m1_params, &rng);
  test_implicit_predictor_recovery(&legacy);
  test_direct_neutrino_validation_boundaries(&m1_params, &rng);
  check_implicit_solver(&m1_params, &rng);
  check_pair_solver(&legacy, &rng);

#if defined(__linux__)
  check_source_faults(&m1_params);
#endif

  ghl_info("M1 neutrino source-update randomized/property tests passed\n");
  return 0;
}
