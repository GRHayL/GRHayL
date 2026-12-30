#include "../../GRHayL/Radiation/ghl_m1_utils.h"
#include "m1_source_checks.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <string.h>

static void
test_pair_roundtrip_energy_floor(const ghl_m1_parameters *restrict m1_params) {
  ghl_m1_parameters parameters = *m1_params;
  parameters.E_floor = 1000.0;
  ghl_metric_quantities metric;
  ghl_initialize_metric(1.0, 0.0, 0.0, 0.0, 0.1, 0.0, 0.0, 3.0, 0.0, 1.0, &metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_parameters nu_params[2];
  ghl_m1_neutrino_rates rates[2];
  const ghl_m1_neutrino_state input[2]
        = { { .N = 1.0, .E = 1000.0 }, { .N = 1.0, .E = 1000.0 } };
  for(int species = 0; species < 2; ++species) {
    make_neutrino_parameters(&nu_params[species]);
    make_rates(
          species == 0 ? ghl_m1_neutrino_nue : ghl_m1_neutrino_anue, 0.0, 0.0, 0.0, 1.0,
          2.0, 0.02, 0.03, &rates[species]);
  }
  // The pair stage divides its densitized result by sqrt(gamma). This
  // finite round trip lands one ulp below the configured floor.
  volatile double densitized_energy = input[0].E * metric.sqrt_detgamma;
  const double roundtrip_energy = densitized_energy / metric.sqrt_detgamma;
  M1_TEST_REQUIRE(
        roundtrip_energy < parameters.E_floor,
        "pair round-trip fixture did not cross energy floor", 4612);
  ghl_m1_neutrino_state output[2];
  ghl_m1_neutrino_exchange exchange[2];
  ghl_m1_neutrino_source_diagnostics diagnostics[2];
  ghl_m1_neutrino_diagnostics nd[2] = { { 0 }, { 0 } };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              &parameters, nu_params, &metric, &prims, rates, input, input, 0.0, 1.0,
              output, exchange, diagnostics, nd),
        ghl_success, "pair round-trip floor repair", 4612);
  for(int species = 0; species < 2; ++species) {
    M1_TEST_REQUIRE(
          memcmp(&output[species], &input[species], sizeof(output[species])) == 0
                && nd[species].EF_repairs == 1,
          "pair round-trip repair lost state or accounting", 4612);
    M1_TEST_REQUIRE_CLOSE(
          nd[species].repair_dE, parameters.E_floor - roundtrip_energy, 0.0, 0.0,
          "pair round-trip energy repair budget", 4612);
    require_zero_exchange(&exchange[species], "pair round-trip exchange", 4612);
  }
}

static void
test_late_closure_fallback_transaction(const ghl_m1_parameters *restrict m1_params) {
  ghl_m1_parameters parameters = *m1_params;
  parameters.closure_root_max_iterations = 8;
  parameters.closure_root_residual_tolerance = 1.0;
  ghl_metric_quantities metric;
  ghl_initialize_metric(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.5, 0.0, 2.0, &metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_parameters nu_params;
  make_neutrino_parameters(&nu_params);
  ghl_m1_neutrino_rates rates;
  make_rates(ghl_m1_neutrino_nue, 0.01, 1.0, 0.0, 1.0, 2.0, 0.0, 0.0, &rates);
  const ghl_m1_neutrino_state input = { .N = 1.0, .E = 1.0, .F = { -0.8, 0.0, 0.0 } };
  const ghl_m1_rad_state rad = ghl_m1_neutrino_project_rad_state(&input);
  ghl_m1_closure closure;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_closure_with_primitives(
              &parameters, &metric, &prims, &rad, &closure),
        ghl_success, "late fallback input closure", 4611);
  M1_TEST_REQUIRE(
        closure.solve_status == ghl_m1_closure_solve_converged,
        "late fallback fixture failed its input precheck", 4611);
  ghl_m1_neutrino_source_options options = branched_options();
  ghl_m1_neutrino_state output;
  ghl_m1_neutrino_exchange exchange;
  ghl_m1_neutrino_source_diagnostics diagnostics;
  ghl_m1_neutrino_diagnostics nd = { 0 };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              &options, &parameters, &nu_params, &metric, &prims, &rates, &input, &input,
              1.0, 1.0, &output, &exchange, &diagnostics, &nd),
        ghl_success, "permitted late closure fallback", 4611);
  M1_TEST_REQUIRE(
        diagnostics.closure_fallback_used, "endpoint did not exercise closure fallback",
        4611);
  options.allow_closure_fallback = false;
  nd = (ghl_m1_neutrino_diagnostics){ 0 };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              &options, &parameters, &nu_params, &metric, &prims, &rates, &input, &input,
              1.0, 1.0, &output, &exchange, &diagnostics, &nd),
        ghl_error_m1_implicit_solve_failure, "forbidden late closure fallback", 4611);
  M1_TEST_REQUIRE(
        memcmp(&output, &input, sizeof(input)) == 0 && diagnostics.closure_fallback_used
              && nd.source_failures == 1 && nd.source_converged == 0,
        "late fallback rejection was not transactional", 4611);
  require_zero_exchange(&exchange, "late fallback exchange", 4611);
}

static void test_pair_projected_backtracking(
      const ghl_m1_parameters *restrict m1_params,
      const double velocity,
      const double equilibrium_number,
      const double pair_energy_emission,
      const unsigned expected_flags) {
  // Check the solver diagnostics and the mixed tolerance for a stiff pair
  // reaction in a moving fluid with a raised energy floor.
  ghl_m1_parameters parameters = *m1_params;
  parameters.E_floor = 0.3;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_set_newton_tolerances(0.01, 0.001, &parameters), ghl_success,
        "pair projection tolerances", 4610);
  ghl_metric_quantities metric;
  ghl_initialize_metric(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 2.0, 0.0, 0.5, &metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  prims.vU[0] = velocity;
  ghl_m1_neutrino_parameters nu_params[2];
  ghl_m1_neutrino_rates rates[2];
  const ghl_m1_neutrino_state input[2]
        = { { .N = 1.0, .E = 1.0, .F = { 0.0, 0.0, 0.0 } },
            { .N = 1.0, .E = 1.0, .F = { 0.0, 0.0, 0.0 } } };
  for(int species = 0; species < 2; ++species) {
    make_neutrino_parameters(&nu_params[species]);
    make_rates(
          species == 0 ? ghl_m1_neutrino_nue : ghl_m1_neutrino_anue, 0.0, 0.0, 0.0,
          equilibrium_number, 2.0, 0.0, 0.0, &rates[species]);
    rates[species].eta_N_pair[ghl_m1_neutrino_pair_process_plasmon]
          = 2.0 * pair_energy_emission;
    rates[species].eta_E_pair[ghl_m1_neutrino_pair_process_plasmon]
          = pair_energy_emission;
  }
  ghl_m1_neutrino_state output[2];
  ghl_m1_neutrino_exchange exchange[2];
  ghl_m1_neutrino_source_diagnostics diagnostics[2];
  ghl_m1_neutrino_diagnostics nd[2] = { { 0 }, { 0 } };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              &parameters, nu_params, &metric, &prims, rates, input, input, 3.0, 1.0,
              output, exchange, diagnostics, nd),
        ghl_success, "projected pair reaction", 4610);
  for(int species = 0; species < 2; ++species) {
    M1_TEST_REQUIRE(
          (diagnostics[species].implicit.solution_path_flags & expected_flags)
                      == expected_flags
                && diagnostics[species].implicit.line_search_backtracks > 0
                && diagnostics[species].implicit.residual_scaled_norm <= 1.0,
          "pair projection/backtracking diagnostics lost", 4610);
    M1_TEST_REQUIRE(
          output[species].E >= parameters.E_floor,
          "projected pair endpoint violates energy floor", 4610);
    M1_TEST_REQUIRE_CLOSE(
          exchange[species].dTau_matter, -(output[species].E - input[species].E), 0.0,
          0.0, "projected pair energy exchange", 4610);
    M1_TEST_REQUIRE_CLOSE(
          exchange[species].dS_matter[0], -(output[species].F[0] - input[species].F[0]),
          0.0, 0.0, "projected pair momentum exchange", 4610);
    M1_TEST_REQUIRE_CLOSE(
          exchange[species].dYe_matter, 0.0, 0.0, 0.0, "projected pair lepton exchange",
          4610);
  }
  M1_TEST_REQUIRE_CLOSE(
        output[0].N - output[1].N, 0.0, 0.0, 0.0, "projected pair number difference",
        4610);
}

static void
test_pair_moving_closure_diagnostics(const ghl_m1_parameters *restrict m1_params) {
  m1_test_rng rng = { .state = UINT64_C(0x4d315f534f555243) };
  ghl_metric_quantities metric;
  make_metric(&rng, 1.0, &metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  prims.vU[0] = 0.4;
  ghl_m1_neutrino_parameters nu_params[2];
  ghl_m1_neutrino_rates rates[2];
  const ghl_m1_neutrino_state input[2]
        = { { .N = 1.0, .E = 1.0 }, { .N = 1.0, .E = 1.0 } };
  ghl_m1_neutrino_state output[2];
  ghl_m1_neutrino_exchange exchange[2];
  ghl_m1_neutrino_source_diagnostics diagnostics[2];
  ghl_m1_neutrino_diagnostics nd[2];
  for(int species = 0; species < 2; ++species) {
    make_neutrino_parameters(&nu_params[species]);
    make_rates(
          species == 0 ? ghl_m1_neutrino_nue : ghl_m1_neutrino_anue, 0.0, 0.0, 0.0, 1.0,
          2.0, 0.02, 0.03, &rates[species]);
    ghl_m1_neutrino_diagnostics_initialize(&nd[species]);
  }
  // The zero-flux moving-fluid closure uses the documented admissibility
  // fallback. The pair solve must preserve this diagnostic while returning
  // a conserving, admissible endpoint for both species.
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, nu_params, &metric, &prims, rates, input, input, 0.5, 1.0,
              output, exchange, diagnostics, nd),
        ghl_success, "moving pair source", 4607);
  for(int species = 0; species < 2; ++species) {
    require_state_finite_and_admissible(
          m1_params, &nu_params[species], &metric, &output[species], 4607);
    M1_TEST_REQUIRE(
          diagnostics[species].closure_fallback_used
                && (diagnostics[species].implicit.solution_path_flags
                    & ghl_m1_solution_path_closure_fallback)
                         != 0
                && diagnostics[species].implicit.residual_scaled_norm <= 1.0,
          "moving pair lost converged fallback diagnostics", 4607);
    M1_TEST_REQUIRE_CLOSE(
          exchange[species].dL_rad_cc, 0.0, 0.0, 0.0,
          "pair-only charged-current exchange", 4607);
    M1_TEST_REQUIRE_CLOSE(
          exchange[species].dYe_matter, 0.0, 0.0, 0.0,
          "pair-only matter lepton exchange", 4607);
    M1_TEST_REQUIRE_CLOSE(
          exchange[species].dTau_matter,
          -metric.sqrt_detgamma * (output[species].E - input[species].E), 0.0, 0.0,
          "moving pair energy exchange", 4607);
    for(int direction = 0; direction < 3; ++direction) {
      M1_TEST_REQUIRE_CLOSE(
            exchange[species].dS_matter[direction],
            -metric.sqrt_detgamma
                  * (output[species].F[direction] - input[species].F[direction]),
            0.0, 0.0, "moving pair momentum exchange", 4607);
    }
  }
  M1_TEST_REQUIRE_CLOSE(
        output[0].N - output[1].N, input[0].N - input[1].N, 0.0, 0.0,
        "moving pair lepton-number conservation", 4607);
}

static void
test_number_endpoint_and_policy_overflow(const ghl_m1_parameters *restrict m1_params) {
  ghl_metric_quantities metric;
  ghl_initialize_metric(
        1.0, 0.0, 0.0, 0.0, 1.0 / 16.0, 0.0, 0.0, 1.0 / 16.0, 0.0, 1.0 / 16.0, &metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_parameters nu_params;
  make_neutrino_parameters(&nu_params);
  ghl_m1_neutrino_rates rates;
  make_rates(
        ghl_m1_neutrino_nue, 1.0 / 8.0, 0.0, 0.0, DBL_MAX, 1.0 / DBL_MAX, 0.0, 0.0,
        &rates);
  const ghl_m1_neutrino_state input = { .N = 1.0, .E = 1.0, .F = { 0.24, 0.0, 0.0 } };
  ghl_m1_neutrino_current current;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_derive_current(
              m1_params, &nu_params, &metric, &prims, &input, &current),
        ghl_success, "finite input number current", 4608);
  double number;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_update_neutrino_number_backward_euler(
              &nu_params, &rates, 4.0, current.Gamma_N, input.N, &number),
        ghl_success, "finite endpoint number", 4608);
  // The physical speed is subluminal, but coordinate speed exceeds one.
  // N remains finite while its coordinate flux is no longer representable.
  M1_TEST_REQUIRE(
        isfinite(number) && current.number_transport_velocity[0] > DBL_MAX / number,
        "number endpoint did not isolate flux overflow", 4608);
  ghl_m1_neutrino_state output;
  ghl_m1_neutrino_exchange exchange;
  ghl_m1_implicit_solve_diagnostics solve_diagnostics;
  ghl_m1_initialize_implicit_solve_diagnostics(&solve_diagnostics);
  ghl_m1_neutrino_diagnostics nd;
  ghl_m1_neutrino_diagnostics_initialize(&nd);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_implicit_homogeneous_update(
              m1_params, &nu_params, &metric, &prims, &rates, 4.0, 1.0, &input, &output,
              &exchange, &solve_diagnostics, &nd),
        ghl_error_m1_invalid_state, "endpoint number-current overflow", 4608);
  M1_TEST_REQUIRE(
        memcmp(&output, &input, sizeof(input)) == 0 && nd.source_failures == 1
              && nd.source_converged == 0,
        "number-current failure changed state or counters", 4608);
  require_zero_exchange(&exchange, "number-current failure exchange", 4608);

  m1_setup_flat_metric(&metric);
  const ghl_m1_neutrino_state equilibrium = { .N = 100.0, .E = 1.0 };
  make_rates(ghl_m1_neutrino_nue, 0.0, 2.0, 0.0, 1.0, 1.0, 0.0, 0.0, &rates);
  const double baryon_number = 4.0 * nextafter(0.0, 1.0);
  ghl_m1_neutrino_source_options options
        = { .policy = ghl_m1_neutrino_source_branched_compatibility,
            .thick_equilibrium_threshold = DBL_MAX,
            .scattering_threshold = DBL_MAX,
            .thermalized_number_threshold = 0.0,
            .ye_policy = ghl_m1_neutrino_ye_from_charged_current };
  ghl_m1_neutrino_source_diagnostics diagnostics;
  ghl_m1_neutrino_diagnostics_initialize(&nd);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              &options, m1_params, &nu_params, &metric, &prims, &rates, &equilibrium,
              &equilibrium, 1.0, baryon_number, &output, &exchange, &diagnostics, &nd),
        ghl_success, "charged-current normalization witness", 4609);
  // Thermalized projection changes N even with zero charged-current rates.
  // A finite CC recommendation does not establish that the separately
  // selected total-number recommendation will be representable.
  M1_TEST_REQUIRE(
        isfinite(exchange.dYe_matter)
              && fabs(exchange.dN_rad_total) > DBL_MAX * baryon_number,
        "lepton policy fixture did not isolate total-number overflow", 4609);
  options.ye_policy = ghl_m1_neutrino_ye_from_signed_total_number;
  ghl_m1_neutrino_diagnostics_initialize(&nd);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              &options, m1_params, &nu_params, &metric, &prims, &rates, &equilibrium,
              &equilibrium, 1.0, baryon_number, &output, &exchange, &diagnostics, &nd),
        ghl_error_m1_invalid_state, "implicit signed-total overflow", 4609);
  M1_TEST_REQUIRE(
        memcmp(&output, &equilibrium, sizeof(output)) == 0 && nd.source_failures == 1
              && diagnostics.path == ghl_m1_neutrino_source_path_hard_failure,
        "implicit lepton-policy failure publication", 4609);
  require_zero_exchange(&exchange, "implicit lepton-policy failure exchange", 4609);
}

static void
test_projected_charged_current_overflow(const ghl_m1_parameters *restrict m1_params) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_parameters nu_params;
  make_neutrino_parameters(&nu_params);
  ghl_m1_neutrino_rates rates;
  make_rates(ghl_m1_neutrino_nue, DBL_MAX, 0.0, 0.0, DBL_MIN, 1.0, 0.0, 0.0, &rates);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_validate_neutrino_rates(&rates, NULL), ghl_success,
        "projected charged-current input rates", 4613);

  // E/F remain unchanged, while the selected thermalized number N=J=2
  // makes kappa_a_N_cc*N overflow. The incomplete CC packet must never
  // escape the implicit solve.
  const ghl_m1_neutrino_state input = { .N = 1.0, .E = 2.0 };
  ghl_m1_neutrino_state output = { .N = -1.0, .E = -2.0 };
  ghl_m1_neutrino_exchange exchange = { .dN_rad_total = -3.0 };
  ghl_m1_implicit_solve_diagnostics solve_diagnostics;
  ghl_m1_initialize_implicit_solve_diagnostics(&solve_diagnostics);
  ghl_m1_neutrino_diagnostics nd;
  ghl_m1_neutrino_diagnostics_initialize(&nd);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_implicit_homogeneous_update_with_number_policy(
              m1_params, &nu_params, &metric, &prims, &rates, 1.0, 1.0, 0.0, &input,
              &output, &exchange, &solve_diagnostics, &nd),
        ghl_error_m1_invalid_state, "projected charged-current overflow", 4613);
  M1_TEST_REQUIRE(
        memcmp(&output, &input, sizeof(output)) == 0 && nd.source_failures == 1
              && nd.source_converged == 0,
        "projected charged-current failure changed state or counters", 4613);
  require_zero_exchange(&exchange, "projected charged-current overflow exchange", 4613);

  // The solver with a number policy checks the fixed metric at its
  // entry point. Test each invalid lapse and volume separately.
  const double invalid_solver_metric_values[] = { NAN, 0.0, -1.0, INFINITY };
  for(size_t variant = 0; variant < sizeof(invalid_solver_metric_values)
                                          / sizeof(invalid_solver_metric_values[0]);
      ++variant) {
    ghl_metric_quantities bad_solver_metric;
    ghl_initialize_metric(
          1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 1.0, &bad_solver_metric);
    bad_solver_metric.lapse = invalid_solver_metric_values[variant];
    ghl_m1_neutrino_diagnostics_initialize(&nd);
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_solve_neutrino_implicit_homogeneous_update_with_number_policy(
                m1_params, &nu_params, &bad_solver_metric, &prims, &rates, 1.0, 1.0, 0.0,
                &input, &output, &exchange, &solve_diagnostics, &nd),
          ghl_error_m1_invalid_metric, "invalid number-policy lapse", 4613);
    M1_TEST_REQUIRE(
          memcmp(&output, &input, sizeof(output)) == 0 && nd.source_failures == 1,
          "number-policy lapse failure was not transactional", 4613);
    ghl_initialize_metric(
          1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 1.0, &bad_solver_metric);
    bad_solver_metric.sqrt_detgamma = invalid_solver_metric_values[variant];
    ghl_m1_neutrino_diagnostics_initialize(&nd);
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_solve_neutrino_implicit_homogeneous_update_with_number_policy(
                m1_params, &nu_params, &bad_solver_metric, &prims, &rates, 1.0, 1.0, 0.0,
                &input, &output, &exchange, &solve_diagnostics, &nd),
          ghl_error_m1_invalid_metric, "invalid number-policy volume", 4613);
    M1_TEST_REQUIRE(
          memcmp(&output, &input, sizeof(output)) == 0 && nd.source_failures == 1,
          "number-policy volume failure was not transactional", 4613);
  }
}

static void
test_overflow_safe_number_source_terms(const ghl_m1_parameters *restrict m1_params) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  prims.vU[0] = 0.9;
  prims.u0 = 1.0 / sqrt(1.0 - prims.vU[0] * prims.vU[0]);
  ghl_m1_neutrino_parameters nu_params;
  make_neutrino_parameters(&nu_params);
  ghl_m1_neutrino_state state = { .N = 1.0, .E = 1.0, .F = { 0.99, 0.0, 0.0 } };
  ghl_m1_neutrino_current current;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_derive_current(
              m1_params, &nu_params, &metric, &prims, &state, &current),
        ghl_success, "overflow-safe number source current", 4614);
  state.N = current.Gamma_N;

  ghl_m1_neutrino_rates rates;
  make_rates(ghl_m1_neutrino_nue, 1.0e308, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, &rates);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_validate_neutrino_rates(&rates, NULL), ghl_success,
        "overflow-safe number source rates", 4614);

  ghl_m1_sources sources = { 0 };
  double number_source = NAN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_interaction_sources(
              m1_params, &nu_params, &metric, &prims, &state, &rates, &sources,
              &number_source),
        ghl_success, "overflow-safe interaction number source", 4614);
  M1_TEST_REQUIRE_CLOSE(
        number_source, 0.0, 0.0, 0.0, "cancelled interaction number source", 4614);

  // The projected charged-current source evaluates the same kappa*N/Gamma
  // form. endpoint=Gamma=2 makes the exact source zero although the raw
  // kappa*endpoint intermediate overflows.
  double dL_rad_cc = -17.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_charged_current_lepton_delta(
              &rates, 1.0, 0.0, true, 2.0, 2.0, &dL_rad_cc),
        ghl_success, "overflow-safe projected charged-current source", 4615);
  M1_TEST_REQUIRE_CLOSE(
        dL_rad_cc, 0.0, 0.0, 0.0, "cancelled projected charged-current source", 4615);

  // Keep the legacy underflow-to-zero result for physically valid tiny rates:
  // both the source absorption product and the BE timestep products round to
  // zero in binary64, and the old direct expressions accepted those results.
  const double true_min = nextafter(0.0, 1.0);
  nu_params.N_floor = 0.0;
  state.N = true_min;
  make_rates(ghl_m1_neutrino_nue, true_min, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, &rates);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_validate_neutrino_rates(&rates, NULL), ghl_success,
        "tiny valid number source rates", 4616);
  number_source = NAN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_interaction_sources(
              m1_params, &nu_params, &metric, &prims, &state, &rates, &sources,
              &number_source),
        ghl_success, "tiny absorption source underflow", 4616);
  M1_TEST_REQUIRE(
        number_source == true_min,
        "tiny absorption source lost its legacy underflow result", 4616);
  dL_rad_cc = -17.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_charged_current_lepton_delta(
              &rates, 1.0, 0.0, true, true_min, 1.0, &dL_rad_cc),
        ghl_success, "tiny projected absorption underflow", 4617);
  M1_TEST_REQUIRE(
        dL_rad_cc == true_min, "tiny projected source lost its legacy underflow result",
        4617);
  double tiny_endpoint = -1.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_update_neutrino_number_backward_euler(
              &nu_params, &rates, true_min, 1.0, 0.0, &tiny_endpoint),
        ghl_success, "tiny BE products underflow", 4618);
  M1_TEST_REQUIRE(
        tiny_endpoint == 0.0, "tiny BE endpoint changed its legacy rounded value", 4618);

  // Use scaled arithmetic when the emission term overflows
  // but the absorption term remains finite.
  ghl_m1_neutrino_rates emission_overflow_rates;
  make_rates(
        ghl_m1_neutrino_nue, ldexp(1.0, -50), 0.0, 0.0, ldexp(1.0, 600), 1.0, 0.0, 0.0,
        &emission_overflow_rates);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_validate_neutrino_rates(&emission_overflow_rates, NULL), ghl_success,
        "emission-overflow BE rates", 4619);
  double emission_overflow_endpoint = -1.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_update_neutrino_number_backward_euler(
              &nu_params, &emission_overflow_rates, ldexp(1.0, 600), 1.0, 1.0,
              &emission_overflow_endpoint),
        ghl_success, "emission-overflow BE endpoint", 4619);
  M1_TEST_REQUIRE_CLOSE(
        emission_overflow_endpoint, ldexp(1.0, 600), 2.0e-15, 0.0,
        "emission-overflow BE equilibrium", 4619);

  // An absorption term that overflows after a finite product (tiny Gamma)
  // requires scaled arithmetic to recover the
  // tiny representable equilibrium.
  ghl_m1_neutrino_rates term_overflow_rates;
  make_rates(
        ghl_m1_neutrino_nue, ldexp(1.0, 500), 0.0, 0.0, ldexp(1.0, -500), 1.0, 0.0, 0.0,
        &term_overflow_rates);
  make_rates(
        ghl_m1_neutrino_nue, ldexp(1.0, 504), 0.0, 0.0, ldexp(1.0, -44), ldexp(1.0, 44),
        0.0, 0.0, &term_overflow_rates);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_validate_neutrino_rates(&term_overflow_rates, NULL), ghl_success,
        "term-overflow BE rates", 4620);
  double term_overflow_endpoint = -1.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_update_neutrino_number_backward_euler(
              &nu_params, &term_overflow_rates, ldexp(1.0, 482), 2.0e-12, 1.0,
              &term_overflow_endpoint),
        ghl_success, "term-overflow BE endpoint", 4620);
  M1_TEST_REQUIRE(
        term_overflow_endpoint > 0.0 && isfinite(term_overflow_endpoint)
              && term_overflow_endpoint < 1.0,
        "term-overflow BE published a nonrepresentable endpoint", 4620);
}

static void initialize_pair_boundary_inputs(
      const ghl_m1_parameters *restrict m1_params,
      m1_test_rng *restrict rng,
      ghl_metric_quantities *restrict metric,
      ghl_primitive_quantities *restrict prims,
      ghl_m1_neutrino_parameters nu_params[2],
      ghl_m1_neutrino_rates rates[2],
      ghl_m1_neutrino_state state_input[2],
      ghl_m1_neutrino_state state_transport[2],
      ghl_m1_neutrino_state state_out[2],
      ghl_m1_neutrino_exchange exchange[2],
      ghl_m1_neutrino_source_diagnostics diagnostics[2],
      ghl_m1_neutrino_diagnostics neutrino_diagnostics[2]) {
  make_metric(rng, 1.0, metric);
  make_primitives(prims);
  make_neutrino_parameters(&nu_params[0]);
  make_neutrino_parameters(&nu_params[1]);
  make_rates(ghl_m1_neutrino_nue, 0.08, 0.12, 0.10, 1.0, 2.0, 0.01, 0.02, &rates[0]);
  make_rates(ghl_m1_neutrino_anue, 0.08, 0.12, 0.10, 1.0, 2.1, 0.01, 0.03, &rates[1]);
  for(int species = 0; species < 2; ++species) {
    make_state(rng, metric, &state_transport[species]);
    state_input[species] = state_transport[species];
    state_input[species].N *= 1.1;
    state_out[species] = (ghl_m1_neutrino_state){ .N = -1.0 - species,
                                                  .E = -2.0 - species,
                                                  .F = { -3.0 - species, -4.0 - species,
                                                         -5.0 - species } };
    exchange[species] = (ghl_m1_neutrino_exchange){
      .dN_rad_total = -1.0 - species,
      .dL_rad_cc = -2.0 - species,
      .dE_rad = -3.0 - species,
      .dF_rad = { -4.0 - species, -5.0 - species, -6.0 - species },
      .dTau_matter = -7.0 - species,
      .dS_matter = { -8.0 - species, -9.0 - species, -10.0 - species },
      .dYe_matter = -11.0 - species
    };
    diagnostics[species].path = ghl_m1_neutrino_source_path_thin_explicit;
    diagnostics[species].terminal_no_update = true;
    ghl_m1_neutrino_diagnostics_initialize(&neutrino_diagnostics[species]);
  }
  (void)m1_params;
}

static void test_pair_dispatcher_boundaries(
      const ghl_m1_parameters *restrict m1_params,
      m1_test_rng *restrict rng) {
  ghl_metric_quantities metric;
  ghl_primitive_quantities prims;
  ghl_m1_neutrino_parameters nu_params[2];
  ghl_m1_neutrino_rates rates[2];
  ghl_m1_neutrino_state state_input[2], state_transport[2], state_out[2];
  ghl_m1_neutrino_exchange exchange[2];
  ghl_m1_neutrino_source_diagnostics diagnostics[2];
  ghl_m1_neutrino_diagnostics neutrino_diagnostics[2];
  initialize_pair_boundary_inputs(
        m1_params, rng, &metric, &prims, nu_params, rates, state_input, state_transport,
        state_out, exchange, diagnostics, neutrino_diagnostics);

  // The public pair API has a single required-input boundary. Vary one
  // pointer at a time so each operand is independently exercised.
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              NULL, nu_params, &metric, &prims, rates, state_input, state_transport, 0.1,
              3.0, state_out, exchange, diagnostics, neutrino_diagnostics),
        ghl_error_m1_null_pointer, "null pair M1 parameters", 4300);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, NULL, &metric, &prims, rates, state_input, state_transport, 0.1,
              3.0, state_out, exchange, diagnostics, neutrino_diagnostics),
        ghl_error_m1_null_pointer, "null pair neutrino parameters", 4301);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, nu_params, NULL, &prims, rates, state_input, state_transport,
              0.1, 3.0, state_out, exchange, diagnostics, neutrino_diagnostics),
        ghl_error_m1_null_pointer, "null pair metric", 4302);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, nu_params, &metric, NULL, rates, state_input, state_transport,
              0.1, 3.0, state_out, exchange, diagnostics, neutrino_diagnostics),
        ghl_error_m1_null_pointer, "null pair primitives", 4303);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, nu_params, &metric, &prims, NULL, state_input, state_transport,
              0.1, 3.0, state_out, exchange, diagnostics, neutrino_diagnostics),
        ghl_error_m1_null_pointer, "null pair rates", 4304);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, nu_params, &metric, &prims, rates, NULL, state_transport, 0.1,
              3.0, state_out, exchange, diagnostics, neutrino_diagnostics),
        ghl_error_m1_null_pointer, "null pair input state", 4305);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, nu_params, &metric, &prims, rates, state_input, NULL, 0.1, 3.0,
              state_out, exchange, diagnostics, neutrino_diagnostics),
        ghl_error_m1_null_pointer, "null pair transport state", 4306);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, nu_params, &metric, &prims, rates, state_input, state_transport,
              0.1, 3.0, NULL, exchange, diagnostics, neutrino_diagnostics),
        ghl_error_m1_null_pointer, "null pair state output", 4307);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, nu_params, &metric, &prims, rates, state_input, state_transport,
              0.1, 3.0, state_out, NULL, diagnostics, neutrino_diagnostics),
        ghl_error_m1_null_pointer, "null pair exchange output", 4308);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, nu_params, &metric, &prims, rates, state_input, state_transport,
              0.1, 3.0, state_out, exchange, NULL, neutrino_diagnostics),
        ghl_error_m1_null_pointer, "null pair source diagnostics", 4309);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, nu_params, &metric, &prims, rates, state_input, state_transport,
              0.1, 3.0, state_out, exchange, diagnostics, NULL),
        ghl_error_m1_null_pointer, "null pair neutrino diagnostics", 4310);

  // On validation failure, return both the error status and a complete
  // no-update packet, not leave the caller's sentinels visible.
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, nu_params, &metric, &prims, rates, state_input, state_transport,
              NAN, 3.0, state_out, exchange, diagnostics, neutrino_diagnostics),
        ghl_error_m1_invalid_state, "nonfinite pair timestep", 4311);
  for(int species = 0; species < 2; ++species) {
    M1_TEST_REQUIRE(
          memcmp(
                &state_out[species], &state_transport[species],
                sizeof(state_out[species]))
                == 0,
          "pair invalid timestep changed state", 4311);
    require_zero_exchange(&exchange[species], "pair invalid timestep exchange", 4311);
    M1_TEST_REQUIRE(
          diagnostics[species].path == ghl_m1_neutrino_source_path_hard_failure,
          "pair invalid timestep status", 4311);
  }

  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, nu_params, &metric, &prims, rates, state_input, state_transport,
              0.1, NAN, state_out, exchange, diagnostics, neutrino_diagnostics),
        ghl_error_m1_invalid_state, "nonfinite pair baryon normalization", 4312);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, nu_params, &metric, &prims, rates, state_input, state_transport,
              0.1, 0.0, state_out, exchange, diagnostics, neutrino_diagnostics),
        ghl_error_m1_invalid_state, "zero pair baryon normalization", 4312);
  ghl_m1_neutrino_rates bad_rates[2] = { rates[0], rates[1] };
  bad_rates[0].species = ghl_m1_neutrino_anue;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, nu_params, &metric, &prims, bad_rates, state_input,
              state_transport, 0.1, 3.0, state_out, exchange, diagnostics,
              neutrino_diagnostics),
        ghl_error_m1_microphysics_failure, "wrong pair species order", 4313);
  bad_rates[0] = rates[0];
  bad_rates[1] = rates[1];
  bad_rates[1].species = ghl_m1_neutrino_nue;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, nu_params, &metric, &prims, bad_rates, state_input,
              state_transport, 0.1, 3.0, state_out, exchange, diagnostics,
              neutrino_diagnostics),
        ghl_error_m1_microphysics_failure, "wrong second pair species", 4313);
  bad_rates[0] = rates[0];
  bad_rates[1] = rates[1];
  bad_rates[0].eta_N = -1.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, nu_params, &metric, &prims, bad_rates, state_input,
              state_transport, 0.1, 3.0, state_out, exchange, diagnostics,
              neutrino_diagnostics),
        ghl_error_m1_microphysics_failure, "invalid pair rates", 4314);
  bad_rates[0] = rates[0];
  bad_rates[1] = rates[1];
  bad_rates[1].eta_N_pair[0] += 0.01;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, nu_params, &metric, &prims, bad_rates, state_input,
              state_transport, 0.1, 3.0, state_out, exchange, diagnostics,
              neutrino_diagnostics),
        ghl_error_m1_microphysics_failure, "mismatched pair number rates", 4315);

  bad_rates[1] = rates[1];
  bad_rates[1].pair_inverse = ghl_pair_inverse_disable_plasmon;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, nu_params, &metric, &prims, bad_rates, state_input,
              state_transport, 0.1, 3.0, state_out, exchange, diagnostics,
              neutrino_diagnostics),
        ghl_error_m1_microphysics_failure, "mismatched inverse channel selections",
        4316);
  for(int species = 0; species < 2; ++species) {
    M1_TEST_REQUIRE(
          memcmp(
                &state_out[species], &state_transport[species],
                sizeof state_out[species])
                == 0,
          "inverse channel disagreement changed a radiation state", 4316);
    require_zero_exchange(
          &exchange[species], "mismatched inverse channel exchange", 4316);
  }

  // A pair-active packet with no pair energy emissivity is physically valid:
  // it exercises the effective-rate zero-energy branch while retaining a
  // shared number reaction.
  ghl_m1_neutrino_rates zero_pair_energy_rates[2] = { rates[0], rates[1] };
  for(int species = 0; species < 2; ++species) {
    for(int process = 0; process < ghl_m1_neutrino_pair_process_count; ++process) {
      zero_pair_energy_rates[species].eta_E_pair[process] = 0.0;
    }
  }
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, nu_params, &metric, &prims, zero_pair_energy_rates, state_input,
              state_transport, 0.05, 3.0, state_out, exchange, diagnostics,
              neutrino_diagnostics),
        ghl_success, "pair number-only source update", 4317);
  for(int species = 0; species < 2; ++species) {
    require_state_finite_and_admissible(
          m1_params, &nu_params[species], &metric, &state_out[species], 4317);
    require_exchange_contract(
          &state_transport[species], &state_out[species], &exchange[species], &metric,
          3.0, 4317);
  }
}

void check_pair_solver(const ghl_m1_parameters *m1_params, m1_test_rng *rng) {
  test_pair_moving_closure_diagnostics(m1_params);
  test_pair_projected_backtracking(
        m1_params, 0.95, 0.01, 0.03, ghl_m1_solution_path_line_search_backtracking);
  test_pair_projected_backtracking(
        m1_params, 0.99, 0.1, 3.0,
        ghl_m1_solution_path_line_search_backtracking | ghl_m1_solution_path_projection);
  test_late_closure_fallback_transaction(m1_params);
  test_pair_roundtrip_energy_floor(m1_params);
  test_number_endpoint_and_policy_overflow(m1_params);
  test_overflow_safe_number_source_terms(m1_params);
  test_projected_charged_current_overflow(m1_params);
  test_pair_dispatcher_boundaries(m1_params, rng);
}
