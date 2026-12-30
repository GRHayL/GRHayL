#include "ghl_m1_stress_energy.h"
#include "m1_error_checks.h"
#include "m1_neutrino_helpers.h"
#include "m1_pressure_helpers.h"
#include <fenv.h>
#include <float.h>
#include <stdio.h>
#include <string.h>

void check_psd_congruence_overflow(void) {
  /*
   * The private PSD boundary uses gammaDD and P. Its Cholesky pivots are
   * positive and every lowered entry is finite, but rounded subnormal
   * multiplication magnifies A00 before the inverse congruence. The first
   * B01 term then exceeds DBL_MAX before cancellation with later terms.
   */
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  metric.gammaDD[0][0] = ldexp(1.0, -1074);
  metric.gammaDD[0][1] = metric.gammaDD[1][0] = 0.75 * ldexp(1.0, -537);
  const double L00 = sqrt(metric.gammaDD[0][0]);
  const double L10 = metric.gammaDD[1][0] / L00;
  if(L00 <= 0.0 || L10 != 0.75 || 1.0 - L10 * L10 != 7.0 / 16.0) {
    fail_test("PSD range case did not retain positive Cholesky pivots");
  }
  const ghl_m1_closure pressure
        = { .P = { { 0.0, 0.0, 0.0 }, { 0.0, DBL_MAX, 0.0 }, { 0.0, 0.0, 0.0 } } };
  double lowered[3][3];
  ghl_m1_lower_spatial_tensor(&metric, pressure.P, lowered);
  for(int i = 0; i < 3; ++i) {
    for(int j = 0; j < 3; ++j) {
      if(!isfinite(lowered[i][j])) {
        fail_test("PSD range case failed before inverse congruence");
      }
    }
  }
  if(lowered[0][0] <= 0.0 || lowered[1][1] != DBL_MAX) {
    fail_test("PSD range case lost its finite lowered pressure");
  }
  require_error_code(
        ghl_m1_validate_closure_tensor_psd(&metric, &pressure),
        ghl_error_m1_invalid_state, "nonfinite inverse congruence was accepted");
}

void check_private_norm_boundaries(void) {
  const double invalid_norms[] = { NAN, INFINITY, -1.0, 0.0 };
  for(size_t i = 0; i < sizeof(invalid_norms) / sizeof(invalid_norms[0]); ++i) {
    double ratio = 17.0;
    require_error_code(
          ghl_m1_finish_scaled_norm_ratio(1.0, 1.0, 1.0, invalid_norms[i], &ratio),
          ghl_error_m1_invalid_state, "invalid computed norm was published");
    if(ratio != 17.0) {
      fail_test("norm finalization failure changed output");
    }
  }
  double restored_norm;
  require_error_code(
        ghl_m1_finish_scaled_norm_ratio(2.0, 9.0, 3.0, 0.5, &restored_norm), ghl_success,
        "finite norm scale restoration failed");
  if(restored_norm != 1.0) {
    fail_test("finite norm scale restoration mismatch");
  }
  double A[3][3] = { { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } }, x[3] = { 1, 0, 0 },
         out = 17;
  const double denominators[] = { NAN, 0, -1 };
  for(size_t i = 0; i < sizeof(denominators) / sizeof(denominators[0]); ++i) {
    require_error_code(
          ghl_m1_scaled_norm_ratio(A, x, denominators[i], &out),
          ghl_error_m1_invalid_state, "invalid norm denominator accepted");
  }
  // Select the pointer at runtime to check the output on failure
  // without the compiler folding the NULL argument into the call.
  double *volatile outputs[] = { NULL, &out };
  for(size_t i = 0; i < sizeof(outputs) / sizeof(outputs[0]); ++i) {
    require_error_code(
          ghl_m1_scaled_norm_ratio(A, x, 1, outputs[i]),
          i == 0 ? ghl_error_m1_invalid_state : ghl_success,
          "norm output-pointer contract mismatch");
    if(out != (i == 0 ? 17.0 : 1.0)) {
      fail_test("norm output-pointer publication mismatch");
    }
  }
  out = 17;
  x[0] = NAN;
  require_error_code(
        ghl_m1_scaled_norm_ratio(A, x, 1, &out), ghl_error_m1_invalid_state,
        "nonfinite norm vector accepted");
  x[0] = 1;
  A[0][0] = NAN;
  require_error_code(
        ghl_m1_scaled_norm_ratio(A, x, 1, &out), ghl_error_m1_invalid_metric,
        "nonfinite norm matrix accepted");
  memset(A, 0, sizeof(A));
  require_error_code(
        ghl_m1_scaled_norm_ratio(A, x, 1, &out), ghl_error_m1_invalid_metric,
        "zero norm matrix accepted");
  A[0][0] = -1;
  A[1][1] = A[2][2] = 1;
  require_error_code(
        ghl_m1_scaled_norm_ratio(A, x, 1, &out), ghl_error_m1_invalid_metric,
        "indefinite norm matrix accepted");
  // Finite entries can still produce a nonfinite Cholesky pivot: the
  // off-diagonal factor 1/sqrt(DBL_TRUE_MIN) overflows when squared.
  A[0][0] = nextafter(0.0, 1.0);
  A[0][1] = A[1][0] = 1.0;
  require_error_code(
        ghl_m1_scaled_norm_ratio(A, x, 1.0, &out), ghl_error_m1_invalid_metric,
        "overflowing norm factorization accepted");
  if(out != 17) {
    fail_test("invalid norm modified output");
  }
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  metric.gammaDD[0][0] = nextafter(0.0, 1.0);
  metric.gammaDD[0][1] = metric.gammaDD[1][0] = 1.0;
  const ghl_m1_closure pressure
        = { .P = { { 1.0, 0.0, 0.0 }, { 0.0, 1.0, 0.0 }, { 0.0, 0.0, 1.0 } } };
  require_error_code(
        ghl_m1_validate_closure_tensor_psd(&metric, &pressure),
        ghl_error_m1_invalid_state, "overflowing PSD factorization accepted");
  // An all-zero pressure tensor lowers to an all-zero matrix, so the scale
  // check must reject it before computing eigenvalues.
  m1_setup_flat_metric(&metric);
  const ghl_m1_closure zero_pressure = { 0 };
  require_error_code(
        ghl_m1_validate_closure_tensor_psd(&metric, &zero_pressure),
        ghl_error_m1_invalid_state, "zero PSD tensor accepted");
  // A metric at the top of double range keeps every lowered entry finite but
  // overflows the Cholesky-transformed eigen matrix.
  metric.gammaDD[0][0] = metric.gammaDD[1][1] = metric.gammaDD[2][2] = 1.0e300;
  const ghl_m1_closure unit_pressure
        = { .P = { { 1.0, 0.0, 0.0 }, { 0.0, 1.0, 0.0 }, { 0.0, 0.0, 1.0 } } };
  require_error_code(
        ghl_m1_validate_closure_tensor_psd(&metric, &unit_pressure),
        ghl_error_m1_invalid_state, "huge-scale PSD factorization accepted");
  m1_setup_flat_metric(&metric);
  metric.gammaDD[0][0] = -1;
  require_error_code(
        ghl_m1_validate_transport_velocity(&metric, x), ghl_error_m1_invalid_metric,
        "indefinite velocity norm accepted");
  ghl_primitive_quantities prims = { .vU = { 1, 0, 0 } };
  double V[3], W;
  require_error_code(
        ghl_m1_compute_eulerian_velocity(&metric, &prims, V, NULL, &W),
        ghl_error_u0_singular, "invalid velocity metric accepted");
  // The Eulerian-velocity guard rejects a nonpositive or nonfinite lapse
  // before touching the metric walk.
  {
    ghl_metric_quantities lapse_metric;
    const double invalid_lapses[] = { 0.0, -1.0, NAN, INFINITY };
    for(size_t i = 0; i < sizeof(invalid_lapses) / sizeof(invalid_lapses[0]); ++i) {
      m1_setup_flat_metric(&lapse_metric);
      lapse_metric.lapse = invalid_lapses[i];
      require_error_code(
            ghl_m1_compute_eulerian_velocity(&lapse_metric, &prims, V, NULL, &W),
            ghl_error_m1_invalid_metric, "invalid velocity lapse accepted");
    }
  }
  // Each nonfinite operand independently bypasses compensated finite arithmetic.
  for(int position = 0; position < 4; ++position) {
    double v[4] = { 1, 1, 1, 1 };
    v[position] = INFINITY;
    if(!isinf(ghl_m1_difference_of_products(v[0], v[1], v[2], v[3]))) {
      fail_test("infinite product difference lost infinity");
    }
  }
  // Both rounded products overflow, but
  // the physical flux difference is finite and representable.
  {
    const double big = ldexp(1.0, 512);
    const double below_big = nextafter(big, 0.0);
    const double above_big = nextafter(big, INFINITY);
    const volatile double direct_a = big;
    const volatile double direct_b = big;
    const volatile double direct_c = below_big;
    const volatile double direct_d = above_big;
    const double overflow_ab = direct_a * direct_b;
    const double overflow_cd = direct_c * direct_d;
    if(!isinf(overflow_ab) || !isinf(overflow_cd)) {
      fail_test("finite operand products unexpectedly stayed finite");
    }
    if(isfinite(overflow_ab - overflow_cd)) {
      fail_test("guard input unexpectedly canceled in binary64");
    }
    m1_setup_flat_metric(&metric);
    metric.lapse = big;
    metric.betaU[0] = below_big;
    const ghl_m1_rad_state overflow_state = { .E = above_big, .F = { big, 0.0, 0.0 } };
    const ghl_m1_closure overflow_closure
          = { .P = { { above_big, 0.0, 0.0 }, { 0.0, 0.0, 0.0 }, { 0.0, 0.0, 0.0 } } };
    double flux_E = NAN;
    double flux_F[3] = { NAN, NAN, NAN };
    require_error_code(
          ghl_m1_compute_physical_flux(
                &metric, ghl_m1_dirn0, &overflow_state, &overflow_closure, &flux_E,
                flux_F),
          ghl_success, "finite overflow-cancellation flux rejected");
    const double expected_E = (big - below_big) * big - below_big * (above_big - big);
    const double expected_F = big * (above_big - big) + (big - below_big) * big;
    if(!isfinite(expected_E) || !isfinite(expected_F) || flux_E != expected_E
       || flux_F[0] != expected_F || flux_F[1] != 0.0 || flux_F[2] != 0.0) {
      fail_test("physical flux lost finite overflow cancellation");
    }
  }
  m1_setup_flat_metric(&metric);
  metric.gammaUU[0][0] = -1;
  ghl_m1_parameters params;
  require_error_code(
        ghl_m1_initialize(1e-12, 1e-12, 1e-8, 1e-6, 1e-12, 20, 1e-10, &params),
        ghl_success, "private norm parameters rejected");
  const ghl_m1_rad_state rad = { .E = 1, .F = { 0.5, 0, 0 } };
  require_error_code(
        ghl_m1_validate_realizability_state(&params, &metric, &rad, 0, NULL),
        ghl_error_m1_invalid_metric, "state-only norm error swallowed");
  m1_setup_flat_metric(&metric);
  params.E_floor = 2;
  params.fd_epsilon_rel = 0.5;
  params.fd_epsilon_abs = 0.25;
  const double values[][5] = { { 0, 0, 0, 0, 1.5 },
                               { 4, 0, 0, 0, 2.5 },
                               { 0, 6, 0, 0, 3.5 },
                               { 0, 0, 8, 0, 4.5 },
                               { 0, 0, 0, 10, 5.5 } };
  for(size_t i = 0; i < sizeof(values) / sizeof(values[0]); ++i) {
    double delta = ghl_m1_compute_fd_delta(
          &params, &metric, values[i][0], values[i][1], values[i][2], values[i][3]);
    if(delta != values[i][4]) {
      fail_test("finite-difference dominant-scale mismatch");
    }
  }
}

void check_private_scalar_helpers_and_diagnostic_clamp(void) {
  // Keep all cases at one runtime call site to check every retry decision.
  volatile ghl_error_codes_t retry_errors[]
        = { ghl_error_m1_implicit_admissibility, ghl_error_m1_invalid_implicit_jacobian,
            ghl_error_m1_implicit_solve_failure, ghl_error_m1_invalid_state };
  const bool expected_retry[] = { true, true, true, false };
  volatile bool actual_retry[sizeof(retry_errors) / sizeof(retry_errors[0])];
  for(size_t i = 0; i < sizeof(retry_errors) / sizeof(retry_errors[0]); ++i) {
    actual_retry[i] = ghl_m1_schedule_error_allows_retry(retry_errors[i]);
  }
  for(size_t i = 0; i < sizeof(retry_errors) / sizeof(retry_errors[0]); ++i) {
    if(actual_retry[i] != expected_retry[i]) {
      fail_test("private implicit error retry policy misclassified an error");
    }
  }

  double identity[3][3] = { { 1.0, 0.0, 0.0 }, { 0.0, 1.0, 0.0 }, { 0.0, 0.0, 1.0 } };
  const double zero[3] = { 0.0, 0.0, 0.0 };
  double norm = 17.0;
  require_error_code(
        ghl_m1_scaled_norm_ratio(identity, zero, 1.0, &norm), ghl_success,
        "zero vector norm failed");
  if(norm != 0.0) {
    fail_test("zero vector norm was not zero");
  }

  ghl_m1_parameters params;
  require_error_code(
        ghl_m1_initialize(0.1, 1.0e-12, 1.0e-8, 1.0e-6, 1.0e-12, 20, 1.0e-10, &params),
        ghl_success, "diagnostic-clamp parameters were rejected");
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  const double permitted = sqrt(1.0 - params.epsilon_c);
  ghl_m1_rad_state rad
        = { .E = 1.0, .F = { permitted * (1.0 + 32.0 * DBL_EPSILON), 0.0, 0.0 } };
  require_error_code(
        ghl_m1_validate_realizability_state(&params, &metric, &rad, 64.0, NULL),
        ghl_success, "roundoff-tolerated realizability state was rejected");
  ghl_primitive_quantities prims = { .u0 = 1.0 };
  ghl_m1_closure closure = { 0 };
  require_error_code(
        ghl_m1_compute_closure_with_primitives(&params, &metric, &prims, &rad, &closure),
        ghl_success, "roundoff-tolerated closure state failed");
  ghl_m1_diagnostics diagnostics;
  require_error_code(
        ghl_m1_compute_diagnostics(&params, &metric, &rad, &closure, &diagnostics),
        ghl_success, "roundoff-tolerated diagnostics failed");
  if(diagnostics.r != 1.0 - params.epsilon_c) {
    fail_test("diagnostics did not clamp the tolerated reduced-flux overshoot");
  }

  rad.F[0] = permitted * (1.0 + 256.0 * DBL_EPSILON);
  require_error_code(
        ghl_m1_validate_realizability_state(&params, &metric, &rad, 64.0, NULL),
        ghl_error_m1_invalid_state, "materially unrealizable flux was accepted");
}

void check_closure_covariance_boundaries(void) {
  // Public entry points reject these malformed inputs before covariance
  // validation. Exercise the private validator directly, including finite
  // inputs whose normalized moments exceed the binary64 range.
  for(int test_case = 0; test_case < 9; ++test_case) {
    ghl_metric_quantities metric;
    m1_setup_flat_metric(&metric);
    ghl_m1_rad_state rad = { .E = 1.0, .F = { 0.0, 0.0, 0.0 } };
    ghl_m1_closure closure
          = { .P = { { 1.0, 0.0, 0.0 }, { 0.0, 1.0, 0.0 }, { 0.0, 0.0, 1.0 } } };
    switch(test_case) {
      case 0:
        break;
      case 1:
        rad.E = NAN;
        break;
      case 2:
        rad.E = 0.0;
        break;
      case 3:
        metric.gammaDD[0][0] = NAN;
        break;
      case 4:
        memset(metric.gammaDD, 0, sizeof(metric.gammaDD));
        break;
      case 5:
        rad.F[0] = NAN;
        break;
      case 6:
        rad.E = DBL_MIN;
        rad.F[0] = DBL_MAX;
        break;
      case 7:
        closure.P[0][0] = NAN;
        break;
      case 8:
        rad.E = DBL_MIN;
        closure.P[0][0] = DBL_MAX;
        break;
    }
    const ghl_metric_quantities metric_before = metric;
    const ghl_m1_rad_state rad_before = rad;
    const ghl_m1_closure closure_before = closure;
    require_error_code(
          ghl_m1_validate_closure_covariance_psd(&metric, &rad, &closure),
          test_case == 0 ? ghl_success : ghl_error_m1_invalid_state,
          "covariance validator violated its range contract");
    if(memcmp(&metric, &metric_before, sizeof(metric)) != 0
       || memcmp(&rad, &rad_before, sizeof(rad)) != 0
       || memcmp(&closure, &closure_before, sizeof(closure)) != 0) {
      fail_test("covariance validation modified its inputs");
    }
  }
}

/*
 * Exercise the private implicit-solve diagnostics initializer: its NULL
 * early return must leave nothing to write, and a non-NULL call must reset a
 * nonzero record to its default values.
 */
void check_initialize_implicit_solve_diagnostics(void) {
  ghl_m1_implicit_solve_diagnostics diagnostics = { .newton_iterations = -17,
                                                    .line_search_backtracks = 19,
                                                    .fallback_substeps = -23,
                                                    .used_fallback_substepping = true,
                                                    .residual_max_norm = -29.0,
                                                    .residual_scaled_norm = -31.0,
                                                    .solution_path_flags = 0xdeadbeefu };

  ghl_m1_initialize_implicit_solve_diagnostics(&diagnostics);

  if(diagnostics.fallback_substeps != 1 || diagnostics.residual_max_norm != INFINITY
     || diagnostics.residual_scaled_norm != INFINITY) {
    fail_test("implicit-solve initializer did not reset the documented fields");
  }
  if(diagnostics.newton_iterations != 0 || diagnostics.line_search_backtracks != 0
     || diagnostics.used_fallback_substepping || diagnostics.solution_path_flags != 0u) {
    fail_test("implicit-solve initializer did not zero the remaining fields");
  }
}

/*
 * Exercise diagnostics that accept an iteration-exhausted closure and the
 * neutrino repair with no diagnostics.
 */
void check_diagnostics_exhausted_and_repair_noop_diagnostics(void) {
  ghl_m1_parameters params;
  require_error_code(
        ghl_m1_initialize(1e-12, 1e-12, 1e-8, 1e-6, 1e-12, 20, 1e-10, &params),
        ghl_success, "diagnostics-exhausted parameters rejected");
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_m1_rad_state rad = { .E = 1.0, .F = { 0.4, 0.0, 0.0 } };
  ghl_primitive_quantities prims = { .u0 = 1.0 };
  ghl_m1_closure closure = { 0 };
  require_error_code(
        ghl_m1_compute_closure_with_primitives(&params, &metric, &prims, &rad, &closure),
        ghl_success, "diagnostics-exhausted closure failed");
  closure.solve_status = ghl_m1_closure_solve_iteration_exhausted;

  ghl_m1_diagnostics diagnostics = { .r = -1.0,
                                     .closure_xi = -2.0,
                                     .closure_root_residual = -3.0,
                                     .closure_root_iterations = -4,
                                     .closure_solve_status = -5,
                                     .chi_eddington = -6.0,
                                     .realizability_repaired = true,
                                     .Jthick = -7.0,
                                     .Jthick_is_valid = true };
  require_error_code(
        ghl_m1_compute_diagnostics(&params, &metric, &rad, &closure, &diagnostics),
        ghl_success, "diagnostics rejected an iteration-exhausted closure");
  if(diagnostics.closure_solve_status != ghl_m1_closure_solve_iteration_exhausted
     || !isfinite(diagnostics.r) || diagnostics.r < 0.0 || diagnostics.r > 1.0
     || !isfinite(diagnostics.closure_root_residual)
     || diagnostics.closure_root_iterations < 0) {
    fail_test("diagnostics for an iteration-exhausted closure were malformed");
  }

  const ghl_m1_neutrino_parameters nu = { .N_floor = 0.1, .Gamma_N_floor = 0.5 };
  const ghl_m1_neutrino_state input_state
        = { .N = 5.0, .E = 0.5, .F = { 1.0, 0.0, 0.0 } };
  ghl_m1_neutrino_state state = input_state;
  require_error_code(
        ghl_m1_repair_neutrino_state(&params, &nu, &metric, &state, NULL), ghl_success,
        "neutrino repair rejected a valid state without diagnostics");
  if(state.N != input_state.N) {
    fail_test("neutrino repair modified N on the no-diagnostics path");
  }

  // Mirror the energy-floor + flux-rescale path of ghl_m1_realizability_repair
  // on the same rad state and require the two paths to agree exactly.
  ghl_m1_rad_state rad_expected
        = { .E = input_state.E,
            .F = { input_state.F[0], input_state.F[1], input_state.F[2] } };
  require_error_code(
        ghl_m1_realizability_repair(&params, &metric, &rad_expected), ghl_success,
        "baseline realizability repair rejected a valid rad state");
  if(state.E != rad_expected.E || state.F[0] != rad_expected.F[0]
     || state.F[1] != rad_expected.F[1] || state.F[2] != rad_expected.F[2]) {
    fail_test("no-diagnostics neutrino repair published a different rad state");
  }
  if(state.E == input_state.E && state.F[0] == input_state.F[0]
     && state.F[1] == input_state.F[1] && state.F[2] == input_state.F[2]) {
    fail_test("neutrino repair did not mutate E/F on a repairable state");
  }
}

void check_source_dispatch_failures(void) {
  ghl_m1_parameters params;
  require_error_code(
        ghl_m1_initialize(1e-12, 1e-12, 1e-8, 1e-6, 1e-12, 20, 1e-10, &params),
        ghl_success, "dispatcher parameters rejected");
  // Run failures through both explicit-thin and stiff-predictor dispatch.
  for(int stiff = 0; stiff < 2; ++stiff) {
    for(int scenario = 0; scenario < 7; ++scenario) {
      ghl_metric_quantities metric;
      m1_setup_flat_metric(&metric);
      ghl_primitive_quantities prims = { .u0 = 1 };
      ghl_m1_neutrino_parameters nu = { .N_floor = 0 };
      ghl_m1_neutrino_source_options options
            = { .policy = ghl_m1_neutrino_source_branched_compatibility,
                .thick_equilibrium_threshold = 0.5,
                .thermalized_number_threshold = -1,
                .allow_closure_fallback = true };
      ghl_m1_neutrino_state state = { .N = 1, .E = 1 }, out = { 0 };
      const double opacity = stiff ? 2 : 0.1;
      ghl_m1_neutrino_rates rates = { .species = ghl_m1_neutrino_nue,
                                      .lepton_weight = 1,
                                      .eta_N = 2 * opacity,
                                      .eta_E = 2 * opacity,
                                      .kappa_a_N = opacity,
                                      .kappa_a_E = opacity,
                                      .kappa_tr = opacity,
                                      .eta_N_cc = 2 * opacity,
                                      .kappa_a_N_cc = opacity,
                                      .n_eq = 2,
                                      .J_eq = 2,
                                      .mean_energy = 1 };
      double dt = 1, nb = 1;
      switch(scenario) {
        case 0:
          dt = -1;
          break;
        case 1:
          nb = NAN;
          break;
        case 2:
          prims.vU[0] = NAN;
          break;
        case 3:
          nu.J_floor = 10;
          break;
        case 4:
          nu.enforce_mean_energy_bounds = true;
          nu.mean_energy_min = 100;
          break;
        case 5:
          nb = nextafter(0, 1);
          break;
        case 6:
          nu.Gamma_N_floor = 2;
          break;
      }
      ghl_m1_neutrino_exchange exchange = { .dE_rad = 17 };
      ghl_m1_neutrino_source_diagnostics diagnostics;
      ghl_m1_neutrino_diagnostics nud = { 0 };
      ghl_error_codes_t error = ghl_m1_solve_neutrino_source_update(
            &options, &params, &nu, &metric, &prims, &rates, &state, &state, dt, nb,
            &out, &exchange, &diagnostics, &nud);
      if(error == ghl_success
         || diagnostics.path != ghl_m1_neutrino_source_path_hard_failure
         || out.N != state.N || out.E != state.E || out.F[0] != state.F[0]
         || exchange.dN_rad_total != 0 || exchange.dE_rad != 0
         || exchange.dYe_matter != 0 || nud.source_failures != 1) {
        fprintf(
              stderr, "dispatcher failure scenario %d stiff %d code %d\n", scenario,
              stiff, error);
        fail_test("source dispatcher did not roll back a failed candidate");
      }
    }
  }
}

typedef struct {
  int calls;
  int convergence_call;
} jacobi_iteration_context;

static bool scripted_jacobi_sweep(void *workspace) {
  jacobi_iteration_context *context = workspace;
  ++context->calls;
  return context->calls == context->convergence_call;
}

void check_jacobi_iteration_contract(void) {
  // The solver allows 32 sweeps. A nonconverging sweep must exhaust
  // that bound; convergence must stop before another sweep is requested.
  jacobi_iteration_context exhausted = { 0, 0 };
  ghl_m1_jacobi_iteration_driver(&exhausted, scripted_jacobi_sweep);
  if(exhausted.calls != 32) {
    fail_test("Jacobi iteration changed the production sweep bound");
  }
  jacobi_iteration_context converged = { 0, 3 };
  ghl_m1_jacobi_iteration_driver(&converged, scripted_jacobi_sweep);
  if(converged.calls != 3) {
    fail_test("Jacobi iteration continued after convergence");
  }
  double matrix[3][3] = { { 1.0, 0.5, 0.0 }, { 0.5, 1.0, 0.0 }, { 0.0, 0.0, 0.0 } };
  ghl_m1_jacobi_eigenvalues(matrix);
  if(fabs(matrix[0][0] - 0.5) > 64.0 * DBL_EPSILON
     || fabs(matrix[1][1] - 1.5) > 64.0 * DBL_EPSILON || matrix[2][2] != 0.0
     || matrix[0][1] != 0.0 || matrix[1][0] != 0.0) {
    fail_test("Jacobi rotation changed known eigenvalues");
  }
}

void check_upward_rounding_overflows(void) {
  ghl_m1_parameters params;
  require_error_code(
        ghl_m1_initialize(1e-12, 1e-12, 1e-8, 1e-6, 1e-12, 20, 1e-10, &params),
        ghl_success, "rounding boundary parameters rejected");
  const int saved_rounding = fegetround();
  if(saved_rounding == -1 || fesetround(FE_UPWARD) != 0) {
    fail_test("could not select upward rounding for range checks");
  }
  for(int axis = 0; axis < 3; ++axis) {
    ghl_metric_quantities metric = { 0 };
    metric.lapse = metric.lapseinv = metric.lapseinv2 = 1.0;
    metric.detgamma = 2.0;
    metric.sqrt_detgamma = sqrt(2.0);
    metric.gammaDD[axis][axis] = 1e100;
    metric.gammaDD[(axis + 1) % 3][(axis + 1) % 3] = 1e-100;
    metric.gammaDD[(axis + 2) % 3][(axis + 2) % 3] = 2.0;
    for(int i = 0; i < 3; ++i) {
      metric.gammaUU[i][i] = 1.0 / metric.gammaDD[i][i];
    }
    double conserved[4] = { 1e300, 0.0, 0.0, 0.0 };
    conserved[axis + 1] = DBL_MAX;
    double before[4];
    memcpy(before, conserved, sizeof(before));
    // E and F remain finite and inside the cone after division. With upward
    // rounding, multiplying by the rounded reciprocal overflows the result.
    require_error_code(
          ghl_m1_newton_project_admissible(&params, &metric, conserved),
          ghl_error_m1_implicit_admissibility,
          "upward-rounded momentum projection overflow accepted");
    if(memcmp(before, conserved, sizeof(before)) != 0) {
      fail_test("overflowing momentum projection modified conserved state");
    }
  }

  ghl_metric_quantities metric;
  ghl_initialize_metric(1.0, -1.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 1.0, &metric);
  const double zero[3] = { 0.0, 0.0, 0.0 };
  double corrected = -7.0, blend = -1.0;
  // Both finite endpoints equal DBL_MAX. Upward-rounded weighted products
  // and their sum exceed DBL_MAX although the exact convex blend would not.
  const ghl_error_codes_t error = ghl_m1_compute_diffusion_flux(
        &params, &metric, ghl_m1_dirn0, DBL_MAX, DBL_MAX, 1.0, true, 1.0, true, zero,
        1.0, zero, 2.0, 1.0, 1.0, &corrected, &blend);
  if(fesetround(saved_rounding) != 0) {
    fail_test("could not restore rounding after range checks");
  }
  require_error_code(
        error, ghl_error_m1_invalid_state,
        "upward-rounded diffusion blend overflow accepted");
  if(corrected != -7.0 || blend != -1.0) {
    fail_test("overflowing diffusion blend modified outputs");
  }
}

void check_closure_decomposition_basis(void) {
  ghl_m1_parameters params;
  require_error_code(
        ghl_m1_initialize(
              1.0e-12, 1.0e-15, 1.0e-12, 1.0e-6, 1.0e-8, 100, 1.0e-10, &params),
        ghl_success, "decomposition initialize");
  params.comoving_minerbo = false;
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  const ghl_primitive_quantities rest = { .u0 = 1.0 };
  const ghl_m1_rad_state beam = { .E = 1.0, .F = { 0.3, 0.4, 0.0 } };
  const double direction[3] = { 0.6, 0.8, 0.0 };
  double thin[3][3], thick[3][3];
  require_error_code(
        m1_test_compute_minerbo_decomposition(
              &params, &metric, &rest, &beam, thin, thick),
        ghl_success, "flat-space pressure decomposition");
  for(int i = 0; i < 3; ++i) {
    for(int j = 0; j < 3; ++j) {
      if(!m1_nearly_equal(thin[i][j], direction[i] * direction[j], 1.0e-13, 0.0)
         || !m1_nearly_equal(thick[i][j], i == j ? 1.0 / 3.0 : 0.0, 1.0e-13, 0.0)) {
        fail_test("flat-space pressure decomposition returned an incorrect basis");
      }
    }
  }
  const ghl_primitive_quantities moving = { .vU = { 0.3, 0.1, -0.2 } };
  const ghl_m1_rad_state isotropic = { .E = 1.0 };
  ghl_m1_closure_decomposition_diagnostic diagnostic;
  require_error_code(
        ghl_m1_compute_closure_decomposition_diagnostic(
              &params, &metric, &moving, &isotropic, &diagnostic),
        ghl_success, "moving zero-flux decomposition");
  const double pressure_xx = diagnostic.dthin_scalar * diagnostic.Pthin_DD[0][0]
                             + diagnostic.dthick_scalar * diagnostic.Pthick_DD[0][0];
  if(!m1_nearly_equal(pressure_xx, 1.0 / 3.0, 1.0e-13, 0.0)) {
    fail_test("decomposition did not reconstruct Eulerian fallback pressure");
  }

  ghl_initialize_metric(1.0, 0.0, 0.0, 0.0, 1.0e-155, 0.0, 0.0, 1.0, 0.0, 1.0, &metric);
  const ghl_m1_rad_state streaming = { .E = 1.0, .F = { 0.5 / sqrt(1.0e155) } };
  require_error_code(
        ghl_m1_compute_closure_decomposition_diagnostic(
              &params, &metric, &rest, &streaming, &diagnostic),
        ghl_success, "extreme metric decomposition");
  if(!m1_nearly_equal(diagnostic.Pthin_DD[0][0], 1.0e-155, 1.0e-13, 0.0)
     || !m1_nearly_equal(diagnostic.Pthick_trace_over_3, 1.0 / 3.0, 1.0e-13, 0.0)) {
    fail_test("decomposition lost the native covariant basis at extreme metric scale");
  }

  // Both covariant bases fit at E=2^1022, but their xx difference does
  // not. Use pressure homogeneity to check the range at unit energy.
  ghl_initialize_metric(1, 0, 0, 0, 4, 0, 0, 1, 0, 1, &metric);
  const ghl_primitive_quantities boosted
        = { .vU = { 0.475 }, .u0 = 1.0 / sqrt(1.0 - 0.95 * 0.95) };
  ghl_m1_rad_state angled = { .E = 1.0, .F = { 0.2, 0.075 } };
  require_error_code(
        ghl_m1_compute_closure_decomposition_diagnostic(
              &params, &metric, &boosted, &angled, &diagnostic),
        ghl_success, "oblique unit-energy pressure decomposition");
  const double limit = DBL_MAX / 0x1p1022;
  if(fabs(diagnostic.Pthick_xx) > limit || fabs(diagnostic.Pthin_DD[0][0]) > limit
     || fabs(diagnostic.Pthick_minus_Pthin_DD[0]) <= limit) {
    fail_test("unit-energy bases did not isolate overflow in their difference");
  }
  unsigned char saved[sizeof diagnostic];
  memcpy(saved, &diagnostic, sizeof diagnostic);
  angled.E = 0x1p1022;
  angled.F[0] *= angled.E;
  angled.F[1] *= angled.E;
  require_error_code(
        ghl_m1_compute_closure_decomposition_diagnostic(
              &params, &metric, &boosted, &angled, &diagnostic),
        ghl_error_m1_invalid_state, "unrepresentable pressure difference");
  if(memcmp(saved, &diagnostic, sizeof diagnostic) != 0) {
    fail_test("unrepresentable pressure difference changed the diagnostic");
  }

  // The Eulerian fallback can return finite contravariant pressure while
  // its covariant isotropic basis E*gamma_xx/3 exceeds double range.
  const ghl_primitive_quantities slow
        = { .vU = { 0., .05 }, .u0 = 1. / sqrt(1. - .05 * .05) };
  const double energy = .8 * DBL_MAX;
  const ghl_m1_rad_state streaming_fallback = { .E = energy, .F = { 0., .75 * energy } };
  ghl_m1_closure closure;
  require_error_code(
        ghl_m1_compute_closure_with_primitives(
              &params, &metric, &slow, &streaming_fallback, &closure),
        ghl_success, "finite contravariant fallback pressure");
  if(closure.four_point_compatibility) {
    fail_test(
          "unrepresentable isotropic basis case did not enter the Eulerian fallback");
  }
  require_error_code(
        ghl_m1_compute_closure_decomposition_diagnostic(
              &params, &metric, &slow, &streaming_fallback, &diagnostic),
        ghl_error_m1_invalid_state, "unrepresentable fallback pressure basis");
  if(memcmp(saved, &diagnostic, sizeof diagnostic) != 0) {
    fail_test("unrepresentable fallback pressure basis changed the diagnostic");
  }
}

static ghl_error_codes_t
identity_residual(const void *context, const double U[4], double residual[4]) {
  const double *target = context;
  for(int i = 0; i < 4; ++i) {
    residual[i] = U[i] - target[i];
  }
  return ghl_success;
}

static ghl_error_codes_t identity_jacobian(
      const void *context,
      const double U[4],
      const double residual[4],
      double jacobian[4][4]) {
  (void)context;
  (void)U;
  (void)residual;
  for(int i = 0; i < 4; ++i) {
    for(int j = 0; j < 4; ++j) {
      jacobian[i][j] = i == j;
    }
  }
  return ghl_success;
}

void check_positive_newton_admission(void) {
  ghl_m1_parameters params;
  ghl_abort_if_error(
        ghl_m1_initialize(0.5, 1.e-12, 1, 1.e-6, 1.e-10, 100, 1.e-10, &params));
  params.state_admission = ghl_m1_state_admission_positive;
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  metric.sqrt_detgamma = 4;
  const ghl_m1_newton_callbacks callbacks
        = { .residual = identity_residual, .jacobian = identity_jacobian };
  // Each initial guess is an exact root. Undensitizing by four hides
  // the smallest nonzero input, so admission must inspect U itself.
  const double tiny = nextafter(0.0, 1.0);
  const double roots[][4] = { { 0 },       { 1 },          { -1 },           { tiny },
                              { 0, tiny }, { 0, 0, tiny }, { 0, 0, 0, tiny } };
  for(int i = 0; i < 7; ++i) {
    double out[4] = { -2 };
    require_error_code(
          ghl_m1_newton_solve_4d(
                &params, &metric, &callbacks, roots[i], roots[i], out, NULL),
          i < 2 ? ghl_success : ghl_error_m1_implicit_admissibility,
          "incorrect positive Newton admission");
    if(i < 2 ? memcmp(out, roots[i], sizeof out) != 0 : out[0] != -2) {
      fail_test("Newton published incorrect root");
    }
  }
}

void check_beam_source_limits(void) {
  ghl_m1_parameters params;
  ghl_abort_if_error(
        ghl_m1_initialize(DBL_EPSILON, 1.e-12, 1, 1.e-6, 1.e-10, 100, 1.e-10, &params));
  ghl_metric_quantities metric, d[3] = { 0 };
  m1_setup_flat_metric(&metric);
  const ghl_primitive_quantities prims = { .u0 = 1 };
  ghl_stress_energy stress;
  for(int i = 1; i < 3; ++i) {
    ghl_m1_neutrino_state states[3] = { { .E = 1, .F = { 0.25 } },
                                        { .E = 1, .F = { 0.25 } },
                                        { .E = 1, .F = { 0.25 } } };
    states[i].F[0] = -0.25;
    ghl_abort_if_error(ghl_m1_compute_neutrino_species_tmunu_lowered(
          &params, &metric, &prims, states, &stress));
    if(stress.T4[0][1] != -0.25) {
      fail_test("species momentum cancellation failed");
    }
  }
  ghl_m1_rad_state rad = { .E = 2, .F = { 2 } };
  ghl_m1_closure closure = { .chi = 1, .P = { { 2 } } };
  ghl_extrinsic_curvature curv = { 0 };
  ghl_m1_sources sources;
  curv.K[0][0] = DBL_MIN / 4;
  for(int i = 0; i < 2; ++i) {
    metric.sqrt_detgamma = i ? 4 : 1;
    ghl_abort_if_error(ghl_m1_compute_geometry_sources(
          &params, &metric, d, d + 1, d + 2, &curv, &rad, &closure, &sources));
    if(sources.S_E != metric.sqrt_detgamma * (DBL_MIN / 2)) {
      fail_test("lost beam pressure source");
    }
  }
  m1_setup_flat_metric(&metric);
  // Within closure roundoff, retain supplied transverse pressure.
  closure.P[1][1] = DBL_EPSILON;
  curv.K[1][1] = 1;
  ghl_abort_if_error(ghl_m1_compute_geometry_sources(
        &params, &metric, d, d + 1, d + 2, &curv, &rad, &closure, &sources));
  ghl_abort_if_error(
        ghl_m1_compute_stress_energy(&params, &metric, &rad, &closure, &stress));
  if(sources.S_E != DBL_EPSILON || stress.T4[2][2] != DBL_EPSILON) {
    fail_test("discarded transverse pressure");
  }
  closure.P[1][1] = 0;
  metric.betaU[1] = DBL_MAX;
  require_error_code(
        ghl_m1_compute_stress_energy(&params, &metric, &rad, &closure, &stress),
        ghl_error_m1_invalid_state, "accepted overflowing shifted beam");

  // The norm is 2 F_x < E, but raising the index gives 4 F_x.
  ghl_initialize_metric(1, 0, 0, 0, 0.25, 0, 0, 1, 0, 1, &metric);
  rad.E = 0.75 * DBL_MAX;
  rad.F[0] = 0.3125 * DBL_MAX;
  closure.P[0][0] = 0;
  closure.P[1][1] = rad.E;
  sources.S_E = 7;
  require_error_code(
        ghl_m1_compute_geometry_sources(
              &params, &metric, d, d + 1, d + 2, &curv, &rad, &closure, &sources),
        ghl_error_m1_invalid_state, "accepted overflowing raised flux");
  if(sources.S_E != 7) {
    fail_test("published invalid geometry source");
  }
}
