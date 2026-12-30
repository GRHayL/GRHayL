#include "../../GRHayL/Radiation/ghl_m1_utils.h"
#include "m1_source_checks.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <string.h>

static void
test_implicit_newton_derivative_fallback(const ghl_m1_parameters *m1_params) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  const ghl_primitive_quantities rest = { .u0 = 1.0 };
  ghl_m1_neutrino_rates rates;
  make_rates(ghl_m1_neutrino_nux, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 0.0, &rates);
  const double flux = DBL_MIN / 16.0;
  const double U_base[4] = { 2.0, flux, 0.0, 0.0 };
  const double U_seed[4] = { 1.25, flux, 0.0, 0.0 };
  const ghl_m1_rad_state seed = { .E = U_seed[0], .F = { flux } };
  const ghl_m1_neutrino_implicit_context context = { .m1_params = m1_params,
                                                     .metric = &metric,
                                                     .prims_frozen = &rest,
                                                     .rates = &rates,
                                                     .use_analytic_jacobian = true };
  ghl_m1_closure closure;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_closure_with_primitives(
              m1_params, &metric, &rest, &seed, &closure),
        ghl_success, "subnormal-flux Newton seed closure", 4291);
  double jacobian[4][4];
  M1_TEST_REQUIRE(
        closure.four_point_compatibility
              && closure.solve_status == ghl_m1_closure_solve_converged
              && !ghl_m1_neutrino_compute_implicit_jacobian_analytic_with_closure(
                    &context, 0.5, U_seed, &closure, jacobian),
        "subnormal flux did not request finite differences for the regular closure",
        4291);
  bool used_closure_fallback = false;
  ghl_m1_newton_diagnostics diagnostics;
  double U_result[4];
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_attempt_EF_newton_step_with_predictor(
              m1_params, &metric, &rest, &rates, 0.5, U_base, U_seed, NULL, U_result,
              &diagnostics, &used_closure_fallback),
        ghl_success, "Newton solve with unusable analytic derivative", 4291);
  M1_TEST_REQUIRE(
        diagnostics.iterations > 0 && !used_closure_fallback,
        "finite differences did not preserve the regular closure", 4291);
  M1_TEST_REQUIRE_CLOSE(
        U_result[0], 2.5 / 1.5, m1_params->newton_tolerance, 0.0,
        "backward-Euler energy using finite differences", 4291);
}

static void test_implicit_kernel_boundaries(
      const ghl_m1_parameters *restrict m1_params,
      m1_test_rng *restrict rng) {
  ghl_metric_quantities metric;
  make_metric(rng, 1.0, &metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_parameters nu_params;
  make_neutrino_parameters(&nu_params);
  ghl_m1_neutrino_rates rates;
  make_rates(ghl_m1_neutrino_nue, 0.10, 0.20, 0.10, 1.0, 2.0, 0.0, 0.0, &rates);
  ghl_m1_neutrino_state state;
  make_state(rng, &metric, &state);
  const double U_base[4] = { state.E, state.F[0], state.F[1], state.F[2] };
  const double U[4] = { state.E, state.F[0], state.F[1], state.F[2] };
  double residual[4] = { 0.0, 0.0, 0.0, 0.0 };

  ghl_m1_rad_state trial = { 0 };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_build_trial_state(NULL, U, &trial), ghl_error_m1_null_pointer,
        "null trial metric", 4200);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_build_trial_state(&metric, NULL, &trial),
        ghl_error_m1_null_pointer, "null trial conservative state", 4201);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_build_trial_state(&metric, U, NULL), ghl_error_m1_null_pointer,
        "null trial output", 4202);
  ghl_metric_quantities bad_metric = metric;
  bad_metric.sqrt_detgamma = 0.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_build_trial_state(&bad_metric, U, &trial),
        ghl_error_m1_invalid_metric, "invalid trial metric", 4203);
  bad_metric = metric;
  bad_metric.sqrt_detgamma = NAN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_build_trial_state(&bad_metric, U, &trial),
        ghl_error_m1_invalid_metric, "nonfinite trial metric", 4203);
  bad_metric = metric;
  bad_metric.sqrt_detgamma = -1.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_build_trial_state(&bad_metric, U, &trial),
        ghl_error_m1_invalid_metric, "negative trial metric", 4203);
  double bad_U[4] = { U[0], U[1], U[2], U[3] };
  bad_U[0] = NAN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_build_trial_state(&metric, bad_U, &trial),
        ghl_error_m1_implicit_admissibility, "nonfinite trial energy", 4204);
  bad_U[0] = U[0];
  bad_U[2] = NAN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_build_trial_state(&metric, bad_U, &trial),
        ghl_error_m1_implicit_admissibility, "nonfinite trial flux", 4205);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_build_trial_state(&metric, U, &trial), ghl_success,
        "valid trial state", 4206);
  M1_TEST_REQUIRE_CLOSE(trial.E, state.E, 0.0, 0.0, "trial energy", 4206);

  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_check_trial_admissibility(NULL, &metric, &trial),
        ghl_error_m1_null_pointer, "null admissibility parameters", 4210);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_check_trial_admissibility(m1_params, NULL, &trial),
        ghl_error_m1_null_pointer, "null admissibility metric", 4211);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_check_trial_admissibility(m1_params, &metric, NULL),
        ghl_error_m1_null_pointer, "null admissibility state", 4212);
  ghl_m1_rad_state inadmissible_trial = trial;
  inadmissible_trial.E = NAN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_check_trial_admissibility(
              m1_params, &metric, &inadmissible_trial),
        ghl_error_m1_implicit_admissibility, "nonfinite trial admissibility state",
        4213);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_check_trial_admissibility(m1_params, &metric, &trial),
        ghl_success, "valid trial admissibility", 4214);

  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_residual_with_base(
              NULL, &metric, &prims, &rates, 0.1, U_base, U, residual),
        ghl_error_m1_null_pointer, "null residual parameters", 4220);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_residual_with_base(
              m1_params, NULL, &prims, &rates, 0.1, U_base, U, residual),
        ghl_error_m1_null_pointer, "null residual metric", 4221);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_residual_with_base(
              m1_params, &metric, NULL, &rates, 0.1, U_base, U, residual),
        ghl_error_m1_null_pointer, "null residual primitives", 4222);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_residual_with_base(
              m1_params, &metric, &prims, NULL, 0.1, U_base, U, residual),
        ghl_error_m1_null_pointer, "null residual rates", 4223);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_residual_with_base(
              m1_params, &metric, &prims, &rates, 0.1, NULL, U, residual),
        ghl_error_m1_null_pointer, "null residual base", 4224);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_residual_with_base(
              m1_params, &metric, &prims, &rates, 0.1, U_base, NULL, residual),
        ghl_error_m1_null_pointer, "null residual trial", 4225);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_residual_with_base(
              m1_params, &metric, &prims, &rates, 0.1, U_base, U, NULL),
        ghl_error_m1_null_pointer, "null residual output", 4226);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_residual_with_base(
              m1_params, &metric, &prims, &rates, NAN, U_base, U, residual),
        ghl_error_m1_invalid_state, "nonfinite residual timestep", 4227);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_residual_with_base(
              m1_params, &bad_metric, &prims, &rates, 0.1, U_base, U, residual),
        ghl_error_m1_invalid_metric, "invalid residual metric", 4228);
  bad_metric = metric;
  bad_metric.lapse = NAN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_residual_with_base(
              m1_params, &bad_metric, &prims, &rates, 0.1, U_base, U, residual),
        ghl_error_m1_invalid_metric, "nonfinite residual lapse", 4228);
  bad_metric = metric;
  bad_metric.lapse = 0.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_residual_with_base(
              m1_params, &bad_metric, &prims, &rates, 0.1, U_base, U, residual),
        ghl_error_m1_invalid_metric, "nonpositive residual lapse", 4228);
  bad_metric = metric;
  bad_metric.lapse = -1.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_residual_with_base(
              m1_params, &bad_metric, &prims, &rates, 0.1, U_base, U, residual),
        ghl_error_m1_invalid_metric, "negative residual lapse", 4228);
  bad_metric = metric;
  bad_metric.sqrt_detgamma = NAN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_residual_with_base(
              m1_params, &bad_metric, &prims, &rates, 0.1, U_base, U, residual),
        ghl_error_m1_invalid_metric, "nonfinite residual volume", 4228);
  bad_metric = metric;
  bad_metric.sqrt_detgamma = -1.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_residual_with_base(
              m1_params, &bad_metric, &prims, &rates, 0.1, U_base, U, residual),
        ghl_error_m1_invalid_metric, "negative residual volume", 4228);
  bad_metric = metric;
  bad_metric.sqrt_detgamma = 0.0;
  double bad_base[4] = { U_base[0], U_base[1], U_base[2], U_base[3] };
  bad_base[0] = NAN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_residual_with_base(
              m1_params, &metric, &prims, &rates, 0.1, bad_base, U, residual),
        ghl_error_m1_invalid_state, "nonfinite residual base", 4229);
  bad_U[0] = NAN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_residual_with_base(
              m1_params, &metric, &prims, &rates, 0.1, U_base, bad_U, residual),
        ghl_error_m1_implicit_admissibility, "nonfinite residual trial", 4230);
  bad_U[0] = U[0];
  ghl_m1_neutrino_rates bad_rates = rates;
  bad_rates.eta_N = -1.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_residual_with_base(
              m1_params, &metric, &prims, &bad_rates, 0.1, U_base, U, residual),
        ghl_error_m1_microphysics_failure, "invalid residual rates", 4232);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_residual_with_base(
              m1_params, &metric, &prims, &rates, 0.0, U_base, U, residual),
        ghl_success, "valid implicit residual", 4233);
  for(int i = 0; i < 4; ++i) {
    M1_TEST_REQUIRE_CLOSE(
          residual[i], 0.0, 0.0, 0.0, "zero-step implicit residual", 4233);
  }

  M1_TEST_REQUIRE_ERROR(
        m1_test_implicit_residual(
              m1_params, &nu_params, NULL, &prims, &rates, &state, 0.1, U, residual),
        ghl_error_m1_null_pointer, "null public residual metric", 4240);
  M1_TEST_REQUIRE_ERROR(
        m1_test_implicit_residual(
              m1_params, &nu_params, &metric, &prims, &rates, NULL, 0.1, U, residual),
        ghl_error_m1_null_pointer, "null public residual input state", 4241);
  bad_metric = metric;
  bad_metric.sqrt_detgamma = 0.0;
  M1_TEST_REQUIRE_ERROR(
        m1_test_implicit_residual(
              m1_params, &nu_params, &bad_metric, &prims, &rates, &state, 0.1, U,
              residual),
        ghl_error_m1_invalid_metric, "invalid public residual determinant", 4242);
  bad_metric = metric;
  bad_metric.sqrt_detgamma = NAN;
  M1_TEST_REQUIRE_ERROR(
        m1_test_implicit_residual(
              m1_params, &nu_params, &bad_metric, &prims, &rates, &state, 0.1, U,
              residual),
        ghl_error_m1_invalid_metric, "nonfinite public residual determinant", 4242);
  bad_metric = metric;
  bad_metric.sqrt_detgamma = -1.0;
  M1_TEST_REQUIRE_ERROR(
        m1_test_implicit_residual(
              m1_params, &nu_params, &bad_metric, &prims, &rates, &state, 0.1, U,
              residual),
        ghl_error_m1_invalid_metric, "negative public residual determinant", 4242);
  M1_TEST_REQUIRE_ERROR(
        m1_test_implicit_residual(
              m1_params, NULL, &metric, &prims, &rates, &state, 0.1, U, residual),
        ghl_error_m1_null_pointer, "null public residual neutrino parameters", 4243);

  double jacobian[4][4] = { { 0.0 } };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_jacobian_with_base(
              NULL, &metric, &prims, &rates, 0.1, U_base, U, residual, jacobian),
        ghl_error_m1_null_pointer, "null Jacobian parameters", 4250);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_jacobian_with_base(
              m1_params, NULL, &prims, &rates, 0.1, U_base, U, residual, jacobian),
        ghl_error_m1_null_pointer, "null Jacobian metric", 4251);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_jacobian_with_base(
              m1_params, &metric, NULL, &rates, 0.1, U_base, U, residual, jacobian),
        ghl_error_m1_null_pointer, "null Jacobian primitives", 4252);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_jacobian_with_base(
              m1_params, &metric, &prims, NULL, 0.1, U_base, U, residual, jacobian),
        ghl_error_m1_null_pointer, "null Jacobian rates", 4253);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_jacobian_with_base(
              m1_params, &metric, &prims, &rates, 0.1, NULL, U, residual, jacobian),
        ghl_error_m1_null_pointer, "null Jacobian base", 4254);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_jacobian_with_base(
              m1_params, &metric, &prims, &rates, 0.1, U_base, NULL, residual, jacobian),
        ghl_error_m1_null_pointer, "null Jacobian trial", 4255);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_jacobian_with_base(
              m1_params, &metric, &prims, &rates, 0.1, U_base, U, NULL, jacobian),
        ghl_error_m1_null_pointer, "null Jacobian residual", 4256);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_jacobian_with_base(
              m1_params, &metric, &prims, &rates, 0.1, U_base, U, residual, NULL),
        ghl_error_m1_null_pointer, "null Jacobian output", 4257);
  bad_base[0] = NAN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_jacobian_with_base(
              m1_params, &metric, &prims, &rates, 0.1, bad_base, U, residual, jacobian),
        ghl_error_m1_invalid_state, "nonfinite Jacobian base", 4258);
  bad_base[0] = U_base[0];
  bad_U[0] = NAN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_jacobian_with_base(
              m1_params, &metric, &prims, &rates, 0.1, U_base, bad_U, residual,
              jacobian),
        ghl_error_m1_invalid_state, "nonfinite Jacobian trial", 4259);
  bad_U[0] = U[0];
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_jacobian_with_base(
              m1_params, &metric, &prims, &rates, 0.0, U_base, U, residual, jacobian),
        ghl_success, "valid implicit Jacobian", 4260);
  for(int i = 0; i < 4; ++i) {
    for(int j = 0; j < 4; ++j) {
      M1_TEST_REQUIRE_CLOSE(
            jacobian[i][j], i == j ? 1.0 : 0.0, 2.0e-8, 2.0e-10,
            "zero-step implicit Jacobian identity", 4260);
    }
  }

  // Put one flux component just inside the realizability cone. The forward FD
  // perturbation crosses the cone, so the documented backward one-sided
  // fallback is selected and still produces a valid Jacobian.
  double near_cone_base[4] = { 1.0, 0.0, 0.0, 0.0 };
  const double permitted_flux = sqrt(1.0 - m1_params->epsilon_c);
  const double near_cone_delta = ghl_m1_compute_fd_delta(
        m1_params, &metric, near_cone_base[1], permitted_flux, near_cone_base[0],
        near_cone_base[0]);
  double near_cone_U[4] = { 1.0, permitted_flux - 0.5 * near_cone_delta, 0.0, 0.0 };
  double forward_cone_U[4] = { near_cone_U[0], near_cone_U[1] + near_cone_delta,
                               near_cone_U[2], near_cone_U[3] };
  double backward_cone_U[4] = { near_cone_U[0], near_cone_U[1] - near_cone_delta,
                                near_cone_U[2], near_cone_U[3] };
  ghl_m1_rad_state forward_cone_state, backward_cone_state;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_build_trial_state(&metric, forward_cone_U, &forward_cone_state),
        ghl_success, "finite forward cone trial", 4261);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_check_trial_admissibility(
              m1_params, &metric, &forward_cone_state),
        ghl_error_m1_implicit_admissibility,
        "configured FD forward perturbation crossed cone", 4261);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_build_trial_state(
              &metric, backward_cone_U, &backward_cone_state),
        ghl_success, "finite backward cone trial", 4261);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_check_trial_admissibility(
              m1_params, &metric, &backward_cone_state),
        ghl_success, "configured FD backward perturbation stayed admissible", 4261);
  double near_cone_residual[4] = { 0.0, 0.0, 0.0, 0.0 };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_residual_with_base(
              m1_params, &metric, &prims, &rates, 0.0, near_cone_base, near_cone_U,
              near_cone_residual),
        ghl_success, "near-cone residual", 4261);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_jacobian_with_base(
              m1_params, &metric, &prims, &rates, 0.0, near_cone_base, near_cone_U,
              near_cone_residual, jacobian),
        ghl_success, "one-sided implicit Jacobian", 4261);
  for(int i = 0; i < 4; ++i) {
    for(int j = 0; j < 4; ++j) {
      M1_TEST_REQUIRE_CLOSE(
            jacobian[i][j], i == j ? 1.0 : 0.0, 2.0e-8, 2.0e-10,
            "one-sided zero-step Jacobian identity", 4261);
    }
  }

  // If the forward FD trial is outside the cone while the backward trial is
  // admissible, an ordinary residual failure in the backward trial is
  // propagated instead of being relabeled as a Jacobian failure.
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_jacobian_with_base(
              m1_params, &metric, &prims, &rates, DBL_MAX, near_cone_base, near_cone_U,
              near_cone_residual, jacobian),
        ghl_error_m1_invalid_state, "backward implicit Jacobian residual failure", 4262);

  // Set both FD trials outside the cone. The forward admissibility error is
  // followed by the backward admissibility error, which is the only route
  // that returns an invalid implicit Jacobian.
  double both_cone_U[4] = { 1.0, permitted_flux + 1.5 * near_cone_delta, 0.0, 0.0 };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_jacobian_with_base(
              m1_params, &metric, &prims, &rates, 0.0, near_cone_base, both_cone_U,
              near_cone_residual, jacobian),
        ghl_error_m1_invalid_implicit_jacobian,
        "two-sided inadmissible implicit Jacobian", 4263);

  M1_TEST_REQUIRE_ERROR(
        m1_test_implicit_jacobian(
              m1_params, &nu_params, NULL, &prims, &rates, &state, 0.1, U, residual,
              jacobian),
        ghl_error_m1_null_pointer, "null public Jacobian metric", 4270);
  M1_TEST_REQUIRE_ERROR(
        m1_test_implicit_jacobian(
              m1_params, &nu_params, &metric, &prims, &rates, NULL, 0.1, U, residual,
              jacobian),
        ghl_error_m1_null_pointer, "null public Jacobian input state", 4271);
  M1_TEST_REQUIRE_ERROR(
        m1_test_implicit_jacobian(
              m1_params, NULL, &metric, &prims, &rates, &state, 0.1, U, residual,
              jacobian),
        ghl_error_m1_null_pointer, "null public Jacobian neutrino parameters", 4272);
  M1_TEST_REQUIRE_ERROR(
        m1_test_implicit_jacobian(
              m1_params, &nu_params, &bad_metric, &prims, &rates, &state, 0.1, U,
              residual, jacobian),
        ghl_error_m1_invalid_metric, "invalid public Jacobian metric", 4273);
  bad_metric = metric;
  bad_metric.sqrt_detgamma = NAN;
  M1_TEST_REQUIRE_ERROR(
        m1_test_implicit_jacobian(
              m1_params, &nu_params, &bad_metric, &prims, &rates, &state, 0.1, U,
              residual, jacobian),
        ghl_error_m1_invalid_metric, "nonfinite public Jacobian metric", 4273);
  bad_metric = metric;
  bad_metric.sqrt_detgamma = -1.0;
  M1_TEST_REQUIRE_ERROR(
        m1_test_implicit_jacobian(
              m1_params, &nu_params, &bad_metric, &prims, &rates, &state, 0.1, U,
              residual, jacobian),
        ghl_error_m1_invalid_metric, "negative public Jacobian metric", 4273);
  // After checking invalid metrics, verify that each function accepts a
  // valid metric and continues the calculation.
  ghl_m1_rad_state valid_trial;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_build_trial_state(&metric, U, &valid_trial), ghl_success,
        "productive trial state", 4273);
  M1_TEST_REQUIRE_ERROR(
        m1_test_implicit_jacobian(
              m1_params, &nu_params, &metric, &prims, &rates, &state, 0.0, U, residual,
              jacobian),
        ghl_success, "productive public Jacobian", 4273);

  // The full homogeneous solver checks its inputs independently of the
  // residual and Jacobian functions above. Test each
  // invalid input separately after the solver initializes its outputs.
  ghl_m1_neutrino_state solver_output = state;
  ghl_m1_neutrino_exchange solver_exchange;
  ghl_m1_implicit_solve_diagnostics solver_diagnostics;
  ghl_m1_neutrino_diagnostics solver_nd;
  ghl_m1_neutrino_diagnostics_initialize(&solver_nd);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_implicit_homogeneous_update(
              m1_params, &nu_params, &metric, &prims, &rates, -0.1, 3.0, &state,
              &solver_output, &solver_exchange, &solver_diagnostics, &solver_nd),
        ghl_error_m1_invalid_state, "negative homogeneous timestep", 4274);
  M1_TEST_REQUIRE(
        memcmp(&solver_output, &state, sizeof(state)) == 0,
        "negative timestep changed homogeneous state", 4274);
  require_zero_exchange(&solver_exchange, "negative homogeneous timestep", 4274);
  M1_TEST_REQUIRE(
        solver_nd.source_failures == 1, "negative timestep was not diagnosed", 4274);

  bad_metric = metric;
  bad_metric.sqrt_detgamma = 0.0;
  ghl_m1_neutrino_diagnostics_initialize(&solver_nd);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_implicit_homogeneous_update(
              m1_params, &nu_params, &bad_metric, &prims, &rates, 0.1, 3.0, &state,
              &solver_output, &solver_exchange, &solver_diagnostics, &solver_nd),
        ghl_error_m1_invalid_metric, "invalid homogeneous metric", 4276);
  M1_TEST_REQUIRE(
        solver_nd.source_failures == 1, "invalid homogeneous metric was not diagnosed",
        4276);
  bad_metric = metric;
  bad_metric.lapse = NAN;
  ghl_m1_neutrino_diagnostics_initialize(&solver_nd);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_implicit_homogeneous_update(
              m1_params, &nu_params, &bad_metric, &prims, &rates, 0.1, 3.0, &state,
              &solver_output, &solver_exchange, &solver_diagnostics, &solver_nd),
        ghl_error_m1_invalid_metric, "nonfinite homogeneous lapse", 4276);
  M1_TEST_REQUIRE(
        solver_nd.source_failures == 1, "nonfinite homogeneous lapse was not diagnosed",
        4276);
  bad_metric = metric;
  bad_metric.lapse = 0.0;
  ghl_m1_neutrino_diagnostics_initialize(&solver_nd);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_implicit_homogeneous_update(
              m1_params, &nu_params, &bad_metric, &prims, &rates, 0.1, 3.0, &state,
              &solver_output, &solver_exchange, &solver_diagnostics, &solver_nd),
        ghl_error_m1_invalid_metric, "nonpositive homogeneous lapse", 4276);
  M1_TEST_REQUIRE(
        solver_nd.source_failures == 1,
        "nonpositive homogeneous lapse was not diagnosed", 4276);
  bad_metric = metric;
  bad_metric.sqrt_detgamma = NAN;
  ghl_m1_neutrino_diagnostics_initialize(&solver_nd);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_implicit_homogeneous_update(
              m1_params, &nu_params, &bad_metric, &prims, &rates, 0.1, 3.0, &state,
              &solver_output, &solver_exchange, &solver_diagnostics, &solver_nd),
        ghl_error_m1_invalid_metric, "nonfinite homogeneous volume", 4276);
  M1_TEST_REQUIRE(
        solver_nd.source_failures == 1, "nonfinite homogeneous volume was not diagnosed",
        4276);
  bad_metric = metric;
  bad_metric.sqrt_detgamma = -1.0;
  ghl_m1_neutrino_diagnostics_initialize(&solver_nd);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_implicit_homogeneous_update(
              m1_params, &nu_params, &bad_metric, &prims, &rates, 0.1, 3.0, &state,
              &solver_output, &solver_exchange, &solver_diagnostics, &solver_nd),
        ghl_error_m1_invalid_metric, "negative homogeneous volume", 4276);
  M1_TEST_REQUIRE(
        solver_nd.source_failures == 1, "negative homogeneous volume was not diagnosed",
        4276);

  // solve_diagnostics is a required output: a hard failure must leave a
  // defined "no implicit solve" record rather than the caller's prior bytes.
  // Poison the struct first so an untouched buffer is detectable.
  {
    ghl_m1_implicit_solve_diagnostics poisoned = { .newton_iterations = 1234,
                                                   .line_search_backtracks = 5678,
                                                   .fallback_substeps = 91,
                                                   .used_fallback_substepping = true,
                                                   .residual_max_norm = -3.5,
                                                   .residual_scaled_norm = -7.25,
                                                   .solution_path_flags = 0xfeedu };
    ghl_m1_neutrino_diagnostics_initialize(&solver_nd);
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_solve_neutrino_implicit_homogeneous_update(
                m1_params, &nu_params, &bad_metric, &prims, &rates, 0.1, 3.0, &state,
                &solver_output, &solver_exchange, &poisoned, &solver_nd),
          ghl_error_m1_invalid_metric, "poisoned solve diagnostics hard failure", 4277);
    M1_TEST_REQUIRE(
          poisoned.newton_iterations == 0 && poisoned.line_search_backtracks == 0
                && poisoned.fallback_substeps == 1 && !poisoned.used_fallback_substepping
                && poisoned.residual_max_norm == INFINITY
                && poisoned.residual_scaled_norm == INFINITY
                && poisoned.solution_path_flags == 0u,
          "hard failure left solve diagnostics uninitialized", 4277);
  }

  bad_metric = metric;
  bad_metric.lapse = DBL_MAX;
  ghl_m1_neutrino_diagnostics_initialize(&solver_nd);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_implicit_homogeneous_update(
              m1_params, &nu_params, &bad_metric, &prims, &rates, DBL_MAX, 3.0, &state,
              &solver_output, &solver_exchange, &solver_diagnostics, &solver_nd),
        ghl_error_m1_invalid_state, "overflowed homogeneous dt alpha", 4277);
  M1_TEST_REQUIRE(
        solver_nd.source_failures == 1,
        "overflowed homogeneous dt alpha was not diagnosed", 4277);

  ghl_m1_neutrino_state bad_solver_state = state;
  bad_solver_state.N = NAN;
  ghl_m1_neutrino_diagnostics_initialize(&solver_nd);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_implicit_homogeneous_update(
              m1_params, &nu_params, &metric, &prims, &rates, 0.1, 3.0,
              &bad_solver_state, &solver_output, &solver_exchange, &solver_diagnostics,
              &solver_nd),
        ghl_error_m1_invalid_state, "nonfinite homogeneous number", 4278);
  bad_solver_state = state;
  bad_solver_state.F[0] = NAN;
  ghl_m1_neutrino_diagnostics_initialize(&solver_nd);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_implicit_homogeneous_update(
              m1_params, &nu_params, &metric, &prims, &rates, 0.1, 3.0,
              &bad_solver_state, &solver_output, &solver_exchange, &solver_diagnostics,
              &solver_nd),
        ghl_error_m1_invalid_state, "nonfinite homogeneous flux", 4279);

  ghl_m1_neutrino_rates bad_solver_rates = rates;
  bad_solver_rates.eta_N = -DBL_MIN;
  ghl_m1_neutrino_diagnostics_initialize(&solver_nd);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_implicit_homogeneous_update(
              m1_params, &nu_params, &metric, &prims, &bad_solver_rates, 0.1, 3.0,
              &state, &solver_output, &solver_exchange, &solver_diagnostics, &solver_nd),
        ghl_error_m1_microphysics_failure, "invalid homogeneous rates", 4289);

  /*
   * Even with valid, finite rates, the interaction source can be
   * unrepresentable at the trial state. The solver must report that
   * ordinary non-retryable error immediately rather than treating it as an
   * admissible substep failure.
   */
  ghl_m1_neutrino_rates nonretryable_rates = rates;
  nonretryable_rates.n_eq = 1.0;
  nonretryable_rates.J_eq = 1.0;
  nonretryable_rates.mean_energy = 1.0;
  nonretryable_rates.eta_E = DBL_MAX;
  nonretryable_rates.kappa_a_E = DBL_MAX;
  nonretryable_rates.kappa_s = 0.0;
  nonretryable_rates.kappa_tr = DBL_MAX;
  const ghl_m1_neutrino_state nonretryable_state
        = { .N = 1.0, .E = 3.0, .F = { 0.5, 0.0, 0.0 } };
  ghl_m1_neutrino_diagnostics_initialize(&solver_nd);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_implicit_homogeneous_update(
              m1_params, &nu_params, &metric, &prims, &nonretryable_rates, 0.1, 3.0,
              &nonretryable_state, &solver_output, &solver_exchange, &solver_diagnostics,
              &solver_nd),
        ghl_error_m1_invalid_state, "non-retryable homogeneous residual failure", 4290);
  M1_TEST_REQUIRE(
        solver_nd.source_failures == 1,
        "non-retryable homogeneous failure was not diagnosed", 4290);

  ghl_m1_newton_diagnostics newton_diagnostics;
  bool closure_fallback = false;
  double U_out[4] = { 0.0, 0.0, 0.0, 0.0 };
  // The predictor uses the frozen primitive-aware closure. If that closure
  // fails, Newton iteration must restart at U_in and let the
  // residual path report the same hard error.
  ghl_primitive_quantities bad_prims = prims;
  bad_prims.vU[0] = NAN;
  bool predictor_fallback = false;
  const double predictor_U_in[4] = { 1.0, 0.0, 0.0, 0.0 };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_attempt_EF_newton_step(
              m1_params, &metric, &bad_prims, &rates, 0.1, predictor_U_in, U_out,
              &newton_diagnostics, &predictor_fallback),
        ghl_error_m1_invalid_state, "Newton predictor error reset", 4273);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_attempt_EF_newton_step(
              NULL, &metric, &prims, &rates, 0.1, U_base, U_out, &newton_diagnostics,
              &closure_fallback),
        ghl_error_m1_null_pointer, "null Newton parameters", 4280);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_attempt_EF_newton_step(
              m1_params, NULL, &prims, &rates, 0.1, U_base, U_out, &newton_diagnostics,
              &closure_fallback),
        ghl_error_m1_null_pointer, "null Newton metric", 4281);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_attempt_EF_newton_step(
              m1_params, &metric, NULL, &rates, 0.1, U_base, U_out, &newton_diagnostics,
              &closure_fallback),
        ghl_error_m1_null_pointer, "null Newton primitives", 4282);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_attempt_EF_newton_step(
              m1_params, &metric, &prims, NULL, 0.1, U_base, U_out, &newton_diagnostics,
              &closure_fallback),
        ghl_error_m1_null_pointer, "null Newton rates", 4283);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_attempt_EF_newton_step(
              m1_params, &metric, &prims, &rates, 0.1, NULL, U_out, &newton_diagnostics,
              &closure_fallback),
        ghl_error_m1_null_pointer, "null Newton input", 4284);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_attempt_EF_newton_step(
              m1_params, &metric, &prims, &rates, 0.1, U_base, NULL, &newton_diagnostics,
              &closure_fallback),
        ghl_error_m1_null_pointer, "null Newton output", 4285);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_attempt_EF_newton_step(
              m1_params, &metric, &prims, &rates, 0.1, U_base, U_out, NULL,
              &closure_fallback),
        ghl_error_m1_null_pointer, "null Newton diagnostics", 4286);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_attempt_EF_newton_step(
              m1_params, &metric, &prims, &rates, 0.1, U_base, U_out,
              &newton_diagnostics, NULL),
        ghl_error_m1_null_pointer, "null Newton fallback flag", 4287);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_attempt_EF_newton_step(
              m1_params, &metric, &prims, &rates, 0.0, U_base, U_out,
              &newton_diagnostics, &closure_fallback),
        ghl_success, "valid Newton substep", 4288);
  for(int i = 0; i < 4; ++i) {
    M1_TEST_REQUIRE_CLOSE(
          U_out[i], U_base[i], 0.0, 0.0, "zero-step Newton identity", 4288);
  }

  ghl_m1_neutrino_diagnostics mean_diagnostics;
  ghl_m1_neutrino_diagnostics_initialize(&mean_diagnostics);
  ghl_m1_neutrino_state mean_state = state;
  mean_state.N = 2.0;
  ghl_m1_neutrino_current mean_current = { 0 };
  mean_current.J = 2.0;
  mean_current.Gamma_N = 2.0;
  ghl_m1_neutrino_populate_mean_energy_diagnostics(
        &mean_state, &mean_current, &nu_params, &rates, &mean_diagnostics);
  M1_TEST_REQUIRE_CLOSE(
        mean_diagnostics.mean_energy_diag, 2.0, 0.0, 0.0, "mean-energy diagnostic",
        4290);
  M1_TEST_REQUIRE(
        mean_diagnostics.mean_energy_diag_invalid == 0
              && mean_diagnostics.mean_energy_consistent
              && mean_diagnostics.Jeq_over_neq_consistent,
        "consistent mean-energy diagnostic was not recorded", 4290);
  mean_diagnostics.mean_energy_diag = 9.0;
  ghl_m1_neutrino_populate_mean_energy_diagnostics(
        NULL, &mean_current, &nu_params, &rates, &mean_diagnostics);
  M1_TEST_REQUIRE_CLOSE(
        mean_diagnostics.mean_energy_diag, 9.0, 0.0, 0.0, "null mean-energy call", 4291);
  ghl_m1_neutrino_state invalid_mean_state = mean_state;
  invalid_mean_state.N = nu_params.N_floor;
  ghl_m1_neutrino_populate_mean_energy_diagnostics(
        &invalid_mean_state, &mean_current, &nu_params, &rates, &mean_diagnostics);
  M1_TEST_REQUIRE(
        mean_diagnostics.mean_energy_diag_invalid == 1,
        "floor mean-energy diagnostic was not invalidated", 4292);
  invalid_mean_state = mean_state;
  mean_current.J = NAN;
  ghl_m1_neutrino_populate_mean_energy_diagnostics(
        &invalid_mean_state, &mean_current, &nu_params, &rates, &mean_diagnostics);
  M1_TEST_REQUIRE(
        mean_diagnostics.mean_energy_diag_invalid == 1,
        "nonfinite current mean-energy diagnostic was accepted", 4293);
  mean_current.J = 2.0;
  rates.mean_energy = NAN;
  ghl_m1_neutrino_populate_mean_energy_diagnostics(
        &mean_state, &mean_current, &nu_params, &rates, &mean_diagnostics);
  M1_TEST_REQUIRE(
        mean_diagnostics.mean_energy_diag_invalid == 0
              && !mean_diagnostics.mean_energy_consistent,
        "invalid provider mean-energy diagnostic was mishandled", 4294);
  rates.mean_energy = 2.0;
  rates.n_eq = 0.0;
  rates.J_eq = 0.0;
  ghl_m1_neutrino_populate_mean_energy_diagnostics(
        &mean_state, &mean_current, &nu_params, &rates, &mean_diagnostics);
  M1_TEST_REQUIRE(
        !mean_diagnostics.Jeq_over_neq_consistent,
        "zero equilibrium target produced a ratio diagnostic", 4295);
  mean_current.J = DBL_MAX;
  mean_current.Gamma_N = DBL_MAX;
  ghl_m1_neutrino_populate_mean_energy_diagnostics(
        &mean_state, &mean_current, &nu_params, &rates, &mean_diagnostics);
  M1_TEST_REQUIRE(
        mean_diagnostics.mean_energy_diag_invalid == 1,
        "overflowed mean-energy ratio was accepted", 4296);
}

static void
test_endpoint_failure_transactions(const ghl_m1_parameters *restrict m1_params) {
  m1_test_rng rng = { .state = UINT64_C(0x454e44605f494e54) };
  ghl_metric_quantities metric;
  make_metric(&rng, 1.0, &metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_parameters nu_params;
  make_neutrino_parameters(&nu_params);
  const ghl_m1_neutrino_state input = { .N = 1.0, .E = 1.0 };

  // Transparent E/F isolates the finite number endpoint from a genuinely
  // overflowing exchange normalization. An absorbing E/F endpoint isolates
  // the current-floor check.
  const double number_opacity[] = { DBL_MAX, 1.0, 0.0 };
  const double energy_opacity[] = { 0.0, 0.0, 1.0 };
  const double equilibrium_number[] = { 1.0, 16.0, 0.1 };
  const double timestep[] = { 2.0, 1.0, 1.0 };
  const double baryon_number[] = { 1.0, DBL_MIN, 1.0 };
  for(int scenario = 0; scenario < 3; ++scenario) {
    ghl_m1_neutrino_rates rates;
    make_rates(
          ghl_m1_neutrino_nue, number_opacity[scenario], energy_opacity[scenario], 0.0,
          equilibrium_number[scenario], 1.0, 0.0, 0.0, &rates);
    ghl_m1_neutrino_parameters endpoint_params = nu_params;
    // The third endpoint has J=0.55, below the configured current floor,
    // although the input J=1 is valid and the E/F solve converges.
    if(scenario == 2) {
      endpoint_params.J_floor = 0.9;
    }
    ghl_m1_neutrino_state output = { .N = -1.0, .E = -2.0 };
    ghl_m1_neutrino_exchange exchange = { .dN_rad_total = -3.0 };
    ghl_m1_implicit_solve_diagnostics solve_diagnostics;
    ghl_m1_initialize_implicit_solve_diagnostics(&solve_diagnostics);
    ghl_m1_neutrino_diagnostics nd;
    ghl_m1_neutrino_diagnostics_initialize(&nd);
    const ghl_error_codes_t endpoint_error
          = ghl_m1_solve_neutrino_implicit_homogeneous_update(
                m1_params, &endpoint_params, &metric, &prims, &rates, timestep[scenario],
                baryon_number[scenario], &input, &output, &exchange, &solve_diagnostics,
                &nd);
    if(scenario == 0) {
      M1_TEST_REQUIRE_ERROR(
            endpoint_error, ghl_success, "finite implicit number endpoint", 4600);
      M1_TEST_REQUIRE_CLOSE(output.N, 1.0, 2.0e-15, 0.0, "finite implicit number", 4600);
      M1_TEST_REQUIRE_CLOSE(
            output.E, input.E, 2.0e-15, 0.0, "transparent implicit energy", 4600);
      require_zero_exchange(&exchange, "finite endpoint exchange", 4600);
      M1_TEST_REQUIRE(
            nd.source_failures == 0 && nd.source_converged == 1,
            "finite endpoint diagnostics", 4600);
      continue;
    }
    M1_TEST_REQUIRE_ERROR(
          endpoint_error, ghl_error_m1_invalid_state, "implicit endpoint rejection",
          4600 + scenario);
    M1_TEST_REQUIRE(
          memcmp(&input, &output, sizeof(input)) == 0, "endpoint failure changed state",
          4600 + scenario);
    require_zero_exchange(&exchange, "endpoint failure exchange", 4600 + scenario);
    M1_TEST_REQUIRE(
          nd.source_failures == 1 && nd.source_converged == 0,
          "endpoint failure diagnostics", 4600 + scenario);
  }

  // E/F stays transparent, so Newton converges before the number endpoint
  // overflows. A late number failure must withdraw the converged E/F state.
  ghl_m1_neutrino_rates overflowing_number_rates;
  make_rates(
        ghl_m1_neutrino_nux, DBL_MIN, 0.0, 0.0, DBL_MAX, DBL_MIN, 0.0, 0.0,
        &overflowing_number_rates);
  ghl_primitive_quantities moving_prims = prims;
  moving_prims.vU[0] = 0.9 / sqrt(metric.gammaDD[0][0]);
  moving_prims.u0 = 1.0 / sqrt(1.0 - 0.9 * 0.9);
  ghl_m1_neutrino_state moving_input = input;
  moving_input.F[0] = 0.945 / sqrt(metric.gammaDD[0][0]);
  ghl_m1_neutrino_state overflow_output = { .N = -1.0, .E = -2.0 };
  ghl_m1_neutrino_exchange overflow_exchange = { .dN_rad_total = -3.0 };
  ghl_m1_implicit_solve_diagnostics overflow_solve_diagnostics;
  ghl_m1_neutrino_diagnostics overflow_nd;
  ghl_m1_neutrino_diagnostics_initialize(&overflow_nd);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_implicit_homogeneous_update(
              m1_params, &nu_params, &metric, &moving_prims, &overflowing_number_rates,
              DBL_MAX, 1.0, &moving_input, &overflow_output, &overflow_exchange,
              &overflow_solve_diagnostics, &overflow_nd),
        ghl_error_m1_invalid_state, "late implicit number overflow", 4603);
  M1_TEST_REQUIRE(
        memcmp(&moving_input, &overflow_output, sizeof(moving_input)) == 0
              && overflow_nd.source_failures == 1,
        "late number overflow published a partial state", 4603);
  require_zero_exchange(&overflow_exchange, "late number overflow exchange", 4603);

  // Thermalized number projection can change N without a charged-current
  // source. Its optional signed-total Ye policy must still reject overflow
  // and withdraw the otherwise valid candidate.
  ghl_m1_neutrino_source_options options = branched_options();
  options.thermalized_number_threshold = 0.0;
  options.ye_policy = ghl_m1_neutrino_ye_from_signed_total_number;
  ghl_m1_neutrino_rates projection_rates;
  make_rates(
        ghl_m1_neutrino_nue, 0.0, 0.0, 0.0, 1.0, 1.0 / 16.0, 0.0, 0.0,
        &projection_rates);
  ghl_m1_neutrino_state projected_output;
  ghl_m1_neutrino_exchange projected_exchange;
  ghl_m1_neutrino_source_diagnostics projected_diagnostics;
  ghl_m1_neutrino_diagnostics projected_nd;
  ghl_m1_neutrino_diagnostics_initialize(&projected_nd);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              &options, m1_params, &nu_params, &metric, &prims, &projection_rates,
              &input, &input, 0.0, DBL_MIN, &projected_output, &projected_exchange,
              &projected_diagnostics, &projected_nd),
        ghl_error_m1_invalid_state, "signed projected-number overflow", 4603);
  M1_TEST_REQUIRE(
        memcmp(&projected_output, &input, sizeof(input)) == 0,
        "signed-number rejection changed state", 4603);
  require_zero_exchange(&projected_exchange, "signed-number rejection exchange", 4603);
  M1_TEST_REQUIRE(
        projected_nd.source_failures == 1, "signed-number rejection diagnostics", 4603);

  // Pair updates cannot silently insert unpaired particles through the
  // independent stage's number-floor repair. Rejection is atomic for both
  // species, including the caller's diagnostic budgets.
  ghl_m1_neutrino_parameters pair_params[2] = { nu_params, nu_params };
  ghl_m1_neutrino_rates pair_rates[2];
  const ghl_m1_neutrino_state pair_input[2] = { input, input };
  ghl_m1_neutrino_state pair_output[2];
  ghl_m1_neutrino_exchange pair_exchange[2];
  ghl_m1_neutrino_source_diagnostics diagnostics[2];
  ghl_m1_neutrino_diagnostics nd[2];
  for(int species = 0; species < 2; ++species) {
    pair_params[species].N_floor = 0.9;
    make_rates(
          species == 0 ? ghl_m1_neutrino_nue : ghl_m1_neutrino_anue, 1.0, 0.0, 0.0, 0.1,
          1.0, 0.01, 0.0, &pair_rates[species]);
    ghl_m1_neutrino_diagnostics_initialize(&nd[species]);
  }
  const ghl_m1_neutrino_diagnostics before_nd[2] = { nd[0], nd[1] };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, pair_params, &metric, &prims, pair_rates, pair_input,
              pair_input, 1.0, 1.0, pair_output, pair_exchange, diagnostics, nd),
        ghl_error_m1_invalid_state, "pair independent number-floor rejection", 4604);
  for(int species = 0; species < 2; ++species) {
    M1_TEST_REQUIRE(
          memcmp(&pair_output[species], &input, sizeof(input)) == 0,
          "pair floor rejection changed state", 4604);
    require_zero_exchange(
          &pair_exchange[species], "pair floor rejection exchange", 4604);
    ghl_m1_neutrino_diagnostics expected_nd = before_nd[species];
    expected_nd.source_failures++;
    M1_TEST_REQUIRE(
          memcmp(&nd[species], &expected_nd, sizeof(nd[species])) == 0,
          "pair floor rejection diagnostics were not isolated", 4604);
  }

  const ghl_m1_neutrino_diagnostics before_energy_overflow[2] = { nd[0], nd[1] };

  // Each pair emissivity is finite and valid, but their energy sum is not
  // representable. This is a hard error, not retry exhaustion.
  for(int species = 0; species < 2; ++species) {
    pair_params[species] = nu_params;
    make_rates(
          species == 0 ? ghl_m1_neutrino_nue : ghl_m1_neutrino_anue, 0.0, 0.0, 0.0, 1.0,
          1.0, 0.01, DBL_MAX, &pair_rates[species]);
  }
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, pair_params, &metric, &prims, pair_rates, pair_input,
              pair_input, 1.0, 1.0, pair_output, pair_exchange, diagnostics, nd),
        ghl_error_m1_invalid_state, "pair energy-rate overflow", 4605);
  for(int species = 0; species < 2; ++species) {
    M1_TEST_REQUIRE(
          memcmp(&pair_output[species], &input, sizeof(input)) == 0,
          "pair rate overflow changed state", 4605);
    require_zero_exchange(&pair_exchange[species], "pair rate overflow exchange", 4605);
    ghl_m1_neutrino_diagnostics expected_nd = before_energy_overflow[species];
    expected_nd.source_failures++;
    M1_TEST_REQUIRE(
          !diagnostics[species].terminal_no_update
                && memcmp(&nd[species], &expected_nd, sizeof(nd[species])) == 0,
          "pair rate overflow diagnostics were not isolated", 4605);
  }

  const ghl_m1_neutrino_diagnostics before_number_overflow[2] = { nd[0], nd[1] };

  // Finite plasmon and bremsstrahlung coefficients can overflow their shared
  // number-emission sum. Both species must retain their source bases.
  for(int species = 0; species < 2; ++species) {
    make_rates(
          species == 0 ? ghl_m1_neutrino_nue : ghl_m1_neutrino_anue, 0.0, 0.0, 0.0, 1.0,
          1.0, DBL_MAX, 0.0, &pair_rates[species]);
    pair_rates[species].eta_N_pair[ghl_m1_neutrino_pair_process_pair] = 0.0;
  }
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, pair_params, &metric, &prims, pair_rates, pair_input,
              pair_input, 1.0, 1.0, pair_output, pair_exchange, diagnostics, nd),
        ghl_error_m1_microphysics_failure, "pair number-rate overflow", 4606);
  for(int species = 0; species < 2; ++species) {
    M1_TEST_REQUIRE(
          memcmp(&pair_output[species], &input, sizeof(input)) == 0,
          "pair number overflow changed state", 4606);
    require_zero_exchange(
          &pair_exchange[species], "pair number overflow exchange", 4606);
    ghl_m1_neutrino_diagnostics expected_nd = before_number_overflow[species];
    expected_nd.source_failures++;
    M1_TEST_REQUIRE(
          !diagnostics[species].terminal_no_update
                && memcmp(&nd[species], &expected_nd, sizeof(nd[species])) == 0,
          "pair number overflow diagnostics were not isolated", 4606);
  }
}

void check_implicit_solver(const ghl_m1_parameters *m1_params, m1_test_rng *rng) {
  test_implicit_kernel_boundaries(m1_params, rng);
  ghl_m1_parameters legacy = *m1_params;
  legacy.comoving_minerbo = false;
  test_implicit_newton_derivative_fallback(&legacy);
  test_endpoint_failure_transactions(m1_params);
}
