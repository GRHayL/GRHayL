#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_implicit.h"
#include "../GRHayL/Radiation/ghl_m1_utils.h"
#include "ghl_m1.h"
#include "m1_helpers/m1_neutrino_helpers.h"

#include <float.h>
#include <math.h>
#include <string.h>

/*
 * Check the finite-difference step in the implicit neutrino Jacobian.
 * For E much larger than E_floor and one or more zero flux components,
 * use the energy scale to perturb both E and F_i.
 */

static bool check_observer_contract;
typedef struct {
  int completed;
  int backtracks;
  ghl_error_codes_t result;
} completion_record;

static void check_completion_event(
      void *context,
      const ghl_m1_solver_stage_t stage,
      const ghl_error_codes_t status,
      const double U[4],
      const double residual[4],
      const ghl_m1_newton_diagnostics *diagnostics) {
  (void)residual;
  completion_record *record = context;
  M1_TEST_REQUIRE(U != NULL, "observer lost current iterate", 780);
  if(stage == ghl_m1_solver_stage_completed_solve) {
    record->completed++;
    record->result = status;
    record->backtracks = diagnostics == NULL ? 0 : diagnostics->backtracks;
  }
}

static ghl_error_codes_t checked_newton_with_initial_guess(
      const ghl_m1_parameters *params,
      const ghl_metric_quantities *metric,
      const ghl_m1_newton_callbacks *callbacks,
      const void *context,
      const double base[4],
      const double initial[4],
      double output[4],
      ghl_m1_newton_diagnostics *diagnostics) {
  completion_record record = { 0 };
  ghl_m1_newton_callbacks observed;
  const bool instrument
        = check_observer_contract && callbacks != NULL && callbacks->observer == NULL;
  if(instrument) {
    observed = *callbacks;
    observed.observer = check_completion_event;
    observed.observer_context = &record;
    callbacks = &observed;
  }
  const ghl_error_codes_t result = ghl_m1_newton_solve_4d_with_initial_guess(
        params, metric, callbacks, context, base, initial, output, diagnostics);
  if(instrument && params && metric && callbacks->residual && callbacks->jacobian && base
     && initial && output) {
    M1_TEST_REQUIRE(
          record.completed == 1 && record.result == result,
          "observer completion disagrees with solver result", 780);
  }
  return result;
}

static ghl_error_codes_t checked_newton(
      const ghl_m1_parameters *params,
      const ghl_metric_quantities *metric,
      const ghl_m1_newton_callbacks *callbacks,
      const void *context,
      const double base[4],
      double output[4],
      ghl_m1_newton_diagnostics *diagnostics) {
  if(!check_observer_contract) {
    return ghl_m1_newton_solve_4d(
          params, metric, callbacks, context, base, output, diagnostics);
  }
  return checked_newton_with_initial_guess(
        params, metric, callbacks, context, base, base, output, diagnostics);
}

static void
make_jacobian_rates(const double target_scale, ghl_m1_neutrino_rates *restrict rates) {
  *rates = (ghl_m1_neutrino_rates){ 0 };
  rates->species = ghl_m1_neutrino_nux;
  rates->kappa_a_N = 1.0;
  rates->kappa_a_E = 1.0;
  rates->kappa_s = 1.0;
  rates->kappa_tr = 2.0;
  rates->n_eq = target_scale;
  rates->mean_energy = 1.0;
  rates->J_eq = target_scale;
  rates->eta_N = target_scale;
  rates->eta_E = target_scale;
  rates->lepton_weight = 0.0;
}

static void make_trigger_state(
      const double scale,
      const bool full_zero_flux,
      ghl_m1_neutrino_state *restrict state) {
  *state = (ghl_m1_neutrino_state){
    .N = scale, .E = scale, .F = { full_zero_flux ? 0.0 : 0.1 * scale, 0.0, 0.0 }
  };
}

static double coupled_fd_delta(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const double U_base[4],
      const double U[4]) {
  const double floor_scale = metric->sqrt_detgamma * m1_params->E_floor;
  const double energy_scale = fmax(fmax(fabs(U[0]), fabs(U_base[0])), floor_scale);
  return m1_params->fd_epsilon_rel * energy_scale
         + m1_params->fd_epsilon_abs * floor_scale;
}

static void compute_residual(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_rates *restrict rates,
      const ghl_m1_neutrino_state *restrict state_in,
      const double dt,
      const double U[4],
      double residual[4],
      const int case_index) {
  const ghl_error_codes_t error = m1_test_implicit_residual(
        m1_params, nu_params, metric, prims, rates, state_in, dt, U, residual);
  M1_TEST_REQUIRE_ERROR(error, ghl_success, "implicit residual", case_index);
}

static void compute_jacobian(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_rates *restrict rates,
      const ghl_m1_neutrino_state *restrict state_in,
      const double dt,
      const double U[4],
      const double residual[4],
      double jacobian[4][4],
      const int case_index) {
  const ghl_error_codes_t error = m1_test_implicit_jacobian(
        m1_params, nu_params, metric, prims, rates, state_in, dt, U, residual, jacobian);
  M1_TEST_REQUIRE_ERROR(error, ghl_success, "implicit Jacobian", case_index);
}

static void check_jacobian_against_independent_difference(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_rates *restrict rates,
      const ghl_m1_neutrino_state *restrict state_in,
      const double dt,
      const int column,
      const bool expect_one_sided,
      const int case_index) {
  double U_base[4];
  m1_test_densitize(metric, state_in, U_base);
  const double U[4] = { U_base[0], U_base[1], U_base[2], U_base[3] };
  double residual_0[4];
  compute_residual(
        m1_params, nu_params, metric, prims, rates, state_in, dt, U, residual_0,
        case_index);

  double jacobian[4][4] = { { 0.0 } };
  compute_jacobian(
        m1_params, nu_params, metric, prims, rates, state_in, dt, U, residual_0,
        jacobian, case_index);

  const double delta = coupled_fd_delta(m1_params, metric, U_base, U);
  M1_TEST_REQUIRE(
        isfinite(delta) && delta > 0.0, "coupled finite-difference step is invalid",
        case_index);

  double U_perturbed[4] = { U[0], U[1], U[2], U[3] };
  U_perturbed[column] += delta;
  double residual_perturbed[4] = { 0.0, 0.0, 0.0, 0.0 };
  ghl_error_codes_t error = m1_test_implicit_residual(
        m1_params, nu_params, metric, prims, rates, state_in, dt, U_perturbed,
        residual_perturbed);

  double used_delta = delta;
  if(expect_one_sided) {
    M1_TEST_REQUIRE_ERROR(
          error, ghl_error_m1_implicit_admissibility, "forward boundary residual",
          case_index);
    U_perturbed[column] = U[column] - delta;
    compute_residual(
          m1_params, nu_params, metric, prims, rates, state_in, dt, U_perturbed,
          residual_perturbed, case_index);
    used_delta = -delta;

    const ghl_m1_neutrino_implicit_context context = {
      .m1_params = m1_params, .metric = metric, .prims_frozen = prims, .rates = rates
    };
    double validated_jacobian[4][4] = { { 0.0 } };
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_neutrino_compute_implicit_jacobian_validated(
                &context, dt, U_base, U, residual_0, validated_jacobian),
          ghl_success, "validated one-sided implicit Jacobian", case_index);
    for(int row = 0; row < 4; ++row) {
      for(int component = 0; component < 4; ++component) {
        M1_TEST_REQUIRE_CLOSE(
              validated_jacobian[row][component], jacobian[row][component], 0.0, 0.0,
              "checked/validated one-sided Jacobian", case_index);
      }
    }
  }
  else {
    M1_TEST_REQUIRE_ERROR(error, ghl_success, "forward interior residual", case_index);
  }

  const double independent_derivative
        = (residual_perturbed[column] - residual_0[column]) / used_delta;
  M1_TEST_REQUIRE(
        isfinite(independent_derivative) && fabs(independent_derivative) > 1.0e-6,
        "independent transverse derivative is not resolvable", case_index);
  M1_TEST_REQUIRE(
        isfinite(jacobian[column][column]) && fabs(jacobian[column][column]) > 1.0e-6,
        "Jacobian transverse column is zero or nonfinite", case_index);
  M1_TEST_REQUIRE_CLOSE(
        jacobian[column][column], independent_derivative, 2.0e-8, 2.0e-10,
        "transverse Jacobian derivative", case_index);

  if(!expect_one_sided) {
    M1_TEST_REQUIRE(
          fabs(jacobian[column][column] - 1.0) > 1.0e-3,
          "transverse source derivative was not retained", case_index);
  }
}

static void check_centered_full_fy_column(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_rates *restrict rates,
      const ghl_m1_neutrino_state *restrict state_in) {
  double U_base[4];
  m1_test_densitize(metric, state_in, U_base);
  const double U[4] = { U_base[0], U_base[1], U_base[2], U_base[3] };
  double residual_0[4];
  compute_residual(
        m1_params, nu_params, metric, prims, rates, state_in, 1.0, U, residual_0, 120);
  double jacobian[4][4] = { { 0.0 } };
  compute_jacobian(
        m1_params, nu_params, metric, prims, rates, state_in, 1.0, U, residual_0,
        jacobian, 120);

  const double energy_scale = fmax(fabs(U[0]), fabs(U_base[0]));
  const double step_factors[2] = { 1.0e-6, 1.0e-7 };
  double centered_columns[2][4] = { { 0.0 } };
  for(int step_index = 0; step_index < 2; ++step_index) {
    const double half_step = step_factors[step_index] * energy_scale;
    double U_plus[4] = { U[0], U[1], U[2], U[3] };
    double U_minus[4] = { U[0], U[1], U[2], U[3] };
    U_plus[2] += half_step;
    U_minus[2] -= half_step;
    double residual_plus[4];
    double residual_minus[4];
    compute_residual(
          m1_params, nu_params, metric, prims, rates, state_in, 1.0, U_plus,
          residual_plus, 121 + step_index * 10);
    compute_residual(
          m1_params, nu_params, metric, prims, rates, state_in, 1.0, U_minus,
          residual_minus, 122 + step_index * 10);
    for(int row = 0; row < 4; ++row) {
      centered_columns[step_index][row]
            = (residual_plus[row] - residual_minus[row]) / (2.0 * half_step);
      M1_TEST_REQUIRE(
            isfinite(centered_columns[step_index][row]),
            "centered transverse derivative is nonfinite", 123 + step_index * 10);
      M1_TEST_REQUIRE_CLOSE(
            jacobian[row][2], centered_columns[step_index][row], 5.0e-5,
            step_index == 0 ? 2.0e-5 : 3.0e-6, "full transverse Jacobian column",
            124 + step_index * 10 + row);
    }
  }

  for(int row = 0; row < 4; ++row) {
    M1_TEST_REQUIRE_CLOSE(
          centered_columns[0][row], centered_columns[1][row], 5.0e-5, 2.0e-5,
          "independent centered transverse columns", 145 + row);
  }
  M1_TEST_REQUIRE(
        fabs(centered_columns[0][2]) > 1.0e-6,
        "centered transverse derivative is not resolvable", 150);
}

static void check_full_zero_flux_columns(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_rates *restrict rates,
      const ghl_m1_neutrino_state *restrict state_in,
      const double dt) {
  double U_base[4];
  m1_test_densitize(metric, state_in, U_base);
  const double U[4] = { U_base[0], U_base[1], U_base[2], U_base[3] };
  double residual[4];
  compute_residual(
        m1_params, nu_params, metric, prims, rates, state_in, dt, U, residual, 200);
  double jacobian[4][4] = { { 0.0 } };
  compute_jacobian(
        m1_params, nu_params, metric, prims, rates, state_in, dt, U, residual, jacobian,
        200);

  for(int column = 1; column <= 3; ++column) {
    M1_TEST_REQUIRE(
          isfinite(jacobian[column][column]) && fabs(jacobian[column][column]) > 1.0e-6,
          "full-zero flux diagonal Jacobian entry is not resolved", 200 + column);
  }
}

static void check_scaled_case(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_rates *restrict rates,
      const ghl_m1_neutrino_state *restrict state_in,
      const double dt,
      const double reference_derivative) {
  double U_base[4];
  m1_test_densitize(metric, state_in, U_base);
  const double U[4] = { U_base[0], U_base[1], U_base[2], U_base[3] };
  double residual[4];
  compute_residual(
        m1_params, nu_params, metric, prims, rates, state_in, dt, U, residual, 300);
  double jacobian[4][4] = { { 0.0 } };
  compute_jacobian(
        m1_params, nu_params, metric, prims, rates, state_in, dt, U, residual, jacobian,
        300);
  M1_TEST_REQUIRE_CLOSE(
        jacobian[2][2], reference_derivative, 3.0e-8, 3.0e-10,
        "common-rescaling transverse derivative", 300);
}

static void check_validated_context_equivalence(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_rates *restrict rates,
      const ghl_m1_neutrino_state *restrict state_in) {
  double U_base[4];
  m1_test_densitize(metric, state_in, U_base);
  const double U[4] = { U_base[0], U_base[1], U_base[2], U_base[3] };
  double checked_residual[4];
  compute_residual(
        m1_params, nu_params, metric, prims, rates, state_in, 0.75, U, checked_residual,
        350);

  const ghl_m1_neutrino_implicit_context context = {
    .m1_params = m1_params, .metric = metric, .prims_frozen = prims, .rates = rates
  };
  double validated_residual[4] = { 0.0, 0.0, 0.0, 0.0 };
  bool closure_fallback_observed = false;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_residual_validated(
              &context, 0.75, U_base, U, &closure_fallback_observed, validated_residual),
        ghl_success, "validated implicit residual", 350);
  for(int component = 0; component < 4; ++component) {
    M1_TEST_REQUIRE_CLOSE(
          validated_residual[component], checked_residual[component], 0.0, 0.0,
          "checked/validated residual", 351 + component);
  }

  double checked_jacobian[4][4] = { { 0.0 } };
  compute_jacobian(
        m1_params, nu_params, metric, prims, rates, state_in, 0.75, U, checked_residual,
        checked_jacobian, 356);
  double validated_jacobian[4][4] = { { 0.0 } };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_jacobian_validated(
              &context, 0.75, U_base, U, checked_residual, validated_jacobian),
        ghl_success, "validated implicit Jacobian", 357);
  for(int row = 0; row < 4; ++row) {
    for(int column = 0; column < 4; ++column) {
      M1_TEST_REQUIRE_CLOSE(
            validated_jacobian[row][column], checked_jacobian[row][column], 0.0, 0.0,
            "checked/validated Jacobian", 358 + row * 4 + column);
    }
  }

  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_residual_validated(
              NULL, 0.75, U_base, U, NULL, validated_residual),
        ghl_error_m1_null_pointer, "null validated residual context", 375);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_jacobian_validated(
              NULL, 0.75, U_base, U, checked_residual, validated_jacobian),
        ghl_error_m1_null_pointer, "null validated Jacobian context", 376);
}

static void check_invalid_fd_step_rejection(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_rates *restrict rates,
      const ghl_m1_neutrino_state *restrict state_in) {
  double U[4];
  m1_test_densitize(metric, state_in, U);
  double residual[4];
  compute_residual(
        m1_params, nu_params, metric, prims, rates, state_in, 0.5, U, residual, 380);
  double nonfinite_residual[4] = { residual[0], residual[1], residual[2], residual[3] };
  nonfinite_residual[0] = NAN;
  double jacobian[4][4] = { { 0.0 } };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_jacobian_with_base(
              m1_params, metric, prims, rates, 0.5, U, U, nonfinite_residual, jacobian),
        ghl_error_m1_invalid_state, "nonfinite reference residual", 381);
  const double steps[] = { 0., INFINITY };
  ghl_m1_parameters trial = *m1_params;
  trial.fd_epsilon_abs = 0.;
  for(int i = 0; i < 2; ++i) {
    trial.fd_epsilon_rel = steps[i];
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_neutrino_compute_implicit_jacobian_with_base(
                &trial, metric, prims, rates, 0.5, U, U, residual, jacobian),
          ghl_error_m1_invalid_state,
          i == 0 ? "zero finite-difference step" : "nonfinite finite-difference step",
          380);
  }

  ghl_metric_quantities overflow_metric = *metric;
  overflow_metric.lapse = 2.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_residual_with_base(
              m1_params, &overflow_metric, prims, rates, DBL_MAX, U, U, residual),
        ghl_error_m1_invalid_state, "overflowing dt-lapse product", 380);

  ghl_metric_quantities invalid_volume_metric = *metric;
  const double volumes[] = { 0., NAN };
  for(int i = 0; i < 2; ++i) {
    invalid_volume_metric.sqrt_detgamma = volumes[i];
    M1_TEST_REQUIRE_ERROR(
          m1_test_implicit_residual(
                m1_params, nu_params, &invalid_volume_metric, prims, rates, state_in,
                0.5, U, residual),
          ghl_error_m1_invalid_metric,
          i == 0 ? "zero public residual volume" : "nonfinite public residual volume",
          380);
  }

  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_jacobian_with_base(
              m1_params, metric, prims, rates, -1.0, U, U, residual, jacobian),
        ghl_error_m1_invalid_state, "forward residual hard-error propagation", 382);

  // An overflowing forward energy perturbation permits a backward retry.
  // The backward trial is finite, but its invalid frozen rates must retain
  // their microphysics error instead of becoming a Jacobian-domain error.
  ghl_m1_parameters large_step_params = *m1_params;
  large_step_params.fd_epsilon_rel = 0.5;
  ghl_m1_neutrino_rates invalid_rates = *rates;
  invalid_rates.eta_E = NAN;
  const double large_U[4] = { DBL_MAX, 0.0, 0.0, 0.0 };
  const double zero_residual[4] = { 0.0, 0.0, 0.0, 0.0 };
  double forward_U[4] = { INFINITY, 0.0, 0.0, 0.0 };
  double backward_U[4] = { DBL_MAX / 2.0, 0.0, 0.0, 0.0 };
  double trial_residual[4];
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_residual_with_base(
              &large_step_params, metric, prims, &invalid_rates, 0.0, large_U, forward_U,
              trial_residual),
        ghl_error_m1_implicit_admissibility, "overflowing forward energy trial", 383);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_residual_with_base(
              &large_step_params, metric, prims, &invalid_rates, 0.0, large_U,
              backward_U, trial_residual),
        ghl_error_m1_microphysics_failure, "backward trial invalid frozen rates", 384);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_jacobian_with_base(
              &large_step_params, metric, prims, &invalid_rates, 0.0, large_U, large_U,
              zero_residual, jacobian),
        ghl_error_m1_microphysics_failure, "backward residual hard-error propagation",
        385);

  // A positive step below the spacing at DBL_MAX must advance by one ULP.
  // The forward ULP overflows; the backward ULP remains finite and preserves
  // the hard error from the frozen rates.
  ghl_m1_parameters sub_ulp_params = *m1_params;
  sub_ulp_params.fd_epsilon_rel = nextafter(0.0, 1.0);
  sub_ulp_params.fd_epsilon_abs = 0.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_jacobian_with_base(
              &sub_ulp_params, metric, prims, &invalid_rates, 0.0, large_U, large_U,
              zero_residual, jacobian),
        ghl_error_m1_microphysics_failure, "sub-ULP one-sided hard-error propagation",
        386);
}

static void check_finite_trial_displacement_overflow(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_rates *restrict rates) {
  ghl_m1_parameters step_params = *m1_params;
  step_params.fd_epsilon_rel = 2.0;
  ghl_metric_quantities stretched_metric = *metric;
  stretched_metric.gammaDD[0][0] = 64.0;
  stretched_metric.gammaUU[0][0] = 1.0 / 64.0;
  stretched_metric.gammaDD[1][1] = stretched_metric.gammaDD[2][2] = 1.0e153;
  stretched_metric.gammaUU[1][1] = stretched_metric.gammaUU[2][2] = 1.0e-153;
  stretched_metric.detgamma = 6.4e307;
  stretched_metric.sqrt_detgamma = 8.0e153;
  ghl_primitive_quantities rest_prims = *prims;
  for(int i = 0; i < 3; ++i) {
    rest_prims.vU[i] = 0.0;
  }
  ghl_m1_neutrino_rates zero_rates = *rates;
  zero_rates.kappa_a_N = 0.0;
  zero_rates.kappa_a_E = 0.0;
  zero_rates.kappa_s = 0.0;
  zero_rates.kappa_tr = 0.0;
  zero_rates.eta_N = 0.0;
  zero_rates.eta_E = 0.0;

  // The step is DBL_MAX in the x-flux column. Rounding the finite trial
  // flux at a half-ULP tie makes trial-minus-iterate overflow.
  const double ulp = DBL_MAX - nextafter(DBL_MAX, 0.0);
  const double offset = 1.5 * ulp;
  for(int backward = 0; backward < 2; ++backward) {
    const double base_flux = backward ? -DBL_MAX / 2.0 : DBL_MAX / 2.0;
    const double U_base[4] = { DBL_MAX / 4.0, base_flux, 0.0, 0.0 };
    const double U[4] = { U_base[0], backward ? offset : -offset, 0.0, 0.0 };
    double residual[4] = { 0.0, 0.0, 0.0, 0.0 };
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_neutrino_compute_implicit_residual_with_base(
                &step_params, &stretched_metric, &rest_prims, &zero_rates, 0.0, U_base,
                U, residual),
          ghl_success, "finite-displacement-overflow base residual", 387 + backward);

    double trial[4] = { U[0], U[1], U[2], U[3] };
    trial[1] += backward ? -DBL_MAX : DBL_MAX;
    M1_TEST_REQUIRE(
          isfinite(trial[1]) && !isfinite(trial[1] - U[1]),
          "finite flux trial did not overflow its displacement", 387 + backward);
    double trial_residual[4] = { 0.0, 0.0, 0.0, 0.0 };
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_neutrino_compute_implicit_residual_with_base(
                &step_params, &stretched_metric, &rest_prims, &zero_rates, 0.0, U_base,
                trial, trial_residual),
          ghl_success, "finite-displacement-overflow trial residual", 387 + backward);

    double jacobian[4][4] = { { 0.0 } };
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_neutrino_compute_implicit_jacobian_with_base(
                &step_params, &stretched_metric, &rest_prims, &zero_rates, 0.0, U_base,
                U, residual, jacobian),
          ghl_error_m1_invalid_implicit_jacobian,
          "finite-displacement-overflow Jacobian", 387 + backward);
  }
}

static void check_public_convergence(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_rates *restrict rates,
      const ghl_m1_neutrino_state *restrict state_in) {
  ghl_m1_neutrino_state state_out = { .N = -1.0, .E = -2.0, .F = { -3.0, -4.0, -5.0 } };
  ghl_m1_neutrino_exchange exchange = { .dE_rad = -1.0 };
  ghl_m1_implicit_solve_diagnostics solve_diagnostics;
  ghl_m1_neutrino_diagnostics neutrino_diagnostics;
  ghl_m1_neutrino_diagnostics_initialize(&neutrino_diagnostics);

  const ghl_error_codes_t error = ghl_m1_solve_neutrino_implicit_homogeneous_update(
        m1_params, nu_params, metric, prims, rates, 1.0, 1.0, state_in, &state_out,
        &exchange, &solve_diagnostics, &neutrino_diagnostics);
  M1_TEST_REQUIRE_ERROR(error, ghl_success, "public implicit source solve", 400);
  M1_TEST_REQUIRE(
        solve_diagnostics.residual_scaled_norm <= 1.0 + 1.0e-10,
        "solver reported a residual above its requested tolerance", 400);

  double U_base[4];
  m1_test_densitize(metric, state_in, U_base);
  double U_final[4];
  m1_test_densitize(metric, &state_out, U_final);
  double residual[4];
  compute_residual(
        m1_params, nu_params, metric, prims, rates, state_in, 1.0, U_final, residual,
        401);

  const double floor_scale = metric->sqrt_detgamma * m1_params->E_floor;
  const double energy_scale = fmax(fmax(fabs(U_final[0]), fabs(U_base[0])), floor_scale);
  for(int i = 0; i < 4; ++i) {
    const double component_scale
          = i == 0 ? fmax(fabs(U_final[i]), fmax(fabs(U_base[i]), floor_scale))
                   : fmax(fabs(U_final[i]), fmax(fabs(U_base[i]), energy_scale));
    const double requested_tolerance
          = metric->sqrt_detgamma * m1_params->newton_absolute_tolerance
            + m1_params->newton_tolerance * component_scale;
    M1_TEST_REQUIRE(
          isfinite(residual[i])
                && fabs(residual[i]) <= requested_tolerance * (1.0 + 1.0e-8),
          "final residual exceeds the requested component tolerance", 401 + i);
  }
  M1_TEST_REQUIRE(
        state_out.F[1] > 1.0e-3 && fabs(state_out.E - state_in->E) > 1.0e-6,
        "successful solve did not publish the interaction update", 405);
}

typedef struct {
  double target[4];
} affine_newton_context;

static ghl_error_codes_t affine_newton_residual(
      const void *restrict context,
      const double U[4],
      double residual[4]) {
  const affine_newton_context *const affine = (const affine_newton_context *)context;
  for(int component = 0; component < 4; ++component) {
    residual[component] = U[component] - affine->target[component];
  }
  return ghl_success;
}

static ghl_error_codes_t affine_newton_jacobian(
      const void *restrict context,
      const double U[4],
      const double residual[4],
      double jacobian[4][4]) {
  (void)context;
  (void)U;
  (void)residual;
  for(int row = 0; row < 4; ++row) {
    for(int column = 0; column < 4; ++column) {
      jacobian[row][column] = row == column ? 1.0 : 0.0;
    }
  }
  return ghl_success;
}

static void set_identity_matrix(double matrix[4][4]);

static ghl_error_codes_t permuted_affine_newton_residual(
      const void *restrict context,
      const double U[4],
      double residual[4]) {
  const affine_newton_context *const affine = (const affine_newton_context *)context;
  residual[0] = U[1] - affine->target[1];
  residual[1] = U[0] - affine->target[0];
  residual[2] = U[2] - affine->target[2];
  residual[3] = U[3] - affine->target[3];
  return ghl_success;
}

static ghl_error_codes_t permuted_affine_newton_jacobian(
      const void *restrict context,
      const double U[4],
      const double residual[4],
      double jacobian[4][4]) {
  (void)context;
  (void)U;
  (void)residual;
  set_identity_matrix(jacobian);
  jacobian[0][0] = 0.0;
  jacobian[0][1] = 1.0;
  jacobian[1][0] = 1.0;
  jacobian[1][1] = 0.0;
  return ghl_success;
}

typedef struct {
  double residual[4];
  double jacobian[4][4];
  ghl_error_codes_t residual_status;
  ghl_error_codes_t jacobian_status;
} fixed_newton_context;

static void set_identity_matrix(double matrix[4][4]) {
  for(int row = 0; row < 4; ++row) {
    for(int column = 0; column < 4; ++column) {
      matrix[row][column] = row == column ? 1.0 : 0.0;
    }
  }
}

static ghl_error_codes_t fixed_newton_residual(
      const void *restrict context,
      const double U[4],
      double residual[4]) {
  (void)U;
  const fixed_newton_context *const fixed = (const fixed_newton_context *)context;
  for(int component = 0; component < 4; ++component) {
    residual[component] = fixed->residual[component];
  }
  return fixed->residual_status;
}

static ghl_error_codes_t fixed_newton_jacobian(
      const void *restrict context,
      const double U[4],
      const double residual[4],
      double jacobian[4][4]) {
  (void)U;
  (void)residual;
  const fixed_newton_context *const fixed = (const fixed_newton_context *)context;
  for(int row = 0; row < 4; ++row) {
    for(int column = 0; column < 4; ++column) {
      jacobian[row][column] = fixed->jacobian[row][column];
    }
  }
  return fixed->jacobian_status;
}

static void expect_solver_failure(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const fixed_newton_context *restrict context,
      const char *restrict operation,
      const int case_index) {
  const ghl_m1_newton_callbacks callbacks = { .residual = fixed_newton_residual,
                                              .jacobian = fixed_newton_jacobian,
                                              .observer = NULL,
                                              .observer_context = NULL };
  const double U_base[4] = { 0.0, 0.0, 0.0, 0.0 };
  double U_out[4] = { -1.0, -2.0, -3.0, -4.0 };
  ghl_m1_newton_diagnostics diagnostics;
  M1_TEST_REQUIRE_ERROR(
        checked_newton(
              m1_params, metric, &callbacks, context, U_base, U_out, &diagnostics),
        ghl_error_m1_implicit_solve_failure, operation, case_index);
}

static void expect_solver_error(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const fixed_newton_context *restrict context,
      const ghl_error_codes_t expected,
      const char *restrict operation,
      const int case_index) {
  const ghl_m1_newton_callbacks callbacks = { .residual = fixed_newton_residual,
                                              .jacobian = fixed_newton_jacobian,
                                              .observer = NULL,
                                              .observer_context = NULL };
  const double U_base[4] = { 0.0, 0.0, 0.0, 0.0 };
  double U_out[4] = { -1.0, -2.0, -3.0, -4.0 };
  ghl_m1_newton_diagnostics diagnostics;
  M1_TEST_REQUIRE_ERROR(
        checked_newton(
              m1_params, metric, &callbacks, context, U_base, U_out, &diagnostics),
        expected, operation, case_index);
}

static void test_weighted_merit_boundaries(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric) {
  const double U[4] = { 2.0, 3.0, 0.0, 0.0 };
  const double U_base[4] = { 1.0, 0.0, 0.0, 0.0 };
  const double residual[4] = { 0.0, 0.0, 0.0, 0.0 };
  const double merit
        = ghl_m1_newton_weighted_merit(m1_params, metric, U, U_base, residual);
  M1_TEST_REQUIRE(
        isfinite(merit) && merit == 0.0, "finite weighted merit boundary failed", 720);

  ghl_m1_parameters floor_params = *m1_params;
  floor_params.E_floor = 1.0;
  const double zero[4] = { 0.0, 0.0, 0.0, 0.0 };
  M1_TEST_REQUIRE(
        ghl_m1_newton_weighted_merit(&floor_params, metric, zero, zero, zero) == 0.0,
        "energy-floor weighted merit boundary failed", 721);

  ghl_m1_parameters nonfinite_tolerance_params = *m1_params;
  nonfinite_tolerance_params.newton_absolute_tolerance = INFINITY;
  M1_TEST_REQUIRE(
        isinf(ghl_m1_newton_weighted_merit(
              &nonfinite_tolerance_params, metric, U, U_base, residual)),
        "nonfinite weighted-merit denominator was not rejected", 722);

  ghl_m1_parameters negative_tolerance_params = *m1_params;
  negative_tolerance_params.newton_absolute_tolerance = -1.0;
  negative_tolerance_params.newton_tolerance = 0.0;
  M1_TEST_REQUIRE(
        isinf(ghl_m1_newton_weighted_merit(
              &negative_tolerance_params, metric, U, U_base, residual)),
        "nonpositive weighted-merit denominator was not rejected", 723);

  double nonfinite_residual[4] = { 0.0, 0.0, NAN, 0.0 };
  M1_TEST_REQUIRE(
        isinf(ghl_m1_newton_weighted_merit(
              m1_params, metric, U, U_base, nonfinite_residual)),
        "nonfinite weighted-merit residual was not rejected", 724);

  // NaN would evade the fmax accumulation, so a nonfinite state or base
  // operand must be rejected even when every residual component is zero.
  const double nonfinite_U[4] = { 2.0, NAN, 0.0, 0.0 };
  M1_TEST_REQUIRE(
        isinf(ghl_m1_newton_weighted_merit(
              m1_params, metric, nonfinite_U, U_base, residual)),
        "nonfinite weighted-merit state was not rejected", 726);

  const double nonfinite_U_base[4] = { 1.0, 0.0, NAN, 0.0 };
  M1_TEST_REQUIRE(
        isinf(ghl_m1_newton_weighted_merit(
              m1_params, metric, U, nonfinite_U_base, residual)),
        "nonfinite weighted-merit base state was not rejected", 727);

  // Finite inputs whose relative-tolerance term overflows give a nonfinite
  // denominator, which must not be divided into the residual.
  ghl_m1_parameters overflow_tolerance_params = *m1_params;
  overflow_tolerance_params.newton_tolerance = DBL_MAX;
  M1_TEST_REQUIRE(
        isinf(ghl_m1_newton_weighted_merit(
              &overflow_tolerance_params, metric, U, U_base, residual)),
        "overflowing weighted-merit denominator was not rejected", 728);

  // This is an exported entry point and must report "no admissible merit"
  // rather than dereferencing a missing operand.
  M1_TEST_REQUIRE(
        isinf(ghl_m1_newton_weighted_merit(NULL, metric, U, U_base, residual))
              && isinf(
                    ghl_m1_newton_weighted_merit(m1_params, NULL, U, U_base, residual))
              && isinf(ghl_m1_newton_weighted_merit(
                    m1_params, metric, NULL, U_base, residual))
              && isinf(
                    ghl_m1_newton_weighted_merit(m1_params, metric, U, NULL, residual))
              && isinf(ghl_m1_newton_weighted_merit(m1_params, metric, U, U_base, NULL)),
        "NULL weighted-merit operands were not rejected", 725);
}

static void test_projection_failure_boundaries(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric) {
  const double original[4] = { 1.0, 2.0, 3.0, 4.0 };
  for(int component = 0; component < 4; ++component) {
    double projected[4] = { original[0], original[1], original[2], original[3] };
    projected[component] = NAN;
    const double before[4] = { projected[0], projected[1], projected[2], projected[3] };
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_newton_project_admissible(m1_params, metric, projected),
          ghl_error_m1_implicit_admissibility,
          "nonfinite admissibility projection input", 730 + component);
    M1_TEST_REQUIRE(
          memcmp(projected, before, sizeof(projected)) == 0,
          "nonfinite admissibility projection changed its input", 730 + component);
  }

  ghl_metric_quantities invalid_tensor_metric = *metric;
  invalid_tensor_metric.gammaUU[0][0] = NAN;
  double invalid_tensor_projection[4]
        = { original[0], original[1], original[2], original[3] };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_newton_project_admissible(
              m1_params, &invalid_tensor_metric, invalid_tensor_projection),
        ghl_error_m1_invalid_metric, "invalid repair-metric projection", 734);
  M1_TEST_REQUIRE(
        memcmp(invalid_tensor_projection, original, sizeof(invalid_tensor_projection))
              == 0,
        "invalid repair-metric projection changed its input", 734);

  ghl_metric_quantities nonfinite_metric = *metric;
  nonfinite_metric.sqrt_detgamma = NAN;
  double nonfinite_metric_projection[4]
        = { original[0], original[1], original[2], original[3] };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_newton_project_admissible(
              m1_params, &nonfinite_metric, nonfinite_metric_projection),
        ghl_error_m1_invalid_metric, "nonfinite projection metric", 736);
  M1_TEST_REQUIRE(
        memcmp(
              nonfinite_metric_projection, original, sizeof(nonfinite_metric_projection))
              == 0,
        "nonfinite projection metric changed its input", 736);

  ghl_m1_parameters overflow_params = *m1_params;
  overflow_params.E_floor = DBL_MAX;
  ghl_metric_quantities overflow_metric = *metric;
  overflow_metric.detgamma = 2.0;
  overflow_metric.sqrt_detgamma = sqrt(2.0);
  overflow_metric.gammaDD[0][0] = 2.0;
  overflow_metric.gammaUU[0][0] = 0.5;
  double overflow_projection[4] = { 1.0, 0.0, 0.0, 0.0 };
  const double overflow_before[4] = { overflow_projection[0], overflow_projection[1],
                                      overflow_projection[2], overflow_projection[3] };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_newton_project_admissible(
              &overflow_params, &overflow_metric, overflow_projection),
        ghl_error_m1_implicit_admissibility, "overflowing admissibility projection",
        735);
  M1_TEST_REQUIRE(
        memcmp(overflow_projection, overflow_before, sizeof(overflow_projection)) == 0,
        "overflowing admissibility projection published partial output", 735);
}

static void test_linear_rejection_boundaries(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric) {
  fixed_newton_context context = { .residual = { 1.0, 0.0, 0.0, 0.0 },
                                   .residual_status = ghl_success,
                                   .jacobian_status = ghl_success };

  set_identity_matrix(context.jacobian);
  context.residual[0] = NAN;
  expect_solver_failure(m1_params, metric, &context, "nonfinite Newton RHS", 740);

  context.residual[0] = 1.0;
  context.jacobian[0][0] = NAN;
  expect_solver_failure(m1_params, metric, &context, "nonfinite Newton matrix", 741);

  for(int row = 0; row < 4; ++row) {
    for(int column = 0; column < 4; ++column) {
      context.jacobian[row][column] = 0.0;
    }
  }
  expect_solver_failure(m1_params, metric, &context, "zero Newton matrix row", 742);

  for(int row = 0; row < 4; ++row) {
    context.jacobian[row][0] = 1.0;
  }
  expect_solver_failure(m1_params, metric, &context, "rank-deficient Newton pivot", 743);

  for(int row = 0; row < 4; ++row) {
    for(int column = 0; column < 4; ++column) {
      context.jacobian[row][column] = row == column ? 1.0 : 0.0;
    }
  }
  context.jacobian[3][3] = nextafter(DBL_MIN, 0.0);
  expect_solver_failure(m1_params, metric, &context, "subnormal Newton pivot", 744);

  for(int row = 0; row < 4; ++row) {
    for(int column = 0; column < 4; ++column) {
      context.jacobian[row][column] = 0.0;
    }
  }
  // Finite input entries can overflow during elimination. The scaled-pivot
  // guard must reject the resulting infinite pivot before back substitution.
  context.jacobian[0][0] = 1.0;
  context.jacobian[0][1] = 1.0;
  context.jacobian[1][0] = -0x1p971;
  context.jacobian[1][1] = DBL_MAX;
  context.jacobian[2][2] = 1.0;
  context.jacobian[3][3] = 1.0;
  expect_solver_failure(
        m1_params, metric, &context, "finite matrix with overflowing Newton pivot", 746);

  for(int row = 0; row < 4; ++row) {
    for(int column = 0; column < 4; ++column) {
      context.jacobian[row][column] = 0.0;
    }
  }
  affine_newton_context permuted_affine = { .target = { 1.25, 0.10, -0.20, 0.05 } };
  const ghl_m1_newton_callbacks permuted_callbacks
        = { .residual = permuted_affine_newton_residual,
            .jacobian = permuted_affine_newton_jacobian,
            .observer = NULL,
            .observer_context = NULL };
  const double permuted_base[4] = { 1.0, 0.0, 0.0, 0.0 };
  double permuted_output[4] = { -1.0, -2.0, -3.0, -4.0 };
  ghl_m1_newton_diagnostics permuted_diagnostics;
  M1_TEST_REQUIRE_ERROR(
        checked_newton(
              m1_params, metric, &permuted_callbacks, &permuted_affine, permuted_base,
              permuted_output, &permuted_diagnostics),
        ghl_success, "row-swapped Newton matrix solve", 745);
  for(int component = 0; component < 4; ++component) {
    M1_TEST_REQUIRE_CLOSE(
          permuted_output[component], permuted_affine.target[component], 0.0, 0.0,
          "row-swapped Newton solution", 745 + component);
  }

  context.residual_status = ghl_error_m1_invalid_state;
  expect_solver_error(
        m1_params, metric, &context, ghl_error_m1_invalid_state,
        "initial Newton residual callback failure", 749);
  context.residual_status = ghl_success;

  context.jacobian_status = ghl_error_m1_invalid_state;
  expect_solver_error(
        m1_params, metric, &context, ghl_error_m1_invalid_state,
        "Newton Jacobian callback failure", 750);
  context.jacobian_status = ghl_success;

  for(int row = 0; row < 4; ++row) {
    for(int column = 0; column < 4; ++column) {
      context.jacobian[row][column] = 0.0;
    }
  }
  context.jacobian[0][0] = DBL_MIN;
  context.jacobian[1][0] = DBL_MAX;
  context.jacobian[1][1] = 1.0;
  context.jacobian[2][2] = 1.0;
  context.jacobian[3][3] = 1.0;
  expect_solver_failure(
        m1_params, metric, &context, "overflowing Newton elimination factor", 746);

  for(int row = 0; row < 4; ++row) {
    for(int column = 0; column < 4; ++column) {
      context.jacobian[row][column] = 0.0;
    }
  }
  context.jacobian[0][0] = 1.0e-200;
  context.jacobian[0][1] = 1.0e300;
  context.jacobian[1][0] = 1.0e-100;
  context.jacobian[1][1] = DBL_MAX;
  context.jacobian[2][2] = 1.0;
  context.jacobian[3][3] = 1.0;
  expect_solver_failure(
        m1_params, metric, &context, "nonfinite scaled Newton pivot after elimination",
        749);

  for(int row = 0; row < 4; ++row) {
    for(int column = 0; column < 4; ++column) {
      context.jacobian[row][column] = row == column ? 1.0 : 0.0;
    }
  }
  context.jacobian[0][0] = DBL_MAX;
  context.jacobian[0][1] = 2.0;
  context.residual[1] = -DBL_MAX;
  expect_solver_failure(
        m1_params, metric, &context, "overflowing Newton back-substitution", 747);

  context.residual[1] = 0.0;
  context.jacobian[3][3] = DBL_MIN;
  context.residual[3] = -DBL_MAX;
  expect_solver_failure(m1_params, metric, &context, "overflowing Newton solution", 748);
}

static void test_newton_input_boundaries(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric) {
  const affine_newton_context affine = { .target = { 1.25, 0.10, -0.20, 0.05 } };
  const ghl_m1_newton_callbacks callbacks = { .residual = affine_newton_residual,
                                              .jacobian = affine_newton_jacobian,
                                              .observer = NULL,
                                              .observer_context = NULL };
  const double U_base[4] = { 1.0, 0.0, 0.0, 0.0 };
  const double U_initial[4] = { 1.0, 0.0, 0.0, 0.0 };
  double U_out[4] = { -1.0, -2.0, -3.0, -4.0 };
  ghl_m1_newton_diagnostics diagnostics;

  M1_TEST_REQUIRE_ERROR(
        checked_newton_with_initial_guess(
              NULL, metric, &callbacks, &affine, U_base, U_initial, U_out, &diagnostics),
        ghl_error_m1_null_pointer, "NULL Newton parameters", 750);
  M1_TEST_REQUIRE_ERROR(
        checked_newton_with_initial_guess(
              m1_params, NULL, &callbacks, &affine, U_base, U_initial, U_out,
              &diagnostics),
        ghl_error_m1_null_pointer, "NULL Newton metric", 751);
  M1_TEST_REQUIRE_ERROR(
        checked_newton_with_initial_guess(
              m1_params, metric, NULL, &affine, U_base, U_initial, U_out, &diagnostics),
        ghl_error_m1_null_pointer, "NULL Newton callbacks", 752);

  ghl_m1_newton_callbacks null_residual_callbacks = callbacks;
  null_residual_callbacks.residual = NULL;
  M1_TEST_REQUIRE_ERROR(
        checked_newton_with_initial_guess(
              m1_params, metric, &null_residual_callbacks, &affine, U_base, U_initial,
              U_out, &diagnostics),
        ghl_error_m1_null_pointer, "NULL Newton residual callback", 753);

  ghl_m1_newton_callbacks null_jacobian_callbacks = callbacks;
  null_jacobian_callbacks.jacobian = NULL;
  M1_TEST_REQUIRE_ERROR(
        checked_newton_with_initial_guess(
              m1_params, metric, &null_jacobian_callbacks, &affine, U_base, U_initial,
              U_out, &diagnostics),
        ghl_error_m1_null_pointer, "NULL Newton Jacobian callback", 754);
  M1_TEST_REQUIRE_ERROR(
        checked_newton_with_initial_guess(
              m1_params, metric, &callbacks, &affine, NULL, U_initial, U_out,
              &diagnostics),
        ghl_error_m1_null_pointer, "NULL Newton base state", 755);
  M1_TEST_REQUIRE_ERROR(
        checked_newton_with_initial_guess(
              m1_params, metric, &callbacks, &affine, U_base, NULL, U_out, &diagnostics),
        ghl_error_m1_null_pointer, "NULL Newton initial state", 756);
  M1_TEST_REQUIRE_ERROR(
        checked_newton_with_initial_guess(
              m1_params, metric, &callbacks, &affine, U_base, U_initial, NULL,
              &diagnostics),
        ghl_error_m1_null_pointer, "NULL Newton output state", 757);
}

typedef struct {
  int calls;
  int completed_calls;
  int null_residual_calls;
} newton_observer_context;

static void record_newton_event(
      void *restrict context,
      const ghl_m1_solver_stage_t stage,
      const ghl_error_codes_t status,
      const double U[4],
      const double residual[4],
      const ghl_m1_newton_diagnostics *restrict diagnostics) {
  (void)status;
  (void)U;
  (void)diagnostics;
  newton_observer_context *const observer = (newton_observer_context *)context;
  observer->calls++;
  if(stage == ghl_m1_solver_stage_completed_solve) {
    observer->completed_calls++;
  }
  if(residual == NULL) {
    observer->null_residual_calls++;
  }
}

static void test_newton_optional_paths(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric) {
  const affine_newton_context affine = { .target = { 1.25, 0.10, -0.20, 0.05 } };
  const ghl_m1_newton_callbacks callbacks_without_observer
        = { .residual = affine_newton_residual,
            .jacobian = affine_newton_jacobian,
            .observer = NULL,
            .observer_context = NULL };
  const double U_base[4] = { 1.0, 0.0, 0.0, 0.0 };
  double U_out[4] = { -1.0, -2.0, -3.0, -4.0 };
  M1_TEST_REQUIRE_ERROR(
        checked_newton(
              m1_params, metric, &callbacks_without_observer, &affine, U_base, U_out,
              NULL),
        ghl_success, "Newton solve without diagnostics", 760);
  for(int component = 0; component < 4; ++component) {
    M1_TEST_REQUIRE_CLOSE(
          U_out[component], affine.target[component], 0.0, 0.0,
          "Newton solution without diagnostics", 760);
  }

  newton_observer_context observer_context = { 0 };
  const ghl_m1_newton_callbacks callbacks_with_observer
        = { .residual = affine_newton_residual,
            .jacobian = affine_newton_jacobian,
            .observer = record_newton_event,
            .observer_context = &observer_context };
  ghl_m1_newton_diagnostics diagnostics;
  M1_TEST_REQUIRE_ERROR(
        checked_newton(
              m1_params, metric, &callbacks_with_observer, &affine, U_base, U_out,
              &diagnostics),
        ghl_success, "Newton solve with observer", 761);
  for(int component = 0; component < 4; ++component) {
    M1_TEST_REQUIRE_CLOSE(
          U_out[component], affine.target[component], 0.0, 0.0,
          "Newton solution with observer", 761);
  }
  M1_TEST_REQUIRE(
        observer_context.calls > 0 && observer_context.completed_calls > 0,
        "Newton observer did not receive solve events", 761);
}

typedef struct {
  int calls;
} scripted_newton_context;

static ghl_error_codes_t zero_residual_for_any_state(
      const void *restrict context,
      const double U[4],
      double residual[4]) {
  (void)U;
  scripted_newton_context *const scripted = (scripted_newton_context *)context;
  scripted->calls++;
  for(int component = 0; component < 4; ++component) {
    residual[component] = 0.0;
  }
  return ghl_success;
}

static ghl_error_codes_t scripted_newton_residual(
      const void *restrict context,
      const double U[4],
      double residual[4]) {
  scripted_newton_context *const scripted = (scripted_newton_context *)context;
  scripted->calls++;
  residual[0] = 0.0;
  residual[1] = residual[2] = residual[3] = 0.0;
  if(scripted->calls == 1) {
    residual[0] = 1.0;
    return ghl_success;
  }
  if(U[0] >= 1.75) {
    residual[0] = 2.0;
  }
  else {
    residual[0] = 0.1;
  }
  return ghl_success;
}

typedef struct {
  int calls;
  double initial;
  ghl_error_codes_t trial;
  ghl_error_codes_t projected;
} trial_sequence;

static ghl_error_codes_t
trial_residual(const void *restrict context, const double U[4], double residual[4]) {
  (void)U;
  trial_sequence *const sequence = (trial_sequence *)context;
  const int call = ++sequence->calls;
  residual[0] = call == 1 ? sequence->initial : 0.0;
  residual[1] = residual[2] = residual[3] = 0.0;
  if(call == 1) {
    return ghl_success;
  }
  // Calls 2 through 12 try step sizes 1 through 1/1024 before projection.
  return call <= 12 ? sequence->trial : sequence->projected;
}

static ghl_error_codes_t scripted_identity_jacobian(
      const void *restrict context,
      const double U[4],
      const double residual[4],
      double jacobian[4][4]) {
  (void)context;
  (void)U;
  (void)residual;
  set_identity_matrix(jacobian);
  return ghl_success;
}

static ghl_error_codes_t backtracking_jacobian(
      const void *restrict context,
      const double U[4],
      const double residual[4],
      double jacobian[4][4]) {
  (void)context;
  (void)U;
  (void)residual;
  set_identity_matrix(jacobian);
  jacobian[0][0] = -1.0;
  return ghl_success;
}

static ghl_error_codes_t small_step_jacobian(
      const void *restrict context,
      const double U[4],
      const double residual[4],
      double jacobian[4][4]) {
  (void)context;
  (void)U;
  (void)residual;
  set_identity_matrix(jacobian);
  // Residual 1 needs a 1e-12 correction, inside the configured 1e-10 tolerance.
  jacobian[0][0] = 1.0e12;
  return ghl_success;
}

static ghl_error_codes_t no_root_small_step_residual(
      const void *restrict context,
      const double U[4],
      double residual[4]) {
  (void)context;
  const double t = 1.0e12 * (U[0] - 1.0);
  residual[0] = 1.0 + t + t * t;
  for(int i = 1; i < 4; ++i) {
    residual[i] = U[i];
  }
  return ghl_success;
}

static ghl_error_codes_t no_root_small_step_jacobian(
      const void *restrict context,
      const double U[4],
      const double residual[4],
      double jacobian[4][4]) {
  (void)context;
  (void)residual;
  set_identity_matrix(jacobian);
  const double t = 1.0e12 * (U[0] - 1.0);
  jacobian[0][0] = 1.0e12 * (1.0 + 2.0 * t);
  return ghl_success;
}

static ghl_error_codes_t floor_limited_small_step_residual(
      const void *restrict context,
      const double U[4],
      double residual[4]) {
  (void)context;
  for(int i = 0; i < 4; ++i) {
    residual[i] = 0.0;
  }
  if(U[0] < 1.0) {
    return ghl_error_m1_implicit_admissibility;
  }
  residual[0] = 1.0 + 1.0e12 * (U[0] - 1.0);
  for(int i = 1; i < 4; ++i) {
    residual[i] = U[i];
  }
  return ghl_success;
}

static void test_newton_retry_boundaries(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric) {
  const double base_state[4] = { 1.0, 0.0, 0.0, 0.0 };
  double output[4] = { -1.0, -2.0, -3.0, -4.0 };
  ghl_m1_newton_diagnostics diagnostics;

  scripted_newton_context backtracking_context = { 0 };
  ghl_m1_parameters one_iteration_params = *m1_params;
  one_iteration_params.newton_max_iterations = 1;
  const ghl_m1_newton_callbacks backtracking_callbacks
        = { .residual = scripted_newton_residual,
            .jacobian = backtracking_jacobian,
            .observer = NULL,
            .observer_context = NULL };
  M1_TEST_REQUIRE_ERROR(
        checked_newton(
              &one_iteration_params, metric, &backtracking_callbacks,
              &backtracking_context, base_state, output, &diagnostics),
        ghl_error_m1_implicit_solve_failure, "Newton backtracking and exhaustion", 770);
  M1_TEST_REQUIRE(
        diagnostics.backtracks > 0, "Newton backtracking case did not backtrack", 770);

  const ghl_m1_newton_callbacks trial_callbacks
        = { .residual = trial_residual, .jacobian = scripted_identity_jacobian };
  const trial_sequence rejected = { .initial = 1.0,
                                    .trial = ghl_error_m1_implicit_admissibility,
                                    .projected = ghl_error_m1_implicit_admissibility };
  trial_sequence admissible_context = rejected;
  M1_TEST_REQUIRE_ERROR(
        checked_newton(
              m1_params, metric, &trial_callbacks, &admissible_context, base_state,
              output, &diagnostics),
        ghl_error_m1_implicit_solve_failure, "Newton admissibility retry exhaustion",
        771);

  ghl_metric_quantities invalid_projection_metric = *metric;
  invalid_projection_metric.sqrt_detgamma = 0.0;
  trial_sequence invalid_projection_context = rejected;
  M1_TEST_REQUIRE_ERROR(
        checked_newton(
              m1_params, &invalid_projection_metric, &trial_callbacks,
              &invalid_projection_context, base_state, output, &diagnostics),
        ghl_error_m1_invalid_metric, "Newton projection metric failure", 772);

  trial_sequence post_projection_context = rejected;
  post_projection_context.projected = ghl_error_m1_invalid_state;
  M1_TEST_REQUIRE_ERROR(
        checked_newton(
              m1_params, metric, &trial_callbacks, &post_projection_context, base_state,
              output, &diagnostics),
        ghl_error_m1_invalid_state, "Newton post-projection callback failure", 773);
  M1_TEST_REQUIRE(
        diagnostics.used_projection, "failed projected trial was not recorded", 773);
  post_projection_context = rejected;
  post_projection_context.projected = ghl_error_m1_invalid_state;
  M1_TEST_REQUIRE_ERROR(
        checked_newton(
              m1_params, metric, &trial_callbacks, &post_projection_context, base_state,
              output, NULL),
        ghl_error_m1_invalid_state,
        "post-projection callback failure without diagnostics", 773);

  trial_sequence post_projection_success_context = rejected;
  post_projection_success_context.projected = ghl_success;
  M1_TEST_REQUIRE_ERROR(
        checked_newton(
              m1_params, metric, &trial_callbacks, &post_projection_success_context,
              base_state, output, &diagnostics),
        ghl_success, "Newton successful projected trial", 774);
  M1_TEST_REQUIRE(
        diagnostics.used_projection, "successful projected trial was not recorded", 774);

  trial_sequence overflow_context = rejected;
  overflow_context.initial = -DBL_MAX;
  const double overflowing_base_state[4] = { DBL_MAX, 0.0, 0.0, 0.0 };
  M1_TEST_REQUIRE_ERROR(
        checked_newton(
              m1_params, metric, &trial_callbacks, &overflow_context,
              overflowing_base_state, output, &diagnostics),
        ghl_error_m1_implicit_solve_failure, "Newton nonfinite projected trial retry",
        775);

  trial_sequence trial_error_context = { .initial = 1.0,
                                         .trial = ghl_error_m1_invalid_state,
                                         .projected = ghl_error_m1_invalid_state };
  M1_TEST_REQUIRE_ERROR(
        checked_newton(
              m1_params, metric, &trial_callbacks, &trial_error_context, base_state,
              output, &diagnostics),
        ghl_error_m1_invalid_state, "Newton trial residual callback failure", 776);

  trial_sequence small_step_error_context = { .initial = 1.0,
                                              .trial = ghl_error_m1_invalid_state,
                                              .projected = ghl_error_m1_invalid_state };
  const ghl_m1_newton_callbacks small_step_error_callbacks
        = { .residual = trial_residual,
            .jacobian = small_step_jacobian,
            .observer = NULL,
            .observer_context = NULL };
  const double unchanged_output[4] = { -1.0, -2.0, -3.0, -4.0 };
  memcpy(output, unchanged_output, sizeof(output));
  M1_TEST_REQUIRE_ERROR(
        checked_newton(
              m1_params, metric, &small_step_error_callbacks, &small_step_error_context,
              base_state, output, &diagnostics),
        ghl_error_m1_invalid_state, "Newton small-step residual callback failure", 777);
  M1_TEST_REQUIRE(
        small_step_error_context.calls == 2
              && memcmp(output, unchanged_output, sizeof(output)) == 0,
        "Newton small-step callback failure changed the output", 777);

  // This residual is at least 3/4 for every E, despite its tiny first
  // Newton correction. A correction-only rule would falsely report success.
  const ghl_m1_newton_callbacks no_root_callbacks
        = { .residual = no_root_small_step_residual,
            .jacobian = no_root_small_step_jacobian,
            .observer = NULL,
            .observer_context = NULL };
  memcpy(output, unchanged_output, sizeof(output));
  M1_TEST_REQUIRE_ERROR(
        checked_newton(
              &one_iteration_params, metric, &no_root_callbacks, NULL, base_state,
              output, &diagnostics),
        ghl_error_m1_implicit_solve_failure, "Newton small-step no-root residual", 778);
  M1_TEST_REQUIRE(
        memcmp(output, unchanged_output, sizeof(output)) == 0
              && diagnostics.residual_weighted_merit > 1.0,
        "Newton small-step no-root case published false convergence", 778);

  // The linear residual has its root below the energy floor. Its full Newton
  // correction is small, but the trial is inadmissible and projection cannot
  // lower the residual at the floor.
  ghl_m1_parameters floor_params = *m1_params;
  floor_params.E_floor = 1.0;
  const ghl_m1_newton_callbacks floor_callbacks
        = { .residual = floor_limited_small_step_residual,
            .jacobian = small_step_jacobian,
            .observer = NULL,
            .observer_context = NULL };
  memcpy(output, unchanged_output, sizeof(output));
  M1_TEST_REQUIRE_ERROR(
        checked_newton(
              &floor_params, metric, &floor_callbacks, NULL, base_state, output,
              &diagnostics),
        ghl_error_m1_implicit_solve_failure, "Newton inadmissible small trial", 779);
  M1_TEST_REQUIRE(
        memcmp(output, unchanged_output, sizeof(output)) == 0
              && diagnostics.residual_weighted_merit > 1.0,
        "Newton inadmissible small trial published false convergence", 779);

  // A callback may succeed without checking the physical state domain. The
  // driver must reject a zero-merit iterate below E_floor or one whose
  // components are nonfinite.
  const ghl_m1_newton_callbacks zero_residual_callbacks
        = { .residual = zero_residual_for_any_state,
            .jacobian = scripted_identity_jacobian,
            .observer = NULL,
            .observer_context = NULL };
  const double valid_base[4] = { 1.0, 0.0, 0.0, 0.0 };
  const double invalid_initials[2][4]
        = { { 0.0, 0.0, 0.0, 0.0 }, { NAN, 0.0, 0.0, 0.0 } };
  const char *const invalid_initial_names[2] = { "Newton zero-energy converged iterate",
                                                 "Newton nonfinite converged iterate" };
  for(int invalid_case = 0; invalid_case < 2; ++invalid_case) {
    scripted_newton_context invalid_iterate_context = { 0 };
    memcpy(output, unchanged_output, sizeof(output));
    M1_TEST_REQUIRE_ERROR(
          checked_newton_with_initial_guess(
                m1_params, metric, &zero_residual_callbacks, &invalid_iterate_context,
                valid_base, invalid_initials[invalid_case], output, &diagnostics),
          ghl_error_m1_implicit_admissibility, invalid_initial_names[invalid_case],
          780 + invalid_case);
    M1_TEST_REQUIRE(
          invalid_iterate_context.calls == 1
                && memcmp(output, unchanged_output, sizeof(output)) == 0,
          "Newton invalid converged iterate was published", 780 + invalid_case);
  }

  ghl_m1_parameters roundtrip_params = *m1_params;
  roundtrip_params.E_floor = 1000.0;
  ghl_metric_quantities roundtrip_metric;
  ghl_initialize_metric(
        1.0, 0.0, 0.0, 0.0, 0.1, 0.0, 0.0, 3.0, 0.0, 1.0, &roundtrip_metric);
  volatile double densitized_floor
        = roundtrip_params.E_floor * roundtrip_metric.sqrt_detgamma;
  const double roundtrip_energy = densitized_floor / roundtrip_metric.sqrt_detgamma;
  M1_TEST_REQUIRE(
        roundtrip_energy < roundtrip_params.E_floor,
        "Newton floor round-trip fixture did not cross E_floor", 782);
  const double floor_base[4] = { densitized_floor, 0.0, 0.0, 0.0 };
  const double floor_initial[4] = { densitized_floor, 0.0, 0.0, 0.0 };
  scripted_newton_context roundtrip_context = { 0 };
  memcpy(output, unchanged_output, sizeof(output));
  M1_TEST_REQUIRE_ERROR(
        checked_newton_with_initial_guess(
              &roundtrip_params, &roundtrip_metric, &zero_residual_callbacks,
              &roundtrip_context, floor_base, floor_initial, output, &diagnostics),
        ghl_success, "Newton densitized E_floor round-trip", 782);
  M1_TEST_REQUIRE(
        memcmp(output, floor_initial, sizeof(output)) == 0
              && roundtrip_context.calls == 1,
        "Newton rejected or changed the densitized floor round-trip", 782);

  const double subfloor_state[4] = { nextafter(densitized_floor, 0.0), 0.0, 0.0, 0.0 };
  scripted_newton_context subfloor_context = { 0 };
  memcpy(output, unchanged_output, sizeof(output));
  M1_TEST_REQUIRE_ERROR(
        checked_newton_with_initial_guess(
              &roundtrip_params, &roundtrip_metric, &zero_residual_callbacks,
              &subfloor_context, floor_base, subfloor_state, output, &diagnostics),
        ghl_error_m1_implicit_admissibility, "Newton genuinely subfloor iterate", 783);
  M1_TEST_REQUIRE(
        memcmp(output, unchanged_output, sizeof(output)) == 0
              && subfloor_context.calls == 1,
        "Newton published the genuinely subfloor iterate", 783);
}

static void test_newton_extreme_admissibility(
      const ghl_m1_parameters *params,
      const ghl_metric_quantities *metric) {
  const affine_newton_context affine = { .target = { 1.0, 2.0, 0.0, 0.0 } };
  const ghl_m1_newton_callbacks affine_callbacks
        = { .residual = affine_newton_residual, .jacobian = affine_newton_jacobian };
  const double base[4] = { 1.0, 0.0, 0.0, 0.0 };
  double output[4] = { -1.0, -2.0, -3.0, -4.0 };
  const double unchanged[4] = { -1.0, -2.0, -3.0, -4.0 };
  M1_TEST_REQUIRE_ERROR(
        checked_newton(params, metric, &affine_callbacks, &affine, base, output, NULL),
        ghl_error_m1_implicit_solve_failure, "unrealizable affine target", 781);
  M1_TEST_REQUIRE(
        memcmp(output, unchanged, sizeof(output)) == 0,
        "unrealizable Newton target published output", 781);

  // Densitizing a positive floor can lose more than one ulp when the product
  // is subnormal. Such a round trip must not be accepted as a floor tie.
  const double volumes[] = { 0.5, 1.0e-20 };
  const double floors[] = { 0x1p-1074, 1.0e-300 };
  for(size_t i = 0; i < sizeof(volumes) / sizeof(volumes[0]); ++i) {
    ghl_metric_quantities small_metric = *metric;
    small_metric.sqrt_detgamma = volumes[i];
    small_metric.detgamma = volumes[i] * volumes[i];
    small_metric.gammaDD[0][0] = small_metric.detgamma;
    small_metric.gammaUU[0][0] = 1.0 / small_metric.detgamma;
    ghl_m1_parameters small_params = *params;
    small_params.E_floor = floors[i];
    const double initial[4] = { floors[i] * volumes[i], 0.0, 0.0, 0.0 };
    scripted_newton_context context = { 0 };
    const ghl_m1_newton_callbacks callbacks = { .residual = zero_residual_for_any_state,
                                                .jacobian = scripted_identity_jacobian };
    M1_TEST_REQUIRE_ERROR(
          checked_newton(
                &small_params, &small_metric, &callbacks, &context, initial, output,
                NULL),
          ghl_error_m1_implicit_admissibility, "subnormal densitized floor round trip",
          782);
    M1_TEST_REQUIRE(
          memcmp(output, unchanged, sizeof(output)) == 0,
          "subnormal floor rejection published output", 782);
  }

  ghl_m1_parameters huge_floor = *params;
  huge_floor.E_floor = DBL_MAX;
  ghl_metric_quantities volume_metric = *metric;
  volume_metric.gammaDD[0][0] = volume_metric.detgamma = 4.0;
  volume_metric.gammaUU[0][0] = 0.25;
  volume_metric.sqrt_detgamma = 2.0;
  fixed_newton_context fixed = { .residual = { 1.0, 0.0, 0.0, 0.0 },
                                 .residual_status = ghl_success,
                                 .jacobian_status = ghl_success };
  set_identity_matrix(fixed.jacobian);
  expect_solver_failure(
        &huge_floor, &volume_metric, &fixed, "overflowing densitized Newton floor", 783);

  // The residual callback succeeds at every trial, but each correction of the
  // DBL_MAX iterate overflows to a nonfinite state. The driver must
  // reject all of them.
  const ghl_m1_newton_callbacks fixed_callbacks
        = { .residual = fixed_newton_residual, .jacobian = fixed_newton_jacobian };
  const double overflow_base[4] = { DBL_MAX, 0.0, 0.0, 0.0 };
  fixed.residual[0] = -DBL_MAX;
  M1_TEST_REQUIRE_ERROR(
        checked_newton(
              params, metric, &fixed_callbacks, &fixed, overflow_base, output, NULL),
        ghl_error_m1_implicit_solve_failure, "succeeding overflowing Newton trials",
        784);
  M1_TEST_REQUIRE(
        memcmp(output, unchanged, sizeof(output)) == 0,
        "overflowing Newton trial published output", 784);
}

static void test_newton_coverage_boundaries(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric) {
  test_newton_extreme_admissibility(m1_params, metric);
  test_weighted_merit_boundaries(m1_params, metric);
  test_projection_failure_boundaries(m1_params, metric);
  test_linear_rejection_boundaries(m1_params, metric);
  test_newton_input_boundaries(m1_params, metric);
  test_newton_optional_paths(m1_params, metric);
  test_newton_retry_boundaries(m1_params, metric);
}

static void test_public_newton_boundaries(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric) {
  const affine_newton_context affine = { .target = { 1.25, 0.10, -0.20, 0.05 } };
  const ghl_m1_newton_callbacks callbacks = { .residual = affine_newton_residual,
                                              .jacobian = affine_newton_jacobian,
                                              .observer = NULL,
                                              .observer_context = NULL };
  const double U_base[4] = { 1.0, 0.0, 0.0, 0.0 };
  double U_out[4] = { -1.0, -2.0, -3.0, -4.0 };
  ghl_m1_newton_diagnostics diagnostics;
  M1_TEST_REQUIRE_ERROR(
        checked_newton(
              m1_params, metric, &callbacks, &affine, U_base, U_out, &diagnostics),
        ghl_success, "public four-dimensional Newton solve", 700);
  for(int component = 0; component < 4; ++component) {
    M1_TEST_REQUIRE_CLOSE(
          U_out[component], affine.target[component], 0.0, 0.0, "public Newton solution",
          700 + component);
  }
  M1_TEST_REQUIRE(
        diagnostics.iterations > 0 && diagnostics.residual_weighted_merit <= 1.0,
        "public Newton diagnostics did not report convergence", 705);

  double projected[4] = { 1.0, 2.0, 0.0, 0.0 };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_newton_project_admissible(m1_params, metric, projected), ghl_success,
        "public admissibility projection", 706);
  M1_TEST_REQUIRE(
        isfinite(projected[0]) && isfinite(projected[1]) && isfinite(projected[2])
              && isfinite(projected[3]) && fabs(projected[1]) < projected[0],
        "public admissibility projection published an invalid state", 706);

  const double unchanged[4] = { 1.0, 2.0, 3.0, 4.0 };
  double null_metric_projection[4]
        = { unchanged[0], unchanged[1], unchanged[2], unchanged[3] };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_newton_project_admissible(m1_params, NULL, null_metric_projection),
        ghl_error_m1_null_pointer, "NULL-metric admissibility projection", 707);
  for(int component = 0; component < 4; ++component) {
    M1_TEST_REQUIRE_CLOSE(
          null_metric_projection[component], unchanged[component], 0.0, 0.0,
          "NULL-metric projection transaction", 707);
  }

  double null_parameters_projection[4]
        = { unchanged[0], unchanged[1], unchanged[2], unchanged[3] };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_newton_project_admissible(NULL, metric, null_parameters_projection),
        ghl_error_m1_null_pointer, "NULL-parameter admissibility projection", 708);
  for(int component = 0; component < 4; ++component) {
    M1_TEST_REQUIRE_CLOSE(
          null_parameters_projection[component], unchanged[component], 0.0, 0.0,
          "NULL-parameter projection transaction", 708);
  }

  M1_TEST_REQUIRE_ERROR(
        ghl_m1_newton_project_admissible(m1_params, metric, NULL),
        ghl_error_m1_null_pointer, "NULL-output admissibility projection", 709);

  // Densitizing a finite energy can overflow the projected conservative
  // vector. The projection must reject it without changing the output.
  {
    ghl_metric_quantities overflow_metric = *metric;
    overflow_metric.sqrt_detgamma = ldexp(1.0, 512);
    overflow_metric.detgamma
          = overflow_metric.sqrt_detgamma * overflow_metric.sqrt_detgamma;
    for(int i = 0; i < 3; ++i) {
      overflow_metric.gammaDD[i][i] = overflow_metric.detgamma;
      overflow_metric.gammaUU[i][i] = 1.0 / overflow_metric.detgamma;
    }
    ghl_m1_parameters overflow_params = *m1_params;
    overflow_params.E_floor = ldexp(1.0, 900);
    projected[0] = 1.0e-20;
    projected[1] = 0.0;
    projected[2] = 0.0;
    projected[3] = 0.0;
    const double overflow_before[4]
          = { projected[0], projected[1], projected[2], projected[3] };
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_newton_project_admissible(
                &overflow_params, &overflow_metric, projected),
          ghl_error_m1_implicit_admissibility, "overflowing admissibility projection",
          710);
    for(int component = 0; component < 4; ++component) {
      M1_TEST_REQUIRE_CLOSE(
            projected[component], overflow_before[component], 0.0, 0.0,
            "transactional overflow projection", 710);
    }
  }

  ghl_metric_quantities invalid_metric = *metric;
  invalid_metric.sqrt_detgamma = 0.0;
  projected[0] = unchanged[0];
  projected[1] = unchanged[1];
  projected[2] = unchanged[2];
  projected[3] = unchanged[3];
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_newton_project_admissible(m1_params, &invalid_metric, projected),
        ghl_error_m1_invalid_metric, "invalid-metric admissibility projection", 710);
  const double invalid_volumes[] = { NAN, -1.0, INFINITY };
  for(size_t variant = 0; variant < sizeof(invalid_volumes) / sizeof(invalid_volumes[0]);
      ++variant) {
    invalid_metric = *metric;
    invalid_metric.sqrt_detgamma = invalid_volumes[variant];
    projected[0] = unchanged[0];
    projected[1] = unchanged[1];
    projected[2] = unchanged[2];
    projected[3] = unchanged[3];
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_newton_project_admissible(m1_params, &invalid_metric, projected),
          ghl_error_m1_invalid_metric, "nonfinite admissibility projection volume", 710);
    for(int component = 0; component < 4; ++component) {
      M1_TEST_REQUIRE_CLOSE(
            projected[component], unchanged[component], 0.0, 0.0,
            "transactional admissibility volume", 710);
    }
  }
  for(int component = 0; component < 4; ++component) {
    M1_TEST_REQUIRE_CLOSE(
          projected[component], unchanged[component], 0.0, 0.0,
          "transactional admissibility projection", 710);
  }
}

typedef struct {
  int calls;
  int num_failures;
  int failure_calls[5];
  ghl_error_codes_t failure_errors[5];
  int backtracking_call;
  int projection_call;
  int closure_fallback_call;
} scripted_neutrino_schedule;

static ghl_error_codes_t scripted_neutrino_step(
      const void *context,
      const double dt_sub,
      const double U_in[4],
      double U_out[4],
      ghl_m1_newton_diagnostics *diagnostics,
      bool *closure_fallback_observed) {
  scripted_neutrino_schedule *script = (scripted_neutrino_schedule *)context;
  const int call = ++script->calls;
  *diagnostics = (ghl_m1_newton_diagnostics){
    .iterations = 2,
    .backtracks = call == script->backtracking_call ? 1 : 0,
    .used_projection = call == script->projection_call,
    .residual_max_norm = 10.0 + call,
    .residual_weighted_merit = 20.0 + call,
  };
  *closure_fallback_observed = call == script->closure_fallback_call;
  for(int component = 0; component < 4; ++component) {
    U_out[component] = U_in[component];
  }
  U_out[0] += dt_sub;

  for(int failure = 0; failure < script->num_failures; ++failure) {
    if(call == script->failure_calls[failure]) {
      return script->failure_errors[failure];
    }
  }
  return ghl_success;
}

static void test_neutrino_schedule_driver(void) {
  const double U_in[4] = { 3.0, 0.25, -0.125, 0.0625 };
  const double dt = 0.4;
  ghl_m1_neutrino_schedule_result result;
  const double *volatile null_U = NULL;
  ghl_m1_neutrino_schedule_result *volatile null_result = NULL;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_run_schedules(
              false, dt, null_U, scripted_neutrino_step, NULL, &result),
        ghl_error_m1_null_pointer, "null schedule input", 789);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_run_schedules(false, dt, U_in, NULL, NULL, &result),
        ghl_error_m1_null_pointer, "null schedule callback", 789);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_run_schedules(
              false, dt, U_in, scripted_neutrino_step, NULL, null_result),
        ghl_error_m1_null_pointer, "null schedule result", 789);

  scripted_neutrino_schedule primary = { 0 };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_run_schedules(
              false, dt, U_in, scripted_neutrino_step, &primary, &result),
        ghl_success, "primary scripted neutrino schedule", 790);
  M1_TEST_REQUIRE(
        primary.calls == 1 && result.successful_substeps == 1
              && result.last_schedule_substeps == 1 && result.total_iterations == 2
              && result.total_backtracks == 0 && result.residual_max_norm == 11.0
              && result.residual_scaled_norm == 21.0
              && result.solution_path_flags
                       == (ghl_m1_solution_path_primary_convergence
                           | ghl_m1_solution_path_endpoint_acceptance),
        "primary schedule diagnostics or path flags were wrong", 790);
  M1_TEST_REQUIRE_CLOSE(
        result.U_final[0], U_in[0] + dt, 0.0, 0.0, "primary schedule endpoint", 790);

  const ghl_error_codes_t retryable_errors[] = {
    ghl_error_m1_implicit_admissibility,
    ghl_error_m1_invalid_implicit_jacobian,
    ghl_error_m1_implicit_solve_failure,
  };
  for(size_t retry = 0; retry < sizeof(retryable_errors) / sizeof(retryable_errors[0]);
      ++retry) {
    scripted_neutrino_schedule script = {
      .num_failures = 1,
      .failure_calls = { 1 },
      .failure_errors = { retryable_errors[retry] },
      .backtracking_call = 1,
      .projection_call = 1,
      .closure_fallback_call = 1,
    };
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_neutrino_run_schedules(
                false, dt, U_in, scripted_neutrino_step, &script, &result),
          ghl_success, "retryable scripted neutrino schedule", 791 + (int)retry);
    M1_TEST_REQUIRE(
          script.calls == 3 && result.successful_substeps == 2
                && result.last_schedule_substeps == 2 && result.total_iterations == 4
                && result.total_backtracks == 0
                && (result.solution_path_flags & ghl_m1_solution_path_substepping)
                && (result.solution_path_flags
                    & ghl_m1_solution_path_line_search_backtracking)
                && (result.solution_path_flags & ghl_m1_solution_path_projection)
                && (result.solution_path_flags & ghl_m1_solution_path_closure_fallback)
                && (result.solution_path_flags
                    & ghl_m1_solution_path_endpoint_acceptance),
          "retry schedule lost an event or successful-step diagnostic",
          791 + (int)retry);
    M1_TEST_REQUIRE_CLOSE(
          result.U_final[0], U_in[0] + dt, 0.0, 8.0e-16, "retry schedule endpoint",
          791 + (int)retry);
    M1_TEST_REQUIRE_CLOSE(
          result.residual_max_norm, 13.0, 0.0, 0.0, "retry schedule residual maximum",
          791 + (int)retry);
    M1_TEST_REQUIRE_CLOSE(
          result.residual_scaled_norm, 23.0, 0.0, 0.0, "retry schedule residual merit",
          791 + (int)retry);
  }

  scripted_neutrino_schedule hard_failure = {
    .num_failures = 1,
    .failure_calls = { 1 },
    .failure_errors = { ghl_error_m1_invalid_metric },
  };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_run_schedules(
              false, dt, U_in, scripted_neutrino_step, &hard_failure, &result),
        ghl_error_m1_invalid_metric, "nonretryable scripted neutrino schedule", 795);
  M1_TEST_REQUIRE(
        hard_failure.calls == 1 && result.successful_substeps == 0
              && memcmp(result.U_final, U_in, sizeof(U_in)) == 0,
        "nonretryable schedule continued or published an endpoint", 795);

  scripted_neutrino_schedule terminal = {
    .num_failures = 5,
    .failure_calls = { 1, 3, 7, 15, 31 },
    .failure_errors
    = { ghl_error_m1_implicit_admissibility, ghl_error_m1_invalid_implicit_jacobian,
        ghl_error_m1_implicit_solve_failure, ghl_error_m1_implicit_admissibility,
        ghl_error_m1_implicit_solve_failure },
    .backtracking_call = 2,
    .projection_call = 3,
    .closure_fallback_call = 4,
  };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_run_schedules(
              false, dt, U_in, scripted_neutrino_step, &terminal, &result),
        ghl_success, "exhausted scripted neutrino schedule", 796);
  const unsigned int terminal_flags
        = ghl_m1_solution_path_substepping | ghl_m1_solution_path_terminal_failure
          | ghl_m1_solution_path_line_search_backtracking
          | ghl_m1_solution_path_projection | ghl_m1_solution_path_closure_fallback;
  M1_TEST_REQUIRE(
        terminal.calls == 31 && result.successful_substeps == 0
              && result.last_schedule_substeps == 16 && result.total_iterations == 0
              && result.total_backtracks == 0
              && result.solution_path_flags == terminal_flags
              && memcmp(result.U_final, U_in, sizeof(U_in)) == 0,
        "exhausted schedule lost diagnostics or changed its input state", 796);
}

/*
 * Failed thin updates must leave the input and diagnostics intact even when
 * the failure occurs after the explicit E/F increment has been computed.
 */
static void test_repair_budget_overflow(
      const ghl_m1_parameters *params,
      const ghl_metric_quantities *metric) {
  const ghl_m1_neutrino_parameters nu = { .N_floor = 1. };
  for(int i = 0; i < 3; ++i) {
    ghl_m1_neutrino_state state = { .E = 1. };
    ghl_m1_neutrino_diagnostics diag = { 0 }, before;
    if(i == 0) {
      state.N = -DBL_MAX;
      diag.repair_dN = DBL_MAX;
    }
    else if(i == 1) {
      state.E = -DBL_MAX;
      diag.repair_dE = DBL_MAX;
    }
    else {
      state.F[2] = 0.5 * DBL_MAX;
      diag.repair_dF[2] = DBL_MAX;
    }
    ghl_m1_neutrino_state original, repaired = state;
    memcpy(&original, &state, sizeof state);
    memcpy(&before, &diag, sizeof diag);
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_repair_neutrino_state(params, &nu, metric, &repaired, NULL),
          ghl_success, "repair without accumulated diagnostics", i);
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_repair_neutrino_state(params, &nu, metric, &state, &diag),
          ghl_error_m1_invalid_state, "overflow in accumulated repair magnitude", i);
    M1_TEST_REQUIRE(
          !memcmp(&diag, &before, sizeof diag)
                && !memcmp(&state, &original, sizeof state),
          "repair overflow changed state or diagnostics", i);
  }
}

static void test_number_current_boundaries(void) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  const ghl_m1_neutrino_parameters nu = { 0 };
  ghl_m1_neutrino_state state = { 0 };
  ghl_m1_comoving moments = { 0 };
  const double rest[3] = { 0 };
  const ghl_m1_closure closure = { 0 };
  ghl_m1_neutrino_current current = { .Gamma_N = 7. };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_build_current_with_pressure(
              NULL, &metric, &nu, &state, &moments, &closure, rest, 1., &current),
        ghl_error_m1_null_pointer, "pressure projection needs primitives", 0);
  // A single residual moment rules out the exact vacuum normalization.
  double *fields[]
        = { &state.N,   &state.E,    &state.F[0],    &state.F[1],    &state.F[2],
            &moments.J, &moments.Hn, &moments.HU[0], &moments.HU[1], &moments.HU[2] };
  for(int i = 0; i < 10; ++i) {
    *fields[i] = fields[i] == &moments.J ? -DBL_MIN : DBL_MIN;
    M1_TEST_REQUIRE_ERROR(
          m1_test_neutrino_build_current_from_moments(
                &metric, &nu, &state, &moments, rest, 1., &current),
          ghl_error_m1_invalid_state, "inconsistent vacuum moments", i);
    M1_TEST_REQUIRE(current.Gamma_N == 7., "invalid vacuum published current", i);
    *fields[i] = 0.;
  }
  // An inconsistent inverse metric can invalidate the alignment test.
  // The direct pressure projection must still reject a spacelike current.
  const ghl_primitive_quantities prims = { .vU = { .9375 } };
  state = (ghl_m1_neutrino_state){ .N = 1., .E = 1., .F = { .75 } };
  moments = (ghl_m1_comoving){ .J = 1., .Hn = 2. };
  for(int i = 0; i < 2; ++i) {
    metric.gammaUU[0][0] = i == 0 ? -1. : .25;
    ghl_m1_closure pressure = { .P = { { 1. } } };
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_neutrino_build_current_with_pressure(
                &prims, &metric, &nu, &state, &moments, &pressure, prims.vU,
                1. / sqrt(1. - .9375 * .9375), &current),
          ghl_error_m1_invalid_state, "spacelike projected number current", i);
    M1_TEST_REQUIRE(current.Gamma_N == 7., "spacelike projection published current", i);
  }
}

static void test_coordinate_number_flux_range(void) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_m1_neutrino_state state = { .N = .25 };
  double velocity[3] = { .5 };
  M1_TEST_REQUIRE(
        ghl_m1_neutrino_coordinate_number_flux(&metric, &state, 0, .125, velocity)
              == .125,
        "zero energy must avoid F/E", 0);
  state.E = 1.;
  M1_TEST_REQUIRE(
        ghl_m1_neutrino_coordinate_number_flux(&metric, &state, 0, .1, velocity) == .1,
        "independent diffusive flux was lost", 1);
  velocity[0] = metric.betaU[0] = 1.;
  M1_TEST_REQUIRE(
        ghl_m1_neutrino_coordinate_number_flux(&metric, &state, 0, .25, velocity) == 0.,
        "null transport cannot use a fluid rest frame", 2);
  // Scaling E by 1/2 would make the normal component subnormal.
  metric.betaU[0] = 0.;
  state.F[0] = velocity[0] = DBL_MIN;
  M1_TEST_REQUIRE(
        ghl_m1_neutrino_coordinate_number_flux(
              &metric, &state, 0, .25 * DBL_MIN, velocity)
              == .25 * DBL_MIN,
        "subnormal scaled normal flux", 3);
  // The energy flux overflows before multiplication by N/E.
  metric.lapse = DBL_MAX;
  metric.betaU[0] = -DBL_MAX;
  state.E = 1.5;
  state.F[0] = .75;
  velocity[0] = .5;
  M1_TEST_REQUIRE(
        ghl_m1_neutrino_coordinate_number_flux(&metric, &state, 0, .125, velocity)
              == .375 * DBL_MAX,
        "finite coordinate number flux lost to energy overflow", 4);
}

static void test_neutrino_implicit_partial_branches(
      const ghl_m1_parameters *params,
      const ghl_metric_quantities *metric) {
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  prims.vU[1] = 0.2;
  ghl_m1_neutrino_parameters nu;
  make_neutrino_parameters(&nu);
  ghl_m1_neutrino_rates rates;
  make_jacobian_rates(1.0, &rates);
  const ghl_m1_neutrino_state state = { .N = 1.0, .E = 1.0 };

  double used_delta = 7.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_finite_difference_delta(-DBL_MAX, DBL_MAX, NULL),
        ghl_error_m1_null_pointer, "null finite-difference displacement output", 790);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_finite_difference_delta(-DBL_MAX, DBL_MAX, &used_delta),
        ghl_error_m1_invalid_implicit_jacobian,
        "overflowing finite-difference displacement", 790);
  M1_TEST_REQUIRE(
        used_delta == 7.0, "invalid finite-difference displacement changed its output",
        790);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_finite_difference_delta(-0.25, 0.5, &used_delta), ghl_success,
        "finite-difference displacement", 790);
  M1_TEST_REQUIRE(used_delta == 0.75, "finite-difference displacement was wrong", 790);
  // Each member is an independent public required pointer.
  for(int missing = 0; missing < 10; ++missing) {
    ghl_m1_neutrino_state output = state;
    ghl_m1_neutrino_exchange exchange = { 0 };
    ghl_m1_implicit_solve_diagnostics solve = { 0 };
    ghl_m1_neutrino_diagnostics diagnostics = { 0 };
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_solve_neutrino_implicit_homogeneous_update_with_number_policy(
                missing == 0 ? NULL : params, missing == 1 ? NULL : &nu,
                missing == 2 ? NULL : metric, missing == 3 ? NULL : &prims,
                missing == 4 ? NULL : &rates, 0.1, 1.0, -1.0,
                missing == 5 ? NULL : &state, missing == 6 ? NULL : &output,
                missing == 7 ? NULL : &exchange, missing == 8 ? NULL : &solve,
                missing == 9 ? NULL : &diagnostics),
          ghl_error_m1_null_pointer, "implicit required pointer", 792 + missing);
    M1_TEST_REQUIRE(
          output.N == state.N && output.E == state.E && diagnostics.source_failures == 0,
          "null-pointer solve published output", 792 + missing);
  }

  const struct {
    double dt, baryons, lapse;
  } invalid_scalars[] = {
    { -1.0, 1.0, 1.0 }, { 0.1, NAN, 1.0 }, { 0.1, 0.0, 1.0 }, { 0.1, 1.0, -1.0 }
  };
  for(size_t i = 0; i < sizeof(invalid_scalars) / sizeof(invalid_scalars[0]); ++i) {
    ghl_metric_quantities bad_metric = *metric;
    bad_metric.lapse = invalid_scalars[i].lapse;
    ghl_m1_neutrino_state output;
    ghl_m1_neutrino_exchange exchange;
    ghl_m1_neutrino_diagnostics diagnostics = { 0 };
    int thin = -1;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_try_neutrino_explicit_thin_update_with_diagnostics(
                params, &nu, &bad_metric, &prims, &rates, invalid_scalars[i].dt,
                invalid_scalars[i].baryons, &state, &thin, &output, &exchange,
                &diagnostics),
          ghl_error_m1_invalid_state, "thin invalid scalar", 802);
    M1_TEST_REQUIRE(
          output.N == state.N && output.E == state.E && thin == 0
                && exchange.dE_rad == 0.0 && diagnostics.source_failures == 0,
          "thin invalid scalar published update", 802);
  }

  // Finite source terms can still overflow when multiplied by the timestep
  // and transformed back to the lab-frame E/F update.
  ghl_primitive_quantities moving_prims = prims;
  moving_prims.vU[0] = 0.75; /* v_x = 0.6 in the flat metric. */
  ghl_m1_neutrino_rates thin_overflow_rates = { 0 };
  thin_overflow_rates.species = ghl_m1_neutrino_nux;
  thin_overflow_rates.kappa_a_N = 0.0;
  thin_overflow_rates.kappa_a_E = 0.5;
  thin_overflow_rates.kappa_s = 0.0;
  thin_overflow_rates.kappa_tr = 0.5;
  thin_overflow_rates.n_eq = DBL_MAX;
  thin_overflow_rates.J_eq = DBL_MAX;
  thin_overflow_rates.mean_energy = 1.0;
  thin_overflow_rates.eta_E = 0.5 * DBL_MAX;
  ghl_m1_neutrino_state output = state;
  ghl_m1_neutrino_exchange exchange = { .dE_rad = 9.0, .dYe_matter = 8.0 };
  ghl_m1_neutrino_diagnostics thin_diagnostics = {
    .source_failures = 3,
    .repair_dN = 2.0,
  };
  const ghl_m1_neutrino_diagnostics thin_diagnostics_before = thin_diagnostics;
  int thin = -1;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_try_neutrino_explicit_thin_update_with_diagnostics(
              params, &nu, metric, &moving_prims, &thin_overflow_rates, 1.75, 1.0,
              &state, &thin, &output, &exchange, &thin_diagnostics),
        ghl_error_m1_invalid_state, "thin E/F increment overflow", 821);
  M1_TEST_REQUIRE(
        thin == 1 && output.E == state.E && output.N == state.N
              && output.F[0] == state.F[0] && exchange.dE_rad == 0.0
              && exchange.dYe_matter == 0.0
              && memcmp(
                       &thin_diagnostics, &thin_diagnostics_before,
                       sizeof(thin_diagnostics))
                       == 0,
        "thin E/F overflow changed state, exchange, or diagnostics", 821);

  // Absorption can leave E/F finite but below the strict J_floor required by
  // a fresh endpoint current. The first E/F repair does not impose J_floor.
  ghl_primitive_quantities rest_prims = prims;
  rest_prims.vU[1] = 0.0;
  ghl_m1_neutrino_parameters floor_nu = nu;
  floor_nu.J_floor = 0.75;
  ghl_m1_neutrino_rates endpoint_floor_rates = { 0 };
  endpoint_floor_rates.species = ghl_m1_neutrino_nux;
  endpoint_floor_rates.kappa_a_E = 1.0;
  endpoint_floor_rates.kappa_tr = 1.0;
  endpoint_floor_rates.mean_energy = 1.0;
  endpoint_floor_rates.kappa_a_N = 0.0;
  output = state;
  exchange = (ghl_m1_neutrino_exchange){ .dE_rad = 9.0, .dYe_matter = 8.0 };
  thin_diagnostics = thin_diagnostics_before;
  thin = -1;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_try_neutrino_explicit_thin_update_with_diagnostics(
              params, &floor_nu, metric, &rest_prims, &endpoint_floor_rates, 0.5, 1.0,
              &state, &thin, &output, &exchange, &thin_diagnostics),
        ghl_error_m1_invalid_state, "thin endpoint below J floor", 822);
  M1_TEST_REQUIRE(
        thin == 1 && output.E == state.E && output.N == state.N && exchange.dE_rad == 0.0
              && exchange.dYe_matter == 0.0
              && memcmp(
                       &thin_diagnostics, &thin_diagnostics_before,
                       sizeof(thin_diagnostics))
                       == 0,
        "J-floor current failure changed state, exchange, or diagnostics", 822);

  // Align the fluid velocity with the flux: these lab-frame E/F values are
  // isotropic in the comoving frame and give Gamma_N = 1.25. The number
  // endpoint then exceeds DBL_MAX with otherwise valid frozen rates.
  ghl_primitive_quantities number_prims = prims;
  number_prims.vU[0] = 0.6;
  number_prims.vU[1] = 0.0;
  const ghl_m1_neutrino_state moving_isotropic = {
    .N = 1.0,
    .E = 1.75,
    .F = { 1.25, 0.0, 0.0 },
  };
  ghl_m1_neutrino_rates number_overflow_rates = { 0 };
  number_overflow_rates.species = ghl_m1_neutrino_nux;
  number_overflow_rates.kappa_a_N = 1.0;
  number_overflow_rates.kappa_a_E = 0.0;
  number_overflow_rates.kappa_s = 0.0;
  number_overflow_rates.kappa_tr = 0.0;
  number_overflow_rates.n_eq = DBL_MAX;
  number_overflow_rates.J_eq = DBL_MAX;
  number_overflow_rates.mean_energy = 1.0;
  number_overflow_rates.eta_N = DBL_MAX;
  ghl_m1_neutrino_current endpoint_number_current;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_derive_current(
              params, &nu, metric, &number_prims, &moving_isotropic,
              &endpoint_number_current),
        ghl_success, "number-overflow input current", 823);
  double endpoint_number_candidate = 7.0;
  bool endpoint_number_projected = true;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_update_endpoint_number_with_policy(
              &nu, &number_overflow_rates, 10.0, 10.0, -1.0, &moving_isotropic,
              &endpoint_number_current, &endpoint_number_candidate,
              &endpoint_number_projected),
        ghl_error_m1_invalid_state, "unrepresentable thin number endpoint", 823);
  M1_TEST_REQUIRE(
        endpoint_number_candidate == 7.0 && !endpoint_number_projected,
        "unrepresentable number update changed its outputs", 823);
  output = moving_isotropic;
  exchange = (ghl_m1_neutrino_exchange){ .dE_rad = 9.0, .dYe_matter = 8.0 };
  thin_diagnostics = thin_diagnostics_before;
  thin = -1;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_try_neutrino_explicit_thin_update_with_diagnostics(
              params, &nu, metric, &number_prims, &number_overflow_rates, 10.0, 1.0,
              &moving_isotropic, &thin, &output, &exchange, &thin_diagnostics),
        ghl_error_m1_invalid_state, "thin number endpoint overflow", 823);
  M1_TEST_REQUIRE(
        thin == 1 && output.E == moving_isotropic.E && output.N == moving_isotropic.N
              && output.F[0] == moving_isotropic.F[0] && exchange.dE_rad == 0.0
              && exchange.dYe_matter == 0.0
              && memcmp(
                       &thin_diagnostics, &thin_diagnostics_before,
                       sizeof(thin_diagnostics))
                       == 0,
        "number endpoint overflow changed state, exchange, or diagnostics", 823);

  // A representable number endpoint may still overflow its coordinate
  // number flux when the inverse spatial metric amplifies transport velocity.
  ghl_metric_quantities small_metric = *metric;
  small_metric.gammaDD[0][0] = 1.0e-4;
  small_metric.gammaUU[0][0] = 1.0e4;
  small_metric.detgamma = 1.0e-4;
  small_metric.sqrt_detgamma = 1.0e-2;
  ghl_m1_neutrino_state current_overflow_state = {
    .N = 1.0,
    .E = 1.0,
    .F = { 0.005, 0.0, 0.0 },
  };
  ghl_m1_neutrino_rates current_overflow_rates = { 0 };
  current_overflow_rates.species = ghl_m1_neutrino_nux;
  current_overflow_rates.kappa_a_N = 1.0;
  current_overflow_rates.kappa_a_E = 0.0;
  current_overflow_rates.kappa_s = 0.0;
  current_overflow_rates.kappa_tr = 0.0;
  current_overflow_rates.n_eq = 0x1p1023;
  current_overflow_rates.J_eq = 1.0;
  current_overflow_rates.mean_energy = 0x1p-1023;
  current_overflow_rates.eta_N = 0x1p1023;
  output = current_overflow_state;
  exchange = (ghl_m1_neutrino_exchange){ .dE_rad = 9.0, .dYe_matter = 8.0 };
  thin_diagnostics = thin_diagnostics_before;
  thin = -1;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_try_neutrino_explicit_thin_update_with_diagnostics(
              params, &nu, &small_metric, &rest_prims, &current_overflow_rates, 1.0, 1.0,
              &current_overflow_state, &thin, &output, &exchange, &thin_diagnostics),
        ghl_error_m1_invalid_state, "thin endpoint current overflow", 824);
  M1_TEST_REQUIRE(
        thin == 1 && output.E == current_overflow_state.E
              && output.N == current_overflow_state.N
              && output.F[0] == current_overflow_state.F[0] && exchange.dE_rad == 0.0
              && exchange.dYe_matter == 0.0
              && memcmp(
                       &thin_diagnostics, &thin_diagnostics_before,
                       sizeof(thin_diagnostics))
                       == 0,
        "endpoint-current overflow changed state, exchange, or diagnostics", 824);

  // Electron charged-current exchange is finite before division by a positive
  // subnormal baryon density, but the matter increment is not representable.
  ghl_m1_neutrino_rates exchange_overflow_rates = { 0 };
  exchange_overflow_rates.species = ghl_m1_neutrino_nue;
  exchange_overflow_rates.lepton_weight = 1.0;
  exchange_overflow_rates.kappa_a_N = 1.0;
  exchange_overflow_rates.eta_N = 2.0;
  exchange_overflow_rates.kappa_a_N_cc = 1.0;
  exchange_overflow_rates.eta_N_cc = 2.0;
  exchange_overflow_rates.kappa_a_E = 0.0;
  exchange_overflow_rates.kappa_s = 0.0;
  exchange_overflow_rates.kappa_tr = 0.0;
  exchange_overflow_rates.n_eq = 2.0;
  exchange_overflow_rates.J_eq = 2.0;
  exchange_overflow_rates.mean_energy = 1.0;
  output = state;
  exchange = (ghl_m1_neutrino_exchange){ .dE_rad = 9.0, .dYe_matter = 8.0 };
  thin_diagnostics = thin_diagnostics_before;
  thin = -1;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_try_neutrino_explicit_thin_update_with_diagnostics(
              params, &nu, metric, &rest_prims, &exchange_overflow_rates, 1.0,
              nextafter(0.0, 1.0), &state, &thin, &output, &exchange, &thin_diagnostics),
        ghl_error_m1_invalid_state, "thin exchange overflow", 825);
  M1_TEST_REQUIRE(
        thin == 1 && output.E == state.E && output.N == state.N && exchange.dE_rad == 0.0
              && exchange.dYe_matter == 0.0
              && memcmp(
                       &thin_diagnostics, &thin_diagnostics_before,
                       sizeof(thin_diagnostics))
                       == 0,
        "exchange overflow changed state, exchange, or diagnostics", 825);

  // The zero-flux predictor forms lapse*dt*sqrt(gamma) before the Newton
  // driver checks the metric. If the product is negative, the predictor
  // must leave the initial guess at U_in.
  ghl_metric_quantities negative_lapse_metric = *metric;
  negative_lapse_metric.lapse = -1.0;
  const double predictor_input[4] = { 1.0, 0.0, 0.0, 0.0 };
  double predictor_guess[4] = { -1.0, -2.0, -3.0, -4.0 };
  bool predictor_fallback = true;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_build_EF_initial_guess(
              params, &negative_lapse_metric, &rest_prims, &rates, 0.1, predictor_input,
              predictor_guess, &predictor_fallback),
        ghl_error_m1_invalid_state, "negative predictor lapse product", 826);
  M1_TEST_REQUIRE(
        memcmp(predictor_guess, predictor_input, sizeof(predictor_input)) == 0
              && !predictor_fallback,
        "negative predictor product changed the guess or fallback state", 826);
  const double unchanged_output[4] = { -1.0, -2.0, -3.0, -4.0 };
  double newton_output[4];
  memcpy(newton_output, unchanged_output, sizeof(newton_output));
  ghl_m1_newton_diagnostics newton_diagnostics;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_attempt_EF_newton_step(
              params, &negative_lapse_metric, &rest_prims, &rates, 0.1, predictor_input,
              newton_output, &newton_diagnostics, &predictor_fallback),
        ghl_error_m1_invalid_metric, "negative metric after predictor rejection", 826);
  M1_TEST_REQUIRE(
        memcmp(newton_output, unchanged_output, sizeof(newton_output)) == 0,
        "Newton published output after negative predictor metric", 826);

  // The predictor's conserved value can remain finite while division by a
  // small but valid volume makes the undensitized trial energy overflow.
  ghl_metric_quantities half_volume_metric = *metric;
  half_volume_metric.gammaDD[0][0] = 0.25;
  half_volume_metric.gammaUU[0][0] = 4.0;
  half_volume_metric.detgamma = 0.25;
  half_volume_metric.sqrt_detgamma = 0.5;
  ghl_m1_neutrino_rates predictor_overflow_rates = { 0 };
  predictor_overflow_rates.species = ghl_m1_neutrino_nux;
  predictor_overflow_rates.kappa_a_N = 0.0;
  predictor_overflow_rates.kappa_a_E = 1.0;
  predictor_overflow_rates.kappa_s = 0.0;
  predictor_overflow_rates.kappa_tr = 1.0;
  predictor_overflow_rates.n_eq = DBL_MAX;
  predictor_overflow_rates.J_eq = DBL_MAX;
  predictor_overflow_rates.mean_energy = 1.0;
  predictor_overflow_rates.eta_E = DBL_MAX;
  const double densitized_guess_input[4] = { 0.5, 0.0, 0.0, 0.0 };
  double densitized_initial_guess[4] = { -1.0, -2.0, -3.0, -4.0 };
  predictor_fallback = true;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_build_EF_initial_guess(
              params, &half_volume_metric, &rest_prims, &predictor_overflow_rates, 2.0,
              densitized_guess_input, densitized_initial_guess, &predictor_fallback),
        ghl_success, "overflowing undensitized predictor fallback", 827);
  M1_TEST_REQUIRE(
        memcmp(
              densitized_initial_guess, densitized_guess_input,
              sizeof(densitized_guess_input))
                    == 0
              && !predictor_fallback,
        "overflowing predictor did not restore its finite conserved input", 827);

  ghl_metric_quantities overflow_lapse_metric = *metric;
  overflow_lapse_metric.lapse = 2.0;
  ghl_m1_neutrino_state implicit_output = state;
  ghl_m1_neutrino_exchange implicit_exchange = { .dE_rad = 9.0, .dYe_matter = 8.0 };
  ghl_m1_implicit_solve_diagnostics solve_diagnostics;
  ghl_m1_neutrino_diagnostics implicit_diagnostics = { .source_failures = 4 };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_implicit_homogeneous_update(
              params, &nu, &overflow_lapse_metric, &rest_prims, &rates, DBL_MAX, 1.0,
              &state, &implicit_output, &implicit_exchange, &solve_diagnostics,
              &implicit_diagnostics),
        ghl_error_m1_invalid_state, "overflowing finite timestep-lapse product", 828);
  M1_TEST_REQUIRE(
        implicit_output.E == state.E && implicit_output.N == state.N
              && implicit_exchange.dE_rad == 0.0 && implicit_exchange.dYe_matter == 0.0
              && implicit_diagnostics.source_failures == 5
              && solve_diagnostics.fallback_substeps == 1,
        "overflowing timestep-lapse product published solve outputs", 828);

  for(int invalid = 0; invalid < 3; ++invalid) {
    ghl_m1_neutrino_state input = state;
    ghl_m1_neutrino_parameters selected_nu = nu;
    if(invalid == 0) {
      input.E = -1.0;
    }
    if(invalid == 1) {
      input.N = -1.0;
    }
    if(invalid == 2) {
      selected_nu.enforce_mean_energy_bounds = 1;
      selected_nu.mean_energy_min = 100.0;
    }
    ghl_m1_neutrino_state output;
    ghl_m1_neutrino_exchange exchange;
    ghl_m1_neutrino_diagnostics diagnostics = { 0 };
    int thin = 0;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_try_neutrino_explicit_thin_update_with_diagnostics(
                params, &selected_nu, metric, &prims, &rates, 0.1, 1.0, &input, &thin,
                &output, &exchange, &diagnostics),
          ghl_error_m1_invalid_state, "thin rejected endpoint", 804 + invalid);
    M1_TEST_REQUIRE(
          output.E == input.E && output.N == input.N && thin == 1
                && exchange.dE_rad == 0.0 && diagnostics.source_failures == 0,
          "thin rejected endpoint published update", 804 + invalid);
  }

  // Transverse flux suppresses the isotropic predictor just as longitudinal
  // flux does; the unmodified nonlinear residual must still converge.
  for(int direction = 1; direction < 3; ++direction) {
    double base[4] = { 1.0, 0.0, 0.0, 0.0 };
    base[direction + 1] = 0.1;
    double output[4];
    ghl_m1_newton_diagnostics diagnostics;
    bool fallback = false;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_neutrino_attempt_EF_newton_step(
                params, metric, &prims, &rates, 0.1, base, output, &diagnostics,
                &fallback),
          ghl_success, "transverse-flux implicit solve", 807 + direction);
    double residual[4];
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_neutrino_compute_implicit_residual_with_base(
                params, metric, &prims, &rates, 0.1, base, output, residual),
          ghl_success, "transverse-flux endpoint residual", 807 + direction);
    M1_TEST_REQUIRE(
          diagnostics.residual_weighted_merit <= 1.0,
          "transverse-flux solve did not converge", 807 + direction);
    for(int component = 0; component < 4; ++component) {
      M1_TEST_REQUIRE_CLOSE(
            residual[component], 0.0, 0.0,
            params->newton_absolute_tolerance
                  + params->newton_tolerance * fmax(base[0], output[0]),
            "transverse-flux residual", 807 + direction);
    }
  }

  // Predictor failure is advisory; Newton must still reject invalid inputs
  // without exposing a partially constructed initial guess as a solution.
  for(int invalid = 0; invalid < 4; ++invalid) {
    double base[4] = { 1.0, 0.0, 0.0, 0.0 };
    double dt = 0.1;
    ghl_metric_quantities selected_metric = *metric;
    ghl_m1_neutrino_rates selected_rates = rates;
    if(invalid == 0) {
      dt = NAN;
    }
    if(invalid == 1) {
      base[0] = NAN;
    }
    if(invalid == 2) {
      selected_metric.lapse = 2.0;
      dt = DBL_MAX;
    }
    if(invalid == 3) {
      selected_rates.eta_E = selected_rates.J_eq = 4.0;
      dt = DBL_MAX;
    }
    const double unchanged[4] = { -1.0, -2.0, -3.0, -4.0 };
    double output[4];
    memcpy(output, unchanged, sizeof(output));
    ghl_m1_newton_diagnostics diagnostics;
    bool fallback = false;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_neutrino_attempt_EF_newton_step(
                params, &selected_metric, &prims, &selected_rates, dt, base, output,
                &diagnostics, &fallback),
          ghl_error_m1_invalid_state, "invalid predictor input", 811 + invalid);
    M1_TEST_REQUIRE(
          memcmp(output, unchanged, sizeof(output)) == 0,
          "invalid predictor published a solution", 811 + invalid);
  }

  // The predictor checks the fixed metric before use. Each
  // invalid lapse or volume is checked separately.
  {
    const double invalid_predictor_metric[] = { NAN, 0.0, -1.0, INFINITY };
    const double predictor_base[4] = { 1.0, 0.0, 0.0, 0.0 };
    const double predictor_unchanged[4] = { -1.0, -2.0, -3.0, -4.0 };
    for(size_t variant = 0;
        variant < sizeof(invalid_predictor_metric) / sizeof(invalid_predictor_metric[0]);
        ++variant) {
      ghl_metric_quantities bad_predictor_metric = *metric;
      bad_predictor_metric.lapse = invalid_predictor_metric[variant];
      double output[4];
      memcpy(output, predictor_unchanged, sizeof(output));
      ghl_m1_newton_diagnostics diagnostics;
      bool fallback = false;
      M1_TEST_REQUIRE_ERROR(
            ghl_m1_neutrino_attempt_EF_newton_step(
                  params, &bad_predictor_metric, &prims, &rates, 0.1, predictor_base,
                  output, &diagnostics, &fallback),
            ghl_error_m1_invalid_metric, "invalid predictor lapse", 811);
      M1_TEST_REQUIRE(
            memcmp(output, predictor_unchanged, sizeof(output)) == 0,
            "invalid predictor lapse published a solution", 811);
      bad_predictor_metric = *metric;
      bad_predictor_metric.sqrt_detgamma = invalid_predictor_metric[variant];
      fallback = false;
      M1_TEST_REQUIRE_ERROR(
            ghl_m1_neutrino_attempt_EF_newton_step(
                  params, &bad_predictor_metric, &prims, &rates, 0.1, predictor_base,
                  output, &diagnostics, &fallback),
            ghl_error_m1_invalid_metric, "invalid predictor volume", 811);
      M1_TEST_REQUIRE(
            memcmp(output, predictor_unchanged, sizeof(output)) == 0,
            "invalid predictor volume published a solution", 811);
    }
  }

  ghl_m1_neutrino_current current = { .J = 1.0, .Gamma_N = 1.0 };
  ghl_m1_neutrino_diagnostics diagnostics = { 0 };
  rates.J_eq = 0.0;
  ghl_m1_neutrino_populate_mean_energy_diagnostics(
        &state, &current, &nu, &rates, &diagnostics);
  M1_TEST_REQUIRE(
        diagnostics.mean_energy_diag == 1.0 && diagnostics.mean_energy_consistent
              && !diagnostics.Jeq_over_neq_consistent,
        "zero equilibrium energy reported a consistent ratio", 803);
}

typedef struct {
  completion_record completion;
  int inadmissible_trials;
} trial_admissibility_record;

static void observe_trial_admissibility(
      void *context,
      const ghl_m1_solver_stage_t stage,
      const ghl_error_codes_t status,
      const double U[4],
      const double residual[4],
      const ghl_m1_newton_diagnostics *diagnostics) {
  trial_admissibility_record *record = context;
  if(stage == ghl_m1_solver_stage_residual && status == ghl_success && U[0] < 1.0) {
    record->inadmissible_trials++;
  }
  check_completion_event(&record->completion, stage, status, U, residual, diagnostics);
}

static void test_newton_independent_trial_admissibility(
      const ghl_m1_parameters *params,
      const ghl_metric_quantities *metric) {
  /*
   * A generic residual callback can evaluate an inadmissible trial
   * successfully. The driver must independently reject it. This affine
   * equation has its root below the energy floor; every trial lowers E
   * from the floor and is rejected without asking for projection.
   */
  ghl_m1_parameters floor_params = *params;
  floor_params.E_floor = 1.0;
  const affine_newton_context context = { .target = { -0.5, 0.0, 0.0, 0.0 } };
  trial_admissibility_record record = { 0 };
  const ghl_m1_newton_callbacks callbacks = { .residual = affine_newton_residual,
                                              .jacobian = affine_newton_jacobian,
                                              .observer = observe_trial_admissibility,
                                              .observer_context = &record };
  const double base[4] = { 1.0, 0.0, 0.0, 0.0 };
  double output[4] = { -7.0, -8.0, -9.0, -10.0 };
  double before[4];
  memcpy(before, output, sizeof(output));
  ghl_m1_newton_diagnostics diagnostics;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_newton_solve_4d(
              &floor_params, metric, &callbacks, &context, base, output, &diagnostics),
        ghl_error_m1_implicit_solve_failure, "independent trial admissibility", 798);
  M1_TEST_REQUIRE(
        memcmp(output, before, sizeof(output)) == 0 && record.inadmissible_trials > 0
              && !diagnostics.used_projection,
        "inadmissible successful callback published a trial", 798);
  M1_TEST_REQUIRE(
        record.completion.completed == 1
              && record.completion.result == ghl_error_m1_implicit_solve_failure,
        "inadmissible trial lost completion event", 798);
}

static void test_newton_callback_metric_rejection(
      const ghl_m1_parameters *params,
      const ghl_metric_quantities *metric) {
  const double invalid_volumes[] = { 0.0, -1.0, NAN, INFINITY };
  const double base[4] = { 1.0, 0.0, 0.0, 0.0 };
  for(size_t c = 0; c < sizeof(invalid_volumes) / sizeof(invalid_volumes[0]); ++c) {
    ghl_metric_quantities invalid_metric = *metric;
    invalid_metric.sqrt_detgamma = invalid_volumes[c];
    fixed_newton_context context = { 0 };
    set_identity_matrix(context.jacobian);
    // A finite nonpositive volume reaches the converged-iterate check.
    // A nonfinite volume gives infinite merit; a successful constant
    // residual then reaches the trial check and metric-error notification.
    context.residual[0] = isfinite(invalid_volumes[c]) ? 0.0 : 1.0;
    for(int observed = 0; observed < 2; ++observed) {
      completion_record completion = { 0 };
      const ghl_m1_newton_callbacks callbacks
            = { .residual = fixed_newton_residual,
                .jacobian = fixed_newton_jacobian,
                .observer = observed ? check_completion_event : NULL,
                .observer_context = observed ? &completion : NULL };
      double output[4] = { -7.0, -8.0, -9.0, -10.0 };
      double before[4];
      memcpy(before, output, sizeof(output));
      ghl_m1_newton_diagnostics diagnostics;
      M1_TEST_REQUIRE_ERROR(
            ghl_m1_newton_solve_4d(
                  params, &invalid_metric, &callbacks, &context, base, output,
                  &diagnostics),
            ghl_error_m1_invalid_metric, "callback metric rejection", 799);
      M1_TEST_REQUIRE(
            memcmp(output, before, sizeof(output)) == 0,
            "invalid metric published a Newton trial", 799);
      if(observed) {
        M1_TEST_REQUIRE(
              completion.completed == 1
                    && completion.result == ghl_error_m1_invalid_metric,
              "metric failure lost completion notification", 799);
      }
    }
  }
}

static void check_analytic_frozen_jacobian(const ghl_m1_parameters *m1_params) {
  ghl_metric_quantities metrics[2];
  m1_setup_flat_metric(&metrics[0]);
  m1_setup_metric_anchor_B(&metrics[1]);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  prims.vU[1] = 0.2;
  ghl_m1_neutrino_rates rates;
  make_jacobian_rates(1.0, &rates);
  const double dt = 0.75;

  for(int m = 0; m < 2; ++m) {
    const ghl_m1_neutrino_implicit_context context = { .m1_params = m1_params,
                                                       .metric = &metrics[m],
                                                       .prims_frozen = &prims,
                                                       .rates = &rates };
    const double U[4] = { 1.0, 0.10, 0.23, -0.08 };
    double analytic[4][4];
    M1_TEST_REQUIRE(
          m1_test_implicit_jacobian_analytic(&context, dt, U, analytic),
          "regular moving state did not yield an analytic Jacobian", m);
    for(int column = 0; column < 4; ++column) {
      double plus[4], minus[4], rp[4], rm[4];
      memcpy(plus, U, sizeof(plus));
      memcpy(minus, U, sizeof(minus));
      // Use the centered truncation/roundoff balance, scaled by energy.
      const double step = cbrt(DBL_EPSILON) * U[0];
      plus[column] += step;
      minus[column] -= step;
      M1_TEST_REQUIRE_ERROR(
            ghl_m1_neutrino_compute_implicit_residual_validated(
                  &context, dt, U, plus, NULL, rp),
            ghl_success, "analytic comparison positive probe", m);
      M1_TEST_REQUIRE_ERROR(
            ghl_m1_neutrino_compute_implicit_residual_validated(
                  &context, dt, U, minus, NULL, rm),
            ghl_success, "analytic comparison negative probe", m);
      for(int row = 0; row < 4; ++row) {
        const double central = (rp[row] - rm[row]) / (plus[column] - minus[column]);
        // Use the same tolerances as the Fermi-Dirac tests.
        M1_TEST_REQUIRE_CLOSE(
              analytic[row][column], central, 3.0e-8, 3.0e-10,
              "analytic versus centered residual derivative", 10 * m + column);
      }
    }
  }

  ghl_m1_parameters legacy = *m1_params;
  legacy.comoving_minerbo = false;
  const ghl_m1_neutrino_implicit_context context = {
    .m1_params = &legacy, .metric = &metrics[0], .prims_frozen = &prims, .rates = &rates
  };
  const double zero_flux[4] = { 1.0, 0.0, 0.0, 0.0 };
  double jacobian[4][4] = { { 42.0 } }, before[4][4];
  memcpy(before, jacobian, sizeof(before));
  const double U[4] = { 1.0, 0.10, 0.23, -0.08 };
  for(int missing = 0; missing < 7; ++missing) {
    ghl_m1_neutrino_implicit_context trial
          = { .m1_params = missing == 1 ? NULL : m1_params,
              .metric = missing == 2 ? NULL : context.metric,
              .prims_frozen = missing == 3 ? NULL : &prims,
              .rates = missing == 4 ? NULL : &rates };
    M1_TEST_REQUIRE(
          !m1_test_implicit_jacobian_analytic(
                missing == 0 ? NULL : &trial, dt, missing == 5 ? NULL : U,
                missing == 6 ? NULL : jacobian)
                && memcmp(before, jacobian, sizeof before) == 0,
          "incomplete frozen Jacobian inputs published a matrix", missing);
  }
  const double invalid_step[] = { -dt, NAN };
  for(size_t i = 0; i < sizeof invalid_step / sizeof invalid_step[0]; ++i) {
    M1_TEST_REQUIRE(
          !m1_test_implicit_jacobian_analytic(&context, invalid_step[i], U, jacobian)
                && memcmp(before, jacobian, sizeof before) == 0,
          "invalid time step published a frozen Jacobian", (int)i);
  }
  const double invalid_trial[][4] = { { NAN, 0.0, 0.0, 0.0 }, { 1.0, 2.0, 0.0, 0.0 } };
  for(size_t i = 0; i < sizeof invalid_trial / sizeof invalid_trial[0]; ++i) {
    M1_TEST_REQUIRE(
          !m1_test_implicit_jacobian_analytic(&context, dt, invalid_trial[i], jacobian)
                && memcmp(before, jacobian, sizeof before) == 0,
          "invalid radiation trial published a frozen Jacobian", (int)i);
  }
  ghl_m1_neutrino_rates opaque = rates;
  opaque.kappa_tr = DBL_MAX;
  ghl_m1_neutrino_implicit_context stiff = context;
  stiff.rates = &opaque;
  M1_TEST_REQUIRE(
        !m1_test_implicit_jacobian_analytic(&stiff, 4.0, U, jacobian)
              && memcmp(before, jacobian, sizeof before) == 0,
        "unrepresentable frozen Jacobian changed its output", 0);
  M1_TEST_REQUIRE(
        !m1_test_implicit_jacobian_analytic(&context, dt, zero_flux, jacobian)
              && memcmp(before, jacobian, sizeof(before)) == 0,
        "nonregular closure published an analytic Jacobian", 2);
  double residual[4];
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_residual_validated(
              &context, dt, zero_flux, zero_flux, NULL, residual),
        ghl_success, "fallback base residual", 2);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_jacobian_validated(
              &context, dt, zero_flux, zero_flux, residual, jacobian),
        ghl_success, "fallback finite-difference Jacobian", 2);
}

static ghl_error_codes_t steep_newton_residual(
      const void *restrict context,
      const double U[4],
      double residual[4]) {
  int *evaluations = (int *)context;
  (*evaluations)++;
  residual[0] = U[0] - 2.0;
  residual[1] = 1.0 + U[1] + 2048.0 * U[1] * U[1];
  residual[2] = U[2];
  residual[3] = U[3];
  return ghl_success;
}

static ghl_error_codes_t steep_newton_jacobian(
      const void *restrict context,
      const double U[4],
      const double residual[4],
      double jacobian[4][4]) {
  scripted_identity_jacobian(context, U, residual, jacobian);
  jacobian[1][1] = 1.0 + 4096.0 * U[1];
  return ghl_success;
}

static void test_failed_line_search_diagnostics(
      const ghl_m1_parameters *params,
      const ghl_metric_quantities *metric) {
  int evaluations = 0;
  completion_record observed = { 0 };
  const ghl_m1_newton_callbacks callbacks = { .residual = steep_newton_residual,
                                              .jacobian = steep_newton_jacobian,
                                              .observer = check_completion_event,
                                              .observer_context = &observed };
  const double base[4] = { 2.0, 0.0, 0.0, 0.0 };
  double output[4];
  ghl_m1_newton_diagnostics diagnostics;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_newton_solve_4d(
              params, metric, &callbacks, &evaluations, base, output, &diagnostics),
        ghl_error_m1_implicit_solve_failure, "failed line search", 770);
  const int rejected_trials = evaluations - 1;
  M1_TEST_REQUIRE(
        rejected_trials > 0 && diagnostics.backtracks == rejected_trials
              && observed.completed == 1 && observed.backtracks == rejected_trials
              && diagnostics.iterations == 0 && diagnostics.residual_max_norm == 1.0,
        "failed line search lost its rejected trials or last accepted iterate", 770);
}

int main(void) {
  ghl_m1_parameters m1_params;
  ghl_error_codes_t error = ghl_m1_initialize_with_newton_tolerances(
        1.0e-10, 1.0e-30, 1.0e-6, 1.0e-6, 1.0e-8, 40, 1.0e-10, 1.0e-12, &m1_params);
  if(error != ghl_success) {
    ghl_error("ghl_m1_initialize_with_newton_tolerances returned %d\n", (int)error);
  }

  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  test_failed_line_search_diagnostics(&m1_params, &metric);
  check_analytic_frozen_jacobian(&m1_params);
  test_newton_independent_trial_admissibility(&m1_params, &metric);
  test_newton_callback_metric_rejection(&m1_params, &metric);
  test_neutrino_schedule_driver();
  test_repair_budget_overflow(&m1_params, &metric);
  test_number_current_boundaries();
  test_coordinate_number_flux_range();
  test_neutrino_implicit_partial_branches(&m1_params, &metric);
  test_public_newton_boundaries(&m1_params, &metric);
  test_newton_coverage_boundaries(&m1_params, &metric);
  // Repeat independent scenarios to establish the observer's success and
  // failure notifications without changing solver outcomes.
  check_observer_contract = true;
  test_public_newton_boundaries(&m1_params, &metric);
  test_newton_coverage_boundaries(&m1_params, &metric);
  check_observer_contract = false;
  ghl_primitive_quantities prims;
  // The reference residual and zero-flux columns use the original interpolation.
  m1_params.comoving_minerbo = false;
  make_primitives(&prims);
  prims.vU[1] = 0.2;
  ghl_m1_neutrino_parameters nu_params;
  make_neutrino_parameters(&nu_params);
  ghl_m1_neutrino_rates rates;
  make_jacobian_rates(1.0, &rates);

  ghl_m1_neutrino_state partial_zero_state;
  make_trigger_state(1.0, false, &partial_zero_state);
  double partial_U[4];
  m1_test_densitize(&metric, &partial_zero_state, partial_U);
  double partial_residual[4];
  compute_residual(
        &m1_params, &nu_params, &metric, &prims, &rates, &partial_zero_state, 1.0,
        partial_U, partial_residual, 100);
  M1_TEST_REQUIRE_CLOSE(
        partial_residual[2], -0.535304066609, 2.0e-10, 2.0e-12,
        "partial-zero transverse residual", 100);
  check_jacobian_against_independent_difference(
        &m1_params, &nu_params, &metric, &prims, &rates, &partial_zero_state, 1.0, 2,
        false, 101);
  check_centered_full_fy_column(
        &m1_params, &nu_params, &metric, &prims, &rates, &partial_zero_state);
  check_validated_context_equivalence(
        &m1_params, &nu_params, &metric, &prims, &rates, &partial_zero_state);
  check_invalid_fd_step_rejection(
        &m1_params, &nu_params, &metric, &prims, &rates, &partial_zero_state);
  check_finite_trial_displacement_overflow(&m1_params, &metric, &prims, &rates);

  ghl_m1_neutrino_state full_zero_state;
  make_trigger_state(1.0, true, &full_zero_state);
  check_full_zero_flux_columns(
        &m1_params, &nu_params, &metric, &prims, &rates, &full_zero_state, 1.0);

  // Keep this explicit reference check separate so a zero column cannot be
  // hidden by a common-rescaling assertion.
  double reference_U[4];
  m1_test_densitize(&metric, &partial_zero_state, reference_U);
  double reference_residual[4];
  compute_residual(
        &m1_params, &nu_params, &metric, &prims, &rates, &partial_zero_state, 1.0,
        reference_U, reference_residual, 302);
  double reference_jacobian[4][4] = { { 0.0 } };
  compute_jacobian(
        &m1_params, &nu_params, &metric, &prims, &rates, &partial_zero_state, 1.0,
        reference_U, reference_residual, reference_jacobian, 302);

  const double scales[3] = { 1.0e-4, 1.0, 1.0e4 };
  for(int scale_index = 0; scale_index < 3; ++scale_index) {
    ghl_m1_neutrino_rates scaled_rates;
    make_jacobian_rates(scales[scale_index], &scaled_rates);
    ghl_m1_neutrino_state scaled_state;
    make_trigger_state(scales[scale_index], false, &scaled_state);
    check_scaled_case(
          &m1_params, &nu_params, &metric, &prims, &scaled_rates, &scaled_state, 1.0,
          reference_jacobian[2][2]);
  }

  ghl_m1_neutrino_state boundary_state = partial_zero_state;
  boundary_state.F[0] = sqrt(1.0 - m1_params.epsilon_c) - 1.0e-11;
  check_jacobian_against_independent_difference(
        &m1_params, &nu_params, &metric, &prims, &rates, &boundary_state, 1.0, 1, true,
        500);

  check_public_convergence(
        &m1_params, &nu_params, &metric, &prims, &rates, &partial_zero_state);

  ghl_metric_quantities nonunit_metric;
  m1_setup_flat_metric(&nonunit_metric);
  nonunit_metric.gammaDD[0][0] = 4.0;
  nonunit_metric.gammaUU[0][0] = 0.25;
  nonunit_metric.detgamma = 4.0;
  nonunit_metric.sqrt_detgamma = 2.0;
  check_jacobian_against_independent_difference(
        &m1_params, &nu_params, &nonunit_metric, &prims, &rates, &partial_zero_state,
        1.0, 2, false, 600);
  ghl_m1_neutrino_state nonunit_full_zero_state;
  make_trigger_state(1.0, true, &nonunit_full_zero_state);
  check_public_convergence(
        &m1_params, &nu_params, &nonunit_metric, &prims, &rates,
        &nonunit_full_zero_state);

  ghl_info("M1 finite-difference Jacobian regression passed\n");
  return 0;
}
