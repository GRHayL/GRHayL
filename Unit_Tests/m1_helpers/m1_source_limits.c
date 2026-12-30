#include "../../GRHayL/Radiation/ghl_m1_utils.h"
#include "m1_source_checks.h"

#include <float.h>
#include <math.h>
#include <string.h>

/*
 * Preserve outputs when only a momentum source (rather than the energy
 * source) overflows.
 */
static void test_partial_source_line_boundaries(const ghl_m1_parameters *m1_params) {
  ghl_m1_neutrino_parameters params;
  make_neutrino_parameters(&params);
  ghl_m1_neutrino_rates rates;
  double number = -7.0;
  const ghl_m1_neutrino_state state = { .E = 1.0, .N = 1.0 };

  ghl_metric_quantities metric;
  ghl_initialize_metric(1.0, 0.0, 0.0, 0.0, 4.0, 0.0, 0.0, 1.0, 0.0, 1.0, &metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  make_rates(ghl_m1_neutrino_nux, 0.0, 0.0, DBL_MAX, 1.0, 1.0, 0.0, 0.0, &rates);
  const ghl_m1_neutrino_state flux_state
        = { .E = 2.0, .F = { 2.0, 0.0, 0.0 }, .N = 1.0 };
  const ghl_m1_sources sentinel = { .S_E = -7.0, .S = { -8.0, -9.0, -10.0 } };
  ghl_m1_sources sources = sentinel;
  number = -11.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_interaction_sources(
              m1_params, &params, &metric, &prims, &flux_state, &rates, &sources,
              &number),
        ghl_error_m1_invalid_state, "momentum-only source overflow", 4902);
  M1_TEST_REQUIRE(
        memcmp(&sources, &sentinel, sizeof(sources)) == 0 && number == -11.0,
        "momentum overflow changed outputs", 4902);

  // The explicit E/F endpoint can fall below the number-current floor;
  // the shortcut must withdraw that otherwise admissible partial update.
  m1_setup_flat_metric(&metric);
  params.J_floor = 0.9;
  make_rates(ghl_m1_neutrino_nux, 0.5, 0.5, 0.0, 0.1, 1.0, 0.0, 0.0, &rates);
  ghl_m1_neutrino_source_options options = branched_options();
  ghl_m1_neutrino_state output;
  ghl_m1_neutrino_exchange exchange;
  ghl_m1_neutrino_source_diagnostics diagnostics;
  ghl_m1_neutrino_diagnostics nd = { 0 };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              &options, m1_params, &params, &metric, &prims, &rates, &state, &state, 1.0,
              1.0, &output, &exchange, &diagnostics, &nd),
        ghl_error_m1_invalid_state, "thin endpoint below current floor", 4904);
  M1_TEST_REQUIRE(
        memcmp(&output, &state, sizeof(state)) == 0 && nd.source_failures == 1,
        "failed shortcut published partial endpoint", 4904);
  require_zero_exchange(&exchange, "failed shortcut exchange", 4904);

  prims.vU[0] = NAN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_interaction_sources(
              m1_params, &params, &metric, &prims, &flux_state, &rates, &sources,
              &number),
        ghl_error_m1_invalid_state, "interaction closure rejects invalid velocity",
        4903);
  M1_TEST_REQUIRE(
        memcmp(&sources, &sentinel, sizeof(sources)) == 0 && number == -11.0,
        "closure failure changed outputs", 4903);

  // The scaled closure remains representable at this energy, while the
  // subsequent unscaled comoving energy overflows for a moving fluid.
  prims.vU[0] = 0.8;
  const double large_energy = 0.2 * DBL_MAX;
  const ghl_m1_rad_state large_rad
        = { .E = large_energy, .F = { 0.1 * large_energy, 0.0, 0.0 } };
  ghl_m1_closure large_closure;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_closure_with_primitives(
              m1_params, &metric, &prims, &large_rad, &large_closure),
        ghl_success, "large-energy source closure", 4906);
  ghl_m1_comoving large_comoving;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_comoving_moments(
              m1_params, &metric, &prims, &large_rad, &large_closure, &large_comoving),
        ghl_error_m1_invalid_state, "large-energy comoving source moments", 4906);
  sources = sentinel;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_EF_interaction_sources_validated(
              m1_params, &metric, &prims, &large_rad, &rates, NULL, &sources),
        ghl_error_m1_invalid_state, "large-energy diagnostic source moments", 4906);
  M1_TEST_REQUIRE(
        memcmp(&sources, &sentinel, sizeof(sources)) == 0,
        "comoving source failure changed outputs", 4906);
}

static void
test_branched_nonrepresentable_projected_number(const ghl_m1_parameters *m1_params) {
  ghl_m1_neutrino_parameters params;
  make_neutrino_parameters(&params);
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  const ghl_m1_neutrino_state transport = { .E = 1.0, .N = 1.0 };
  const double true_min = nextafter(0.0, 1.0);

  for(int thick = 0; thick < 2; ++thick) {
    ghl_m1_neutrino_rates rates;
    make_rates(
          ghl_m1_neutrino_nux, 0.0, thick ? 1.0 : 0.0, thick ? 1.0 : 0.0, 1.0, true_min,
          0.0, 0.0, &rates);
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_validate_neutrino_rates(&rates, NULL), ghl_success,
          "projected-number fixture rates", 4910 + thick);
    ghl_m1_neutrino_source_options options = branched_options();
    options.thermalized_number_threshold = 0.0;
    ghl_m1_neutrino_state output = { 0 };
    ghl_m1_neutrino_exchange exchange;
    ghl_m1_neutrino_source_diagnostics diagnostics;
    ghl_m1_neutrino_diagnostics nd = { 0 };
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_solve_neutrino_source_update(
                &options, m1_params, &params, &metric, &prims, &rates, &transport,
                &transport, 2.0, 1.0, &output, &exchange, &diagnostics, &nd),
          ghl_error_m1_invalid_state, "branched projected number range", 4910 + thick);
    M1_TEST_REQUIRE(
          memcmp(&output, &transport, sizeof(output)) == 0
                && diagnostics.path == ghl_m1_neutrino_source_path_hard_failure
                && nd.source_failures == 1,
          "failed projected number published a state", 4910 + thick);
    require_zero_exchange(&exchange, "failed projected number exchange", 4910 + thick);
  }
}

static void test_thin_endpoint_number_current(const ghl_m1_parameters *m1_params) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  const ghl_primitive_quantities fluid = { .u0 = 1.25, .vU = { 0.6 } };
  ghl_m1_neutrino_parameters nu = { 0 };
  ghl_m1_neutrino_rates rates;
  make_rates(ghl_m1_neutrino_nux, 0., 0., 1., 1., 1., 0., 0., &rates);
  const ghl_m1_neutrino_state initial = { .E = 2.0, .F = { 1.8 }, .N = 1.0 };
  ghl_m1_neutrino_state result;
  ghl_m1_neutrino_exchange exchange;
  ghl_m1_neutrino_diagnostics diagnostics = { 0 };
  int selected = 0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_try_neutrino_explicit_thin_update_with_diagnostics(
              m1_params, &nu, &metric, &fluid, &rates, 0.5, 1.0, &initial, &selected,
              &result, &exchange, &diagnostics),
        ghl_success, "moving thin scattering update", 4912);
  M1_TEST_REQUIRE(
        selected == 1 && result.N == initial.N,
        "elastic scattering changed the radiation number", 4912);
  ghl_m1_neutrino_current before, after;
  ghl_abort_if_error(ghl_m1_neutrino_derive_current(
        m1_params, &nu, &metric, &fluid, &initial, &before));
  ghl_abort_if_error(ghl_m1_neutrino_derive_current(
        m1_params, &nu, &metric, &fluid, &result, &after));
  M1_TEST_REQUIRE(
        after.Gamma_N < before.Gamma_N,
        "thin scattering did not lower Gamma_N as expected", 4912);
  nu.Gamma_N_floor = 0.5 * (before.Gamma_N + after.Gamma_N);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_try_neutrino_explicit_thin_update_with_diagnostics(
              m1_params, &nu, &metric, &fluid, &rates, 0.5, 1.0, &initial, &selected,
              &result, &exchange, &diagnostics),
        ghl_error_m1_invalid_state, "thin endpoint below Gamma_N floor", 4913);
  M1_TEST_REQUIRE(
        selected == 1 && memcmp(&result, &initial, sizeof result) == 0,
        "invalid thin endpoint published a number current", 4913);
  require_zero_exchange(&exchange, "invalid thin endpoint exchange", 4913);

  nu.Gamma_N_floor = 0.0;
  nu.transported_spectrum = true;
  rates.kappa_s_fixed = 0.5;
  rates.kappa_s_energy_squared = 0.5;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_try_neutrino_explicit_thin_update_with_diagnostics(
              m1_params, &nu, &metric, &fluid, &rates, 0.5, 1.0, &initial, &selected,
              &result, &exchange, &diagnostics),
        ghl_success, "mixed scattering requires a transported spectrum solve", 4914);
  M1_TEST_REQUIRE(
        selected == 0 && memcmp(&result, &initial, sizeof result) == 0,
        "mixed scattering selected the thin grey update", 4914);
  require_zero_exchange(&exchange, "mixed scattering non-selection exchange", 4914);

  const ghl_primitive_quantities rest = { .u0 = 1.0 };
  const ghl_m1_neutrino_state rest_state = { .E = 2.0, .F = { 0.2 }, .N = 1.0 };
  ghl_m1_neutrino_source_diagnostics source_diagnostics;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              NULL, m1_params, &nu, &metric, &rest, &rates, &rest_state, &rest_state,
              0.5, 1.0, &result, &exchange, &source_diagnostics, &diagnostics),
        ghl_success, "implicit mixed scattering with a transported spectrum", 4914);
  // J/n is twice the LTE mean. Only the E^2 portion of scattering is
  // multiplied by four, so the backward-Euler flux sees opacity 2.5.
  M1_TEST_REQUIRE_CLOSE(
        result.F[0], 0.2 / (1.0 + 0.5 * 2.5), 1.e-10, 0.0,
        "mixed scattering implicit flux", 4914);
  M1_TEST_REQUIRE(
        result.E == rest_state.E && result.N == rest_state.N,
        "mixed scattering changed resting radiation energy or number", 4914);

  ghl_m1_implicit_solve_diagnostics implicit_diagnostics;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_implicit_homogeneous_update(
              m1_params, &nu, &metric, &rest, &rates, 0.5, 1.0, &rest_state, &result,
              &exchange, &implicit_diagnostics, &diagnostics),
        ghl_success, "homogeneous implicit mixed scattering with a transported spectrum",
        4914);
  M1_TEST_REQUIRE_CLOSE(
        result.F[0], 0.2 / (1.0 + 0.5 * 2.5), 1.e-10, 0.0,
        "homogeneous mixed scattering implicit flux", 4914);

  rates.kappa_s_fixed = 1.0;
  rates.kappa_s_energy_squared = 0.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              NULL, m1_params, &nu, &metric, &rest, &rates, &rest_state, &rest_state,
              0.5, 1.0, &result, &exchange, &source_diagnostics, &diagnostics),
        ghl_success, "fixed scattering with transported-spectrum option", 4915);
  M1_TEST_REQUIRE_CLOSE(
        result.F[0], 0.2 / 1.5, 1.e-10, 0.0,
        "fixed scattering flux was independent of the energy ratio", 4915);
}

static void test_thin_endpoint_energy_overflow(const ghl_m1_parameters *m1_params) {
  ghl_m1_neutrino_parameters params;
  make_neutrino_parameters(&params);
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  prims.vU[0] = 0.99;
  ghl_m1_neutrino_rates rates;
  make_rates(
        ghl_m1_neutrino_nux, 0.0, 1.0e-300, 0.0, 1.0, 0.5 * DBL_MAX, 0.0, 0.0, &rates);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_validate_neutrino_rates(&rates, NULL), ghl_success,
        "thin overflow fixture rates", 4912);
  const ghl_m1_neutrino_state transport = { .E = 1.0, .N = 1.0 };
  ghl_m1_neutrino_source_options options = branched_options();
  ghl_m1_neutrino_state output = { 0 };
  ghl_m1_neutrino_exchange exchange;
  ghl_m1_neutrino_source_diagnostics diagnostics;
  ghl_m1_neutrino_diagnostics nd = { 0 };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              &options, m1_params, &params, &metric, &prims, &rates, &transport,
              &transport, 5.0e299, 1.0, &output, &exchange, &diagnostics, &nd),
        ghl_error_m1_invalid_state, "thin endpoint energy overflow", 4912);
  M1_TEST_REQUIRE(
        memcmp(&output, &transport, sizeof(output)) == 0
              && diagnostics.path == ghl_m1_neutrino_source_path_hard_failure
              && nd.source_failures == 1,
        "thin endpoint overflow published a state", 4912);
  require_zero_exchange(&exchange, "thin endpoint overflow exchange", 4912);

  // This explicit energy increment fits. The endpoint's covariant
  // isotropic pressure E*gamma_xx/3 exceeds DBL_MAX.
  ghl_initialize_metric(1., 0., 0., 0., 8., 0., 0., 1., 0., 1., &metric);
  const ghl_primitive_quantities rest = { .u0 = 1.0 };
  make_rates(ghl_m1_neutrino_nux, 0., 0.5, 0., 1., DBL_MAX, 0., 0., &rates);
  const ghl_m1_neutrino_state initial = { .E = 0.2 * DBL_MAX, .N = 1.0 };
  const ghl_m1_rad_state initial_rad = { .E = initial.E };
  ghl_m1_closure closure;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_closure_with_primitives(
              m1_params, &metric, &rest, &initial_rad, &closure),
        ghl_success, "initial closure fits before thin energy increment", 4912);
  int selected = 0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_try_neutrino_explicit_thin_update_with_diagnostics(
              m1_params, &params, &metric, &rest, &rates, 1.0, 1.0, &initial, &selected,
              &output, &exchange, NULL),
        ghl_error_m1_invalid_state, "thin endpoint pressure overflow", 4912);
  M1_TEST_REQUIRE(
        selected && memcmp(&output, &initial, sizeof output) == 0,
        "thin endpoint pressure overflow published a state", 4912);
  require_zero_exchange(&exchange, "thin endpoint pressure overflow exchange", 4912);
}

static void
test_branched_large_coordinate_number_flux(const ghl_m1_parameters *m1_params) {
  ghl_m1_neutrino_parameters params;
  make_neutrino_parameters(&params);
  ghl_metric_quantities metric;
  ghl_initialize_metric(
        1.0, 0.0, 0.0, 0.0, 1.0e-100, 0.0, 0.0, 1.0e100, 0.0, 1.0, &metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  prims.vU[0] = 5.0e49;
  ghl_m1_neutrino_rates rates;
  make_rates(ghl_m1_neutrino_nux, 0.0, 0.0, 0.0, 1.0, 1.0e-270, 0.0, 0.0, &rates);
  ghl_m1_neutrino_source_options options = branched_options();
  options.thermalized_number_threshold = 0.0;
  const ghl_m1_neutrino_state transport = { .E = 1.0, .N = 1.0 };
  ghl_m1_neutrino_state output = { 0 };
  ghl_m1_neutrino_exchange exchange;
  ghl_m1_neutrino_source_diagnostics diagnostics;
  ghl_m1_neutrino_diagnostics nd = { 0 };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              &options, m1_params, &params, &metric, &prims, &rates, &transport,
              &transport, 1.0, 1.0, &output, &exchange, &diagnostics, &nd),
        ghl_error_m1_invalid_state, "large-coordinate number flux", 4915);
  M1_TEST_REQUIRE(
        memcmp(&output, &transport, sizeof(output)) == 0
              && diagnostics.path == ghl_m1_neutrino_source_path_hard_failure
              && nd.source_failures == 1,
        "large-coordinate number flux published a state", 4915);
  require_zero_exchange(&exchange, "large-coordinate number flux exchange", 4915);
}

static void
test_stiff_moments_realizability_tolerance(const ghl_m1_parameters *m1_params) {
  ghl_m1_neutrino_parameters params;
  make_neutrino_parameters(&params);
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_rates rates;
  make_rates(ghl_m1_neutrino_nux, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0, &rates);
  const double cone = sqrt(1.0 - m1_params->epsilon_c);
  const ghl_m1_neutrino_state transport
        = { .E = 1.0, .F = { cone * (1.0 + 96.0 * DBL_EPSILON) }, .N = 1.0 };
  const ghl_m1_rad_state rad = ghl_m1_neutrino_project_rad_state(&transport);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_validate_realizability_state(m1_params, &metric, &rad, 128.0, NULL),
        ghl_success, "dispatcher realizability tolerance", 4916);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_validate_realizability_state(m1_params, &metric, &rad, 64.0, NULL),
        ghl_error_m1_invalid_state, "moments realizability tolerance", 4916);
  ghl_m1_closure closure;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_closure_with_primitives(
              m1_params, &metric, &prims, &rad, &closure),
        ghl_success, "stiff tolerance fixture closure", 4916);
  ghl_m1_neutrino_source_options options = branched_options();
  ghl_m1_neutrino_state output = { 0 };
  ghl_m1_neutrino_exchange exchange;
  ghl_m1_neutrino_source_diagnostics diagnostics;
  ghl_m1_neutrino_diagnostics nd = { 0 };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_source_update(
              &options, m1_params, &params, &metric, &prims, &rates, &transport,
              &transport, 2.0, 1.0, &output, &exchange, &diagnostics, &nd),
        ghl_error_m1_invalid_state, "stiff predictor moments tolerance", 4916);
  M1_TEST_REQUIRE(
        memcmp(&output, &transport, sizeof(output)) == 0
              && diagnostics.path == ghl_m1_neutrino_source_path_hard_failure
              && nd.source_failures == 1,
        "stiff moments failure published a state", 4916);
  require_zero_exchange(&exchange, "stiff moments failure exchange", 4916);
}

/*
 * Geometry and interaction sources can each be representable even when
 * their required lapse-volume scaling is not.
 */
static void test_rhs_lapse_volume_range(const ghl_m1_parameters *m1_params) {
  ghl_m1_neutrino_parameters nu_params;
  make_neutrino_parameters(&nu_params);
  ghl_m1_neutrino_rates rates;
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  const ghl_m1_neutrino_state state = { .E = 1.0, .N = 1.0 };
  const ghl_metric_quantities derivs = { 0 };
  const ghl_extrinsic_curvature curv = { 0 };
  for(int underflow = 0; underflow < 2; ++underflow) {
    const double g = underflow ? 1e-100 : cbrt(DBL_MAX);
    ghl_metric_quantities metric = { 0 };
    metric.lapse = underflow ? 1e-200 : sqrt(DBL_MAX);
    const double opacity = 1.0 / metric.lapse;
    make_rates(ghl_m1_neutrino_nue, opacity, opacity, 0.0, 2.0, 1.0, 0.0, 0.0, &rates);
    metric.detgamma = underflow ? g * g * g : DBL_MAX;
    // The determinant check allows this two-ulp rounding
    // difference; the square is checked without overflowing double.
    metric.sqrt_detgamma
          = underflow ? sqrt(metric.detgamma)
                      : nextafter(nextafter(sqrt(DBL_MAX), INFINITY), INFINITY);
    ghl_m1_closure closure = { 0 };
    for(int i = 0; i < 3; ++i) {
      metric.gammaDD[i][i] = g;
      metric.gammaUU[i][i] = 1.0 / g;
      closure.P[i][i] = 1.0 / (3.0 * g);
    }
    ghl_m1_sources individual;
    double number;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_geometry_sources(
                m1_params, &metric, &derivs, &derivs, &derivs, &curv, &state, &closure,
                &individual),
          ghl_success, "range fixture geometry source", 4905 + underflow);
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_interaction_sources(
                m1_params, &nu_params, &metric, &prims, &state, &rates, &individual,
                &number),
          ghl_success, "range fixture interaction source", 4905 + underflow);
    const double alpha_volume = metric.lapse * metric.sqrt_detgamma;
    M1_TEST_REQUIRE(
          underflow ? alpha_volume == 0.0 : isinf(alpha_volume),
          "lapse-volume fixture did not exceed arithmetic range", 4905 + underflow);
    double energy = 7.0, momentum[3] = { 8.0, 9.0, 10.0 }, count = 11.0;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_explicit_rhs_sources(
                m1_params, &nu_params, &metric, &derivs, &derivs, &derivs, &curv, &prims,
                &state, &closure, true, &rates, &energy, momentum, &count),
          ghl_success, "finite densitized RHS", 4905 + underflow);
    M1_TEST_REQUIRE_CLOSE(
          energy / metric.sqrt_detgamma, 1.0, 1e-14, 0.0, "lapse-scaled energy",
          4905 + underflow);
    M1_TEST_REQUIRE_CLOSE(
          count / metric.sqrt_detgamma, 1.0, 1e-14, 0.0, "lapse-scaled number",
          4905 + underflow);
    M1_TEST_REQUIRE(
          momentum[0] == 0.0 && momentum[1] == 0.0 && momentum[2] == 0.0,
          "isotropic interaction produced momentum", 4905 + underflow);
  }

  // dt times the volume overflows, while dt times the opacity is 1/2.
  ghl_metric_quantities metric;
  ghl_initialize_metric(1.0, 0.0, 0.0, 0.0, 0x1p30, 0.0, 0.0, 0x1p30, 0.0, 1.0, &metric);
  make_rates(ghl_m1_neutrino_nue, 0.0, 0x1p-1001, 0.0, 2.0, 1.0, 0.0, 0.0, &rates);
  const double U[4] = { 0x1p30 };
  double guess[4], residual[4];
  bool fallback;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_build_EF_initial_guess(
              m1_params, &metric, &prims, &rates, 0x1p1000, U, guess, &fallback),
        ghl_success, "finite densitized predictor", 4907);
  M1_TEST_REQUIRE_ERROR(
        m1_test_implicit_residual(
              m1_params, &nu_params, &metric, &prims, &rates, &state, 0x1p1000, U,
              residual),
        ghl_success, "finite densitized residual", 4907);
  M1_TEST_REQUIRE(
        guess[0] == 1.5 * U[0] && residual[0] == -0.5 * U[0],
        "wrong densitized source integral", 4907);

  // With dt*kappa = 1 the rest-frame backward Euler endpoint is the
  // midpoint of the input and equilibrium, even if dt*sqrt(gamma) vanishes.
  ghl_initialize_metric(
        1.0, 0.0, 0.0, 0.0, 0x1p-100, 0.0, 0.0, 0x1p-100, 0.0, 1.0, &metric);
  make_rates(ghl_m1_neutrino_nue, 0.0, 0x1p980, 0.0, 2.0, 1.0, 0.0, 0.0, &rates);
  ghl_m1_parameters params = *m1_params;
  params.newton_absolute_tolerance = 1e-50;
  ghl_m1_neutrino_state endpoint;
  ghl_m1_neutrino_exchange exchange;
  ghl_m1_implicit_solve_diagnostics solve;
  ghl_m1_neutrino_diagnostics diagnostics = { 0 };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_implicit_homogeneous_update(
              &params, &nu_params, &metric, &prims, &rates, 0x1p-980, 1.0, &state,
              &endpoint, &exchange, &solve, &diagnostics),
        ghl_success, "underflowing time-volume product", 4908);
  M1_TEST_REQUIRE_CLOSE(endpoint.E, 1.5, 1e-10, 0.0, "implicit energy", 4908);
}

static void test_stiff_newton_boundaries(const ghl_m1_parameters *params) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_rates rates;
  make_rates(ghl_m1_neutrino_nux, 0., 0., 1.e8, 1., 1., 0., 0., &rates);
  const double base[4] = { 1., 0.1, 0., 0. };
  double out[4];
  bool fallback;
  ghl_m1_newton_diagnostics diag;
  // At rest both the ordinary and separate pair-gain paths keep the
  // original Eulerian equations, even at very large scattering depth.
  const ghl_m1_pair_emission pair = { 0 };
  for(int i = 0; i < 2; ++i) {
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_neutrino_attempt_EF_newton_step_with_predictor(
                params, &metric, &prims, &rates, 1., base, NULL, i ? &pair : NULL, out,
                &diag, &fallback),
          ghl_success, "rest Newton damping", 5030 + i);
    M1_TEST_REQUIRE_CLOSE(
          out[1], 0.1 / (1. + rates.kappa_tr), 1.e-8, 1.e-18, "rest Newton flux",
          5030 + i);
  }
  prims.vU[0] = 1.2;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_attempt_EF_newton_step(
              params, &metric, &prims, &rates, 1., base, out, &diag, &fallback),
        ghl_error_u0_singular, "stiff velocity rejection", 5032);
  prims.vU[0] = 0.4;
  prims.u0 = 1. / sqrt(0.84);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_attempt_EF_newton_step(
              params, &metric, &prims, &rates, DBL_MAX, base, out, &diag, &fallback),
        ghl_error_m1_invalid_state, "overflowed stiff source", 5033);
  const double invalid[4] = { 1., 0., 2., 0. };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_attempt_EF_newton_step(
              params, &metric, &prims, &rates, 1., invalid, out, &diag, &fallback),
        ghl_error_m1_implicit_admissibility, "stiff trial rejection", 5034);

  // This transverse state requires the covariance fallback. Its FD
  // Jacobian must difference the physical residual with the same units.
  const double transverse[4] = { 1., 0., 0.8, 0. };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_attempt_EF_newton_step(
              params, &metric, &prims, &rates, 1., transverse, out, &diag, &fallback),
        ghl_success, "stiff fallback Jacobian", 5035);
  M1_TEST_REQUIRE(fallback, "missing covariance fallback", 5035);
  M1_TEST_REQUIRE_CLOSE(
        out[0] - 0.4 * out[1], 1., params->newton_tolerance,
        params->newton_absolute_tolerance, "stiff FD conservation", 5035);
  ghl_m1_parameters no_fd = *params;
  no_fd.fd_epsilon_abs = no_fd.fd_epsilon_rel = 0.;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_attempt_EF_newton_step(
              &no_fd, &metric, &prims, &rates, 1., transverse, out, &diag, &fallback),
        ghl_error_m1_invalid_state, "stiff FD failure", 5036);
}

static void test_shifted_rest_stiff_branches(const ghl_m1_parameters *params) {
  ghl_m1_neutrino_parameters nu;
  make_neutrino_parameters(&nu);
  const ghl_m1_neutrino_source_options options = branched_options();
  const ghl_m1_neutrino_state input = { .N = 1.0, .E = 1.0, .F = { 0.1 } };
  // Cancel the shift exactly and hold both proper optical depths fixed.
  // No power of beta/alpha belongs in either Eulerian update at rest.
  for(int exponent = 0; exponent <= 8; ++exponent) {
    const double alpha = pow(10.0, -exponent);
    ghl_metric_quantities metric;
    ghl_initialize_metric(alpha, 1., 0., 0., 1., 0., 0., 1., 0., 1., &metric);
    ghl_primitive_quantities prims;
    make_primitives(&prims);
    prims.vU[0] = -1.;
    prims.u0 = 1. / alpha;
    for(int thick = 0; thick < 2; ++thick) {
      const int index = 5010 + 2 * exponent + thick;
      ghl_m1_neutrino_rates rates;
      make_rates(
            ghl_m1_neutrino_nue, 0., 2. * thick / alpha, 100. / alpha, 1., 1., 0., 0.,
            &rates);
      ghl_m1_neutrino_state output;
      ghl_m1_neutrino_exchange exchange;
      ghl_m1_neutrino_source_diagnostics diagnostics;
      ghl_m1_neutrino_diagnostics nd = { 0 };
      M1_TEST_REQUIRE_ERROR(
            ghl_m1_solve_neutrino_source_update(
                  &options, params, &nu, &metric, &prims, &rates, &input, &input, 1., 3.,
                  &output, &exchange, &diagnostics, &nd),
            ghl_success, "shifted Eulerian rest", index);
      M1_TEST_REQUIRE(
            diagnostics.path
                        == (thick ? ghl_m1_neutrino_source_path_thick_equilibrium
                                  : ghl_m1_neutrino_source_path_scattering_dominated)
                  && diagnostics.implicit.newton_iterations == 0 && output.E == input.E
                  && output.N == input.N && exchange.dTau_matter == 0.,
            "spurious rest energy or number transfer", index);
      M1_TEST_REQUIRE_CLOSE(
            output.F[0], 0.1 / (101. + 2. * thick), 8. * DBL_EPSILON, 0.,
            "rest flux damping", index);
      require_exchange_contract(&input, &output, &exchange, &metric, 3., index);
    }
  }
}

static void test_moving_stiff_branches(const ghl_m1_parameters *restrict m1_params) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_m1_neutrino_parameters nu_params;
  make_neutrino_parameters(&nu_params);

  // Exercise the high-depth balance on x and retain the original
  // transverse, moderate-depth cases on y and z.
  for(int direction = 0; direction < 3; ++direction) {
    const double scattering = direction == 0 ? 1.e8 : 1.e6;
    ghl_primitive_quantities prims;
    make_primitives(&prims);
    prims.vU[direction] = 0.5;
    prims.u0 = 1. / sqrt(0.75);
    const double absorption[] = { 0., 0.001, scattering };
    for(int thick = 0; thick < 3; ++thick) {
      const int case_index = 5000 + 3 * direction + thick;
      ghl_m1_neutrino_rates rates;
      make_rates(
            ghl_m1_neutrino_nux, 0.0, absorption[thick], scattering, 1.0, 1.0, 0.0, 0.0,
            &rates);
      const ghl_m1_neutrino_state input = { .N = 1.0, .E = 1.0 };
      ghl_m1_neutrino_state transport = input;
      transport.F[direction] = 0.1;
      ghl_m1_neutrino_source_options options = branched_options();
      options.thick_equilibrium_threshold = thick ? 1.0 : 0.0;
      options.scattering_threshold = 10.0;
      ghl_m1_neutrino_state output;
      ghl_m1_neutrino_exchange exchange;
      ghl_m1_neutrino_source_diagnostics diagnostics;
      ghl_m1_neutrino_diagnostics nd = { 0 };
      M1_TEST_REQUIRE_ERROR(
            ghl_m1_solve_neutrino_source_update(
                  &options, m1_params, &nu_params, &metric, &prims, &rates, &input,
                  &transport, 1.0, 1.0, &output, &exchange, &diagnostics, &nd),
            ghl_success, "moving stiff source", case_index);
      M1_TEST_REQUIRE(
            diagnostics.path
                        == (thick ? ghl_m1_neutrino_source_path_thick_equilibrium
                                  : ghl_m1_neutrino_source_path_scattering_dominated)
                  && !diagnostics.closure_fallback_used
                  && !diagnostics.terminal_no_update
                  && diagnostics.implicit.newton_iterations > 0
                  && diagnostics.implicit.fallback_substeps == 1
                  && diagnostics.implicit.residual_scaled_norm <= 1.0
                  && nd.source_converged == 1 && nd.N_floor_repairs == 0
                  && nd.EF_repairs == 0,
            "stiff branch lost physical solve diagnostics", case_index);
      require_state_finite_and_admissible(
            m1_params, &nu_params, &metric, &output, case_index);
      require_exchange_contract(
            &transport, &output, &exchange, &metric, 1.0, case_index);
      M1_TEST_REQUIRE_CLOSE(
            output.N, transport.N, 0.0, 0.0, "scattering number", case_index);
      M1_TEST_REQUIRE_CLOSE(
            exchange.dL_rad_cc, 0.0, 0.0, 0.0, "nu_x lepton exchange", case_index);
      M1_TEST_REQUIRE_CLOSE(
            exchange.dYe_matter, 0.0, 0.0, 0.0, "nu_x Ye exchange", case_index);

      ghl_m1_sources sources;
      double number_source;
      M1_TEST_REQUIRE_ERROR(
            ghl_m1_compute_neutrino_interaction_sources(
                  m1_params, &nu_params, &metric, &prims, &output, &rates, &sources,
                  &number_source),
            ghl_success, "endpoint interaction source", case_index);
      // Evaluate the original, unconditioned momentum equation. Forming H
      // from order-one terms costs O(eps) before multiplying by opacity.
      M1_TEST_REQUIRE_CLOSE(
            output.F[direction] - transport.F[direction], sources.S[direction],
            m1_params->newton_tolerance, 8. * DBL_EPSILON * rates.kappa_tr * output.E,
            "moving stiff momentum balance", case_index);
      const double physical_norm = fmax(
            fabs(output.E - transport.E - sources.S_E),
            fabs(output.F[direction] - transport.F[direction] - sources.S[direction]));
      M1_TEST_REQUIRE_CLOSE(
            diagnostics.implicit.residual_max_norm, physical_norm, 0.,
            8. * DBL_EPSILON * output.E, "physical residual diagnostics", case_index);
      const double delta_contraction = output.E - 0.5 * output.F[direction]
                                       - (transport.E - 0.5 * transport.F[direction]);
      const double source_contraction = sources.S_E - 0.5 * sources.S[direction];
      // With lapse=dt=1 and one successful step, the endpoint source must
      // equal the full contracted increment. Only absorption amplifies
      // roundoff in the contracted equation.
      M1_TEST_REQUIRE_CLOSE(
            delta_contraction, source_contraction, m1_params->newton_tolerance,
            m1_params->newton_absolute_tolerance
                  + 8. * DBL_EPSILON * rates.kappa_a_E * output.E,
            "contracted BE equation", case_index);
      if(!thick) {
        M1_TEST_REQUIRE_CLOSE(
              delta_contraction, 0.0, m1_params->newton_tolerance,
              m1_params->newton_absolute_tolerance, "elastic scattering conservation",
              case_index);
      }
    }
  }
}

/*
 * Interval convergence and residual acceptance are independent controls.
 * An accepted iteration-exhausted closure must still report its status.
 */
static void test_accepted_exhausted_closure_sources(const ghl_m1_parameters *m1_params) {
  ghl_m1_parameters params = *m1_params;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_set_closure_solver_controls(1.0e-12, 1, &params), ghl_success,
        "single-iteration closure controls", 4922);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_set_closure_residual_tolerance(1.0, &params), ghl_success,
        "independent closure residual allowance", 4922);
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  const ghl_m1_rad_state rad = { .E = 1.0, .F = { 0.3, 0.0, 0.0 } };
  ghl_m1_closure closure;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_closure_with_primitives(&params, &metric, &prims, &rad, &closure),
        ghl_success, "accepted exhausted closure", 4922);
  M1_TEST_REQUIRE(
        closure.solve_status == ghl_m1_closure_solve_iteration_exhausted,
        "closure did not reach the accepted exhausted status", 4922);
  ghl_m1_neutrino_rates rates;
  make_rates(ghl_m1_neutrino_nux, 0.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, &rates);
  bool observed = false;
  ghl_m1_sources sources;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_EF_interaction_sources_validated(
              &params, &metric, &prims, &rad, &rates, &observed, &sources),
        ghl_success, "exhausted closure source observation", 4922);
  M1_TEST_REQUIRE(
        observed && sources.S_E == 0.0 && sources.S[0] == 0.0 && sources.S[1] == 0.0
              && sources.S[2] == 0.0,
        "exhausted closure status was lost or changed zero interaction sources", 4922);
}

static void test_implicit_context_validation(const ghl_m1_parameters *m1_params) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_rates rates;
  make_rates(ghl_m1_neutrino_nux, 0.0, 0.1, 0.0, 1.0, 1.0, 0.0, 0.0, &rates);
  const double U[4] = { 1.0, 0.0, 0.0, 0.0 };
  const double residual_zero[4] = { 0.0 };
  double residual[4], jacobian[4][4];
  for(int i = 0; i < 9; ++i) {
    const ghl_m1_neutrino_implicit_context context
          = { .m1_params = i == 1 ? NULL : m1_params,
              .metric = i == 2 ? NULL : &metric,
              .prims_frozen = i == 3 ? NULL : &prims,
              .rates = i == 4 ? NULL : &rates };
    if(i != 8) {
      M1_TEST_REQUIRE_ERROR(
            ghl_m1_neutrino_compute_implicit_residual_validated(
                  i == 0 ? NULL : &context, 1.0, i == 5 ? NULL : U, i == 6 ? NULL : U,
                  NULL, i == 7 ? NULL : residual),
            ghl_error_m1_null_pointer, "residual context null input", 4700 + i);
    }
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_neutrino_compute_implicit_jacobian_validated(
                i == 0 ? NULL : &context, 1.0, i == 5 ? NULL : U, i == 6 ? NULL : U,
                i == 7 ? NULL : residual_zero, i == 8 ? NULL : jacobian),
          ghl_error_m1_null_pointer, "Jacobian context null input", 4710 + i);
  }
  const ghl_m1_neutrino_implicit_context context = {
    .m1_params = m1_params, .metric = &metric, .prims_frozen = &prims, .rates = &rates
  };
  for(int i = 0; i < 2; ++i) {
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_neutrino_compute_implicit_residual_validated(
                &context, i == 0 ? NAN : -1.0, U, U, NULL, residual),
          ghl_error_m1_invalid_state, "residual invalid time", 4720 + i);
  }
  double bad_base[4] = { 1.0, NAN, 0.0, 0.0 };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_residual_validated(
              &context, 1.0, bad_base, U, NULL, residual),
        ghl_error_m1_invalid_state, "residual nonfinite base", 4722);
  for(int i = 0; i < 6; ++i) {
    ghl_m1_sources sources = { .S_E = 7.0 };
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_neutrino_compute_EF_interaction_sources_validated(
                i == 0 ? NULL : m1_params, i == 1 ? NULL : &metric,
                i == 2 ? NULL : &prims, i == 3 ? NULL : &(ghl_m1_rad_state){ .E = 1.0 },
                i == 4 ? NULL : &rates, NULL, i == 5 ? NULL : &sources),
          ghl_error_m1_null_pointer, "EF source null input", 4730 + i);
    M1_TEST_REQUIRE_CLOSE(
          sources.S_E, 7.0, 0.0, 0.0, "EF null input output preservation", 4730 + i);
  }
  ghl_m1_neutrino_parameters params;
  make_neutrino_parameters(&params);
  ghl_m1_neutrino_state state = { .E = 1.0, .N = 1.0 };
  ghl_m1_neutrino_current current = { .J = 1.0, .Gamma_N = 1.0 };
  for(int i = 0; i < 5; ++i) {
    ghl_m1_neutrino_diagnostics diagnostics = { .mean_energy_diag = 7.0 };
    ghl_m1_neutrino_populate_mean_energy_diagnostics(
          i == 0 ? NULL : &state, i == 1 ? NULL : &current, i == 2 ? NULL : &params,
          i == 3 ? NULL : &rates, i == 4 ? NULL : &diagnostics);
    M1_TEST_REQUIRE_CLOSE(
          diagnostics.mean_energy_diag, 7.0, 0.0, 0.0,
          "mean diagnostic null input preservation", 4740 + i);
  }
  for(int i = 0; i < 4; ++i) {
    ghl_m1_neutrino_state changed_state = state;
    ghl_m1_neutrino_current changed_current = current;
    ghl_m1_neutrino_rates changed_rates = rates;
    if(i == 0) {
      changed_state.N = NAN;
    }
    if(i == 1) {
      changed_current.Gamma_N = NAN;
    }
    if(i == 2) {
      changed_rates.mean_energy = 0.0;
    }
    if(i == 3) {
      changed_rates.n_eq = DBL_MIN;
      changed_rates.J_eq = DBL_MAX;
    }
    ghl_m1_neutrino_diagnostics diagnostics = { 0 };
    ghl_m1_neutrino_populate_mean_energy_diagnostics(
          &changed_state, &changed_current, &params, &changed_rates, &diagnostics);
    M1_TEST_REQUIRE(
          i < 2 ? diagnostics.mean_energy_diag_invalid
                : !diagnostics.Jeq_over_neq_consistent,
          "invalid mean diagnostic input was accepted", 4750 + i);
  }
}

static void test_source_validation_and_overflow(const ghl_m1_parameters *m1_params) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_parameters params;
  make_neutrino_parameters(&params);
  ghl_m1_neutrino_rates rates;
  make_rates(ghl_m1_neutrino_nux, 1.0, 0.1, 0.0, 1.0, 1.0, 0.0, 0.0, &rates);
  const ghl_m1_neutrino_state state = { .E = 1.0, .N = 1.0 };
  const ghl_m1_rad_state rad = { .E = 1.0 };
  ghl_m1_closure closure;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_closure_with_primitives(
              m1_params, &metric, &prims, &rad, &closure),
        ghl_success, "source boundary reference closure", 4760);
  for(int i = 0; i < 4; ++i) {
    ghl_m1_neutrino_parameters bad_params = params;
    ghl_m1_neutrino_state bad_state = state;
    if(i == 0) {
      bad_params.N_floor = -1.0;
    }
    if(i == 1) {
      bad_params.N_floor = NAN;
    }
    if(i == 2) {
      bad_state.N = NAN;
    }
    if(i == 3) {
      bad_state.N = 0.0;
    }
    ghl_m1_sources sources = { .S_E = 7.0 };
    double number_source = 7.0;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_interaction_sources(
                m1_params, &bad_params, &metric, &prims, &bad_state, &rates, &sources,
                &number_source),
          ghl_error_m1_invalid_state, "source invalid number state", 4761 + i);
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_interaction_sources_from_closure(
                m1_params, &bad_params, &metric, &prims, &bad_state, &closure, &rates,
                &sources, &number_source),
          ghl_error_m1_invalid_state, "closure source invalid number state", 4761 + i);
    M1_TEST_REQUIRE(
          sources.S_E == 7.0 && number_source == 7.0, "invalid source changed output",
          4761 + i);
  }
  for(int i = 0; i < 2; ++i) {
    ghl_m1_neutrino_rates changed_rates = rates;
    ghl_primitive_quantities changed_prims = prims;
    if(i == 0) {
      changed_rates.kappa_a_E = -1.0;
    }
    if(i == 1) {
      changed_prims.vU[0] = NAN;
    }
    ghl_m1_sources sources = { .S_E = 7.0 };
    double number_source = 7.0;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_interaction_sources(
                m1_params, &params, &metric, &changed_prims, &state, &changed_rates,
                &sources, &number_source),
          i == 0 ? ghl_error_m1_microphysics_failure : ghl_error_m1_invalid_state,
          "EF source invalid rates or primitive", 4770 + i);
    M1_TEST_REQUIRE(
          sources.S_E == 7.0 && number_source == 7.0, "source failure preservation",
          4770 + i);
  }
  for(int i = 0; i < 5; ++i) {
    ghl_m1_neutrino_state changed_state = state;
    if(i == 4) {
      changed_state.E = NAN;
    }
    ghl_m1_neutrino_state result;
    ghl_m1_neutrino_exchange exchange;
    ghl_m1_implicit_solve_diagnostics solve;
    ghl_m1_neutrino_diagnostics diagnostics = { 0 };
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_solve_neutrino_implicit_homogeneous_update_with_number_policy(
                m1_params, &params, &metric, &prims, &rates, i == 0 ? NAN : 1.0,
                i == 1   ? NAN
                : i == 2 ? 0.0
                         : 1.0,
                i == 3 ? NAN : -1.0, &changed_state, &result, &exchange, &solve,
                &diagnostics),
          ghl_error_m1_invalid_state, "homogeneous invalid input", 4780 + i);
    M1_TEST_REQUIRE(
          diagnostics.source_failures == 1,
          "homogeneous invalid input did not record failure", 4780 + i);
    require_zero_exchange(&exchange, "homogeneous invalid input exchange", 4780 + i);
  }
  // Sources can be nonrepresentable even though each frozen rate is valid.
  ghl_m1_neutrino_rates large_rates;
  make_rates(
        ghl_m1_neutrino_nux, DBL_MAX, DBL_MAX, 0.0, 1.0, 1.0, 0.0, 0.0, &large_rates);
  // The product overflows at J=1.5, but the net energy source is finite.
  const ghl_m1_neutrino_state finite = { .E = 1.5, .N = 1.0 };
  const ghl_m1_rad_state finite_rad = { .E = 1.5 };
  ghl_m1_sources net;
  double net_number;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_interaction_sources(
              m1_params, &params, &metric, &prims, &finite, &large_rates, &net,
              &net_number),
        ghl_success, "finite net source with overflowing absorption", 4788);
  M1_TEST_REQUIRE(
        net.S_E == -0.5 * DBL_MAX && net_number == 0.0,
        "incorrect finite net energy source", 4788);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_EF_interaction_sources_validated(
              m1_params, &metric, &prims, &finite_rad, &large_rates, NULL, &net),
        ghl_success, "finite E/F source with overflowing absorption", 4789);
  M1_TEST_REQUIRE(net.S_E == -0.5 * DBL_MAX, "incorrect finite E/F source", 4789);

  for(int i = 0; i < 2; ++i) {
    ghl_m1_neutrino_state large_state = state;
    if(i == 0) {
      large_state.E = 3.0;
    }
    if(i == 1) {
      large_state.N = 2.0;
    }
    ghl_m1_sources sources = { .S_E = 7.0 };
    double number_source = 7.0;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_compute_neutrino_interaction_sources(
                m1_params, &params, &metric, &prims, &large_state, &large_rates,
                &sources, &number_source),
          ghl_error_m1_invalid_state, "nonrepresentable interaction source", 4790 + i);
    M1_TEST_REQUIRE(
          sources.S_E == 7.0 && number_source == 7.0, "overflowed source changed output",
          4790 + i);
  }
}

static void test_source_residual_range_errors(const ghl_m1_parameters *m1_params) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_parameters params;
  make_neutrino_parameters(&params);
  ghl_m1_neutrino_rates rates;
  make_rates(ghl_m1_neutrino_nux, 0.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, &rates);
  const double U[4] = { 1.0, 0.0, 0.0, 0.0 };
  const double zero[4] = { 0.0 };
  double residual[4], jacobian[4][4];
  ghl_m1_parameters no_fd = *m1_params;
  no_fd.fd_epsilon_abs = no_fd.fd_epsilon_rel = 0.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_implicit_jacobian_with_base(
              &no_fd, &metric, &prims, &rates, 0.0, U, U, zero, jacobian),
        ghl_error_m1_invalid_state, "zero finite difference delta", 4800);
  for(int i = 0; i < 3; ++i) {
    ghl_metric_quantities changed_metric = metric;
    ghl_m1_neutrino_rates changed_rates = rates;
    // Absorption makes the final residual itself exceed binary64.
    changed_rates.kappa_a_E = changed_rates.kappa_tr = 1.0;
    changed_rates.J_eq = changed_rates.n_eq = 0.0;
    if(i == 0) {
      changed_metric.lapse = 2.0;
      changed_metric.lapseinv = 0.5;
      changed_metric.lapseinv2 = 0.25;
    }
    if(i == 1) {
      ghl_initialize_metric(
            1.0, 0.0, 0.0, 0.0, 1.0e100, 0.0, 0.0, 1.0e100, 0.0, 1.0e100,
            &changed_metric);
    }
    if(i == 2) {
      changed_rates.kappa_a_E = changed_rates.kappa_tr = DBL_MAX;
    }
    double changed_U[4] = { changed_metric.sqrt_detgamma, 0.0, 0.0, 0.0 };
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_neutrino_compute_implicit_residual_with_base(
                m1_params, &changed_metric, &prims, &changed_rates,
                i < 2 ? DBL_MAX : 2.0, changed_U, changed_U, residual),
          ghl_error_m1_invalid_state, "nonrepresentable residual arithmetic", 4801 + i);
  }
  ghl_metric_quantities bad_metric = metric;
  bad_metric.sqrt_detgamma = 0.0;
  const ghl_m1_neutrino_state state = { .N = 1.0, .E = 1.0 };
  M1_TEST_REQUIRE_ERROR(
        m1_test_implicit_residual(
              m1_params, &params, &bad_metric, &prims, &rates, &state, 0.0, U, residual),
        ghl_error_m1_invalid_metric, "zero residual volume", 4804);
  ghl_m1_neutrino_current current = { .J = 1.0, .Gamma_N = 1.0 };
  double number;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_update_endpoint_number_with_policy(
              &params, &rates, 1.0, 1.0, 1.0, &state, &current, &number, NULL),
        ghl_success, "inactive nonnegative number policy threshold", 4805);
  M1_TEST_REQUIRE_CLOSE(
        number, state.N, 0.0, 0.0, "inactive number policy identity", 4805);
  double output = 7.0;
  volatile double tiny = DBL_MIN;
  M1_TEST_REQUIRE(
        !ghl_m1_neutrino_absorption_number(4.0, 1.0, tiny, &output),
        "overflowed quotient accepted", 4810);
}

void check_source_limits(const ghl_m1_parameters *m1_params) {
  test_accepted_exhausted_closure_sources(m1_params);
  test_partial_source_line_boundaries(m1_params);
  test_branched_nonrepresentable_projected_number(m1_params);
  test_thin_endpoint_energy_overflow(m1_params);
  test_thin_endpoint_number_current(m1_params);
  test_branched_large_coordinate_number_flux(m1_params);
  test_stiff_moments_realizability_tolerance(m1_params);
  test_stiff_newton_boundaries(m1_params);
  test_shifted_rest_stiff_branches(m1_params);
  test_moving_stiff_branches(m1_params);
  test_source_validation_and_overflow(m1_params);
  test_rhs_lapse_volume_range(m1_params);
  test_implicit_context_validation(m1_params);
  test_source_residual_range_errors(m1_params);
}
