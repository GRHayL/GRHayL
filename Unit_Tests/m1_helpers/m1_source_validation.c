#include "../../GRHayL/Radiation/ghl_m1_utils.h"
#include "m1_source_checks.h"

#include <fenv.h>
#include <float.h>
#include <math.h>
#include <string.h>

static void require_invalid_rates(
      const ghl_m1_neutrino_rates *restrict rates,
      const int case_index) {
  ghl_m1_neutrino_diagnostics diagnostics;
  ghl_m1_neutrino_diagnostics_initialize(&diagnostics);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_validate_neutrino_rates(rates, &diagnostics),
        ghl_error_m1_microphysics_failure, "direct invalid-rate validation", case_index);
  M1_TEST_REQUIRE(
        diagnostics.provider_validation_failures == 1,
        "invalid rate was not counted exactly once", case_index);
}

void test_direct_neutrino_validation_boundaries(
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

  const ghl_m1_rad_state valid_rad_state = { .E = 1.0, .F = { 0.1, 0.0, 0.0 } };
  double flux_factor_sq = -1.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_validate_realizability_state(
              m1_params, &metric, &valid_rad_state, 128.0, &flux_factor_sq),
        ghl_success, "realizability flux-factor output", 3999);
  M1_TEST_REQUIRE_CLOSE(
        flux_factor_sq,
        metric.gammaUU[0][0] * valid_rad_state.F[0] * valid_rad_state.F[0]
              / (valid_rad_state.E * valid_rad_state.E),
        1.0e-14, 1.0e-15, "realizability flux-factor square", 3999);

  // Exercise every independently mutable field in the provider validation
  // boundary. Each case starts from the same valid Kirchhoff rates, so the
  // assertion identifies the selected predicate rather than a later failure.
  ghl_m1_neutrino_rates candidate = rates;
  candidate.species = (ghl_m1_neutrino_species_t)99;
  require_invalid_rates(&candidate, 4000);
  candidate = rates;
  candidate.lepton_weight = 0.0;
  require_invalid_rates(&candidate, 4001);
  candidate = rates;
  candidate.species = ghl_m1_neutrino_anue;
  candidate.lepton_weight = 0.0;
  require_invalid_rates(&candidate, 4002);
  candidate = rates;
  candidate.species = ghl_m1_neutrino_nux;
  candidate.lepton_weight = 1.0;
  require_invalid_rates(&candidate, 4003);

  for(int field = 0; field < 11; ++field) {
    candidate = rates;
    switch(field) {
      case 0:
        candidate.eta_N = NAN;
        break;
      case 1:
        candidate.eta_E = NAN;
        break;
      case 2:
        candidate.kappa_a_N = NAN;
        break;
      case 3:
        candidate.kappa_a_E = NAN;
        break;
      case 4:
        candidate.kappa_s = NAN;
        break;
      case 5:
        candidate.kappa_tr = NAN;
        break;
      case 6:
        candidate.n_eq = NAN;
        break;
      case 7:
        candidate.J_eq = NAN;
        break;
      case 8:
        candidate.mean_energy = NAN;
        break;
      case 9:
        candidate.lepton_weight = NAN;
        break;
      default:
        candidate.eta_N_cc = NAN;
        break;
    }
    require_invalid_rates(&candidate, 4010 + field);
  }

  candidate = rates;
  candidate.eta_N = -DBL_MIN;
  require_invalid_rates(&candidate, 4020);
  candidate = rates;
  candidate.eta_E = -DBL_MIN;
  require_invalid_rates(&candidate, 4021);
  candidate = rates;
  candidate.n_eq = -DBL_MIN;
  require_invalid_rates(&candidate, 4022);
  candidate = rates;
  candidate.J_eq = -DBL_MIN;
  require_invalid_rates(&candidate, 4023);

  candidate = rates;
  candidate.kappa_a_N = -DBL_MIN;
  require_invalid_rates(&candidate, 4030);
  candidate = rates;
  candidate.kappa_a_E = -DBL_MIN;
  require_invalid_rates(&candidate, 4031);
  candidate = rates;
  candidate.kappa_s = -DBL_MIN;
  require_invalid_rates(&candidate, 4032);
  candidate = rates;
  candidate.kappa_tr = -DBL_MIN;
  require_invalid_rates(&candidate, 4033);
  candidate = rates;
  candidate.eta_N_cc = -DBL_MIN;
  require_invalid_rates(&candidate, 4034);
  candidate = rates;
  candidate.kappa_a_N_cc = -DBL_MIN;
  require_invalid_rates(&candidate, 4035);
  candidate = rates;
  candidate.mean_energy = 0.0;
  require_invalid_rates(&candidate, 4036);

  candidate = rates;
  candidate.eta_N_pair[0] = NAN;
  require_invalid_rates(&candidate, 4040);
  candidate = rates;
  candidate.eta_E_pair[0] = -DBL_MIN;
  require_invalid_rates(&candidate, 4041);
  candidate = rates;
  candidate.eta_N_pair[0] = 0.1;
  candidate.n_eq = 0.0;
  candidate.J_eq = 0.0;
  candidate.eta_N = 0.0;
  candidate.eta_E = 0.0;
  candidate.kappa_a_N = 0.0;
  candidate.kappa_a_E = 0.0;
  candidate.kappa_s = 0.0;
  candidate.kappa_tr = 0.0;
  candidate.eta_N_cc = 0.0;
  candidate.kappa_a_N_cc = 0.0;
  require_invalid_rates(&candidate, 4042);
  candidate = rates;
  candidate.species = ghl_m1_neutrino_nux;
  candidate.lepton_weight = 0.0;
  candidate.eta_N_cc = 0.0;
  candidate.kappa_a_N_cc = 0.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_validate_neutrino_rates(&candidate, NULL), ghl_success,
        "valid heavy-flavor rate control", 4043);
  candidate.eta_N_pair[0] = 0.1;
  candidate.eta_E_pair[0] = 0.1;
  require_invalid_rates(&candidate, 4043);

  candidate = rates;
  candidate.eta_N_cc = rates.eta_N + 0.01;
  require_invalid_rates(&candidate, 4050);
  candidate = rates;
  candidate.kappa_a_N_cc = rates.kappa_a_N + 0.01;
  require_invalid_rates(&candidate, 4051);
  candidate = rates;
  candidate.kappa_a_E = DBL_MAX;
  candidate.kappa_s = DBL_MAX;
  candidate.kappa_tr = DBL_MAX;
  candidate.eta_E = DBL_MAX;
  require_invalid_rates(&candidate, 4052);

  // The rounding-mode guard is an actual process configuration, not a
  // fabricated object state. Restore the caller's mode immediately.
  const int saved_rounding_mode = fegetround();
  M1_TEST_REQUIRE(
        saved_rounding_mode != -1, "could not read floating-point rounding mode", 4053);
  M1_TEST_REQUIRE(
        fesetround(FE_DOWNWARD) == 0, "could not select downward rounding mode", 4053);
  require_invalid_rates(&rates, 4053);
  M1_TEST_REQUIRE(
        fesetround(saved_rounding_mode) == 0,
        "could not restore floating-point rounding mode", 4053);

  candidate = rates;
  candidate.kappa_a_N = DBL_MIN;
  candidate.n_eq = 0x1p-53;
  candidate.J_eq = 0x1p-52;
  candidate.eta_N = 0.0;
  candidate.eta_E = candidate.kappa_a_E * candidate.J_eq;
  candidate.kappa_a_N_cc = DBL_MIN;
  candidate.eta_N_cc = 0.0;
  ghl_m1_neutrino_diagnostics underflow_diagnostics;
  ghl_m1_neutrino_diagnostics_initialize(&underflow_diagnostics);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_validate_neutrino_rates(&candidate, &underflow_diagnostics), ghl_success,
        "accepted representational rate underflow", 4054);
  M1_TEST_REQUIRE(
        underflow_diagnostics.rate_product_underflows >= 2,
        "accepted underflow products were not diagnosed", 4054);

  candidate = rates;
  candidate.kappa_a_E = 0.0;
  candidate.kappa_s = 0.0;
  candidate.kappa_tr = 0.0;
  candidate.eta_E = 0.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_validate_neutrino_rates(&candidate, NULL), ghl_success,
        "zero transport-opacity sum", 4055);

  candidate = rates;
  candidate.kappa_a_N = DBL_MAX;
  candidate.n_eq = DBL_MAX;
  candidate.mean_energy = DBL_MIN;
  candidate.J_eq = DBL_MAX * DBL_MIN;
  candidate.eta_N = DBL_MAX;
  candidate.kappa_a_N_cc = DBL_MAX;
  candidate.eta_N_cc = DBL_MAX;
  candidate.kappa_a_E = 0.0;
  candidate.eta_E = 0.0;
  candidate.kappa_s = 0.0;
  candidate.kappa_tr = 0.0;
  require_invalid_rates(&candidate, 4056);

  // Single-species validation rejects pair or non-CC electron number data,
  // while the aggregate validator accepts the full set of rates.
  candidate = rates;
  candidate.eta_N_pair[0] = 0.01;
  candidate.eta_E_pair[0] = 0.02;
  ghl_m1_neutrino_diagnostics single_diagnostics;
  ghl_m1_neutrino_diagnostics_initialize(&single_diagnostics);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_validate_single_species_rates(&candidate, &single_diagnostics),
        ghl_error_m1_microphysics_failure, "single-species pair-rate validation", 4057);
  M1_TEST_REQUIRE(
        single_diagnostics.provider_validation_failures == 1,
        "single-species partner requirement was not counted", 4057);
  candidate = rates;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_validate_single_species_rates(&candidate, NULL), ghl_success,
        "single-species electron rates", 4058);
  candidate.species = ghl_m1_neutrino_nux;
  candidate.lepton_weight = 0.0;
  candidate.eta_N_cc = 0.0;
  candidate.kappa_a_N_cc = 0.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_validate_single_species_rates(&candidate, NULL), ghl_success,
        "single-species heavy-flavor rates", 4059);

  double dYe = 17.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_lepton_increment(NULL, 1.0, 1.0, &dYe),
        ghl_error_m1_null_pointer, "null lepton rates", 4060);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_lepton_increment(&rates, 1.0, 1.0, NULL),
        ghl_error_m1_null_pointer, "null lepton output", 4061);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_lepton_increment(&rates, NAN, 1.0, &dYe),
        ghl_error_m1_invalid_state, "nonfinite lepton increment", 4062);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_lepton_increment(&rates, 1.0, 0.0, &dYe),
        ghl_error_m1_invalid_state, "zero baryon normalization", 4063);
  candidate = rates;
  candidate.lepton_weight = NAN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_lepton_increment(&candidate, 1.0, 1.0, &dYe),
        ghl_error_m1_microphysics_failure, "invalid lepton weight", 4064);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_lepton_increment(&rates, DBL_MAX, DBL_MIN, &dYe),
        ghl_error_m1_invalid_state, "overflowed lepton increment", 4065);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_lepton_increment(&rates, -2.0, 4.0, &dYe), ghl_success,
        "signed lepton increment", 4066);
  M1_TEST_REQUIRE_CLOSE(dYe, 0.5, 0.0, 0.0, "signed lepton increment value", 4066);

  candidate = rates;
  candidate.lepton_weight = 0.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_lepton_increment(&candidate, 1.0, 1.0, &dYe),
        ghl_error_m1_microphysics_failure, "wrong electron-neutrino lepton weight",
        4067);
  candidate = rates;
  candidate.species = ghl_m1_neutrino_anue;
  candidate.lepton_weight = 0.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_lepton_increment(&candidate, 1.0, 1.0, &dYe),
        ghl_error_m1_microphysics_failure, "wrong electron-antineutrino lepton weight",
        4068);
  candidate = rates;
  candidate.species = ghl_m1_neutrino_nux;
  candidate.lepton_weight = 1.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_lepton_increment(&candidate, 1.0, 1.0, &dYe),
        ghl_error_m1_microphysics_failure, "wrong heavy-flavor lepton weight", 4069);
  candidate = rates;
  candidate.species = ghl_m1_neutrino_nux;
  candidate.lepton_weight = 0.0;
  candidate.eta_N_cc = 0.0;
  candidate.kappa_a_N_cc = 0.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_lepton_increment(&candidate, 1.0, 1.0, &dYe),
        ghl_error_m1_microphysics_failure,
        "heavy-flavor nonzero charged-current exchange", 4070);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_lepton_increment(&candidate, -0.0, 1.0, &dYe),
        ghl_success, "heavy-flavor signed-zero charged-current exchange", 4071);
  M1_TEST_REQUIRE_CLOSE(
        dYe, 0.0, 0.0, 0.0, "heavy-flavor zero composition source", 4071);

  double N_out = -1.0;
  bool floor_applied = false;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_apply_neutrino_number_floor(NULL, 0.0, &N_out, &floor_applied),
        ghl_error_m1_null_pointer, "null number-floor parameters", 4070);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_apply_neutrino_number_floor(&nu_params, 0.0, NULL, &floor_applied),
        ghl_error_m1_null_pointer, "null number-floor output", 4071);
  ghl_m1_neutrino_parameters bad_nu_params = nu_params;
  bad_nu_params.N_floor = NAN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_apply_neutrino_number_floor(&bad_nu_params, 0.0, &N_out, &floor_applied),
        ghl_error_m1_invalid_state, "invalid number floor", 4072);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_apply_neutrino_number_floor(&nu_params, NAN, &N_out, &floor_applied),
        ghl_error_m1_invalid_state, "nonfinite number input", 4073);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_apply_neutrino_number_floor(&nu_params, 0.0, &N_out, NULL), ghl_success,
        "number floor without optional flag", 4074);
  M1_TEST_REQUIRE_CLOSE(
        N_out, nu_params.N_floor, 0.0, 0.0, "applied number floor", 4074);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_apply_neutrino_number_floor(&nu_params, 1.0, &N_out, &floor_applied),
        ghl_success, "unapplied number floor", 4075);
  M1_TEST_REQUIRE(
        !floor_applied && N_out == 1.0,
        "number floor changed an already-admissible value", 4075);
  ghl_m1_neutrino_diagnostics_initialize(NULL);

  ghl_m1_neutrino_state state_in, state_out;
  make_state(rng, &metric, &state_in);
  state_out = state_in;
  state_out.E += 0.1;
  state_out.F[0] += 0.02;
  ghl_m1_neutrino_exchange exchange = { 0 };

  // The explicit-thin helper is also a public caller boundary. Exercise each
  // required pointer independently; the helper must reject these before it
  // initializes the outputs or reads a later argument.
  int thin_selected = 1;
  ghl_m1_neutrino_state thin_state = state_in;
  ghl_m1_neutrino_exchange thin_exchange = { .dE_rad = -1.0 };
  ghl_m1_neutrino_diagnostics thin_diagnostics;
  ghl_m1_neutrino_diagnostics_initialize(&thin_diagnostics);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_try_neutrino_explicit_thin_update_with_diagnostics(
              NULL, &nu_params, &metric, &prims, &rates, 0.1, 2.0, &state_in,
              &thin_selected, &thin_state, &thin_exchange, &thin_diagnostics),
        ghl_error_m1_null_pointer, "null thin M1 parameters", 4500);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_try_neutrino_explicit_thin_update_with_diagnostics(
              m1_params, NULL, &metric, &prims, &rates, 0.1, 2.0, &state_in,
              &thin_selected, &thin_state, &thin_exchange, &thin_diagnostics),
        ghl_error_m1_null_pointer, "null thin neutrino parameters", 4501);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_try_neutrino_explicit_thin_update_with_diagnostics(
              m1_params, &nu_params, NULL, &prims, &rates, 0.1, 2.0, &state_in,
              &thin_selected, &thin_state, &thin_exchange, &thin_diagnostics),
        ghl_error_m1_null_pointer, "null thin metric", 4502);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_try_neutrino_explicit_thin_update_with_diagnostics(
              m1_params, &nu_params, &metric, NULL, &rates, 0.1, 2.0, &state_in,
              &thin_selected, &thin_state, &thin_exchange, &thin_diagnostics),
        ghl_error_m1_null_pointer, "null thin primitives", 4503);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_try_neutrino_explicit_thin_update_with_diagnostics(
              m1_params, &nu_params, &metric, &prims, NULL, 0.1, 2.0, &state_in,
              &thin_selected, &thin_state, &thin_exchange, &thin_diagnostics),
        ghl_error_m1_null_pointer, "null thin rates", 4504);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_try_neutrino_explicit_thin_update_with_diagnostics(
              m1_params, &nu_params, &metric, &prims, &rates, 0.1, 2.0, NULL,
              &thin_selected, &thin_state, &thin_exchange, &thin_diagnostics),
        ghl_error_m1_null_pointer, "null thin input state", 4505);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_try_neutrino_explicit_thin_update_with_diagnostics(
              m1_params, &nu_params, &metric, &prims, &rates, 0.1, 2.0, &state_in, NULL,
              &thin_state, &thin_exchange, &thin_diagnostics),
        ghl_error_m1_null_pointer, "null thin selection flag", 4506);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_try_neutrino_explicit_thin_update_with_diagnostics(
              m1_params, &nu_params, &metric, &prims, &rates, 0.1, 2.0, &state_in,
              &thin_selected, NULL, &thin_exchange, &thin_diagnostics),
        ghl_error_m1_null_pointer, "null thin state output", 4507);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_try_neutrino_explicit_thin_update_with_diagnostics(
              m1_params, &nu_params, &metric, &prims, &rates, 0.1, 2.0, &state_in,
              &thin_selected, &thin_state, NULL, &thin_diagnostics),
        ghl_error_m1_null_pointer, "null thin exchange output", 4508);

  // A thick scattering opacity reaches the second inequality after the
  // absorption side passes.
  ghl_m1_neutrino_rates thick_scattering = rates;
  thick_scattering.kappa_a_E = 0.10;
  thick_scattering.kappa_s = 20.0;
  thick_scattering.kappa_tr = 20.10;
  thick_scattering.eta_E = thick_scattering.kappa_a_E * thick_scattering.J_eq;
  thin_state = state_in;
  thin_exchange = (ghl_m1_neutrino_exchange){ .dE_rad = -3.0 };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_try_neutrino_explicit_thin_update_with_diagnostics(
              m1_params, &nu_params, &metric, &prims, &thick_scattering, 0.1, 2.0,
              &state_in, &thin_selected, &thin_state, &thin_exchange, &thin_diagnostics),
        ghl_success, "thin scattering non-selection", 4509);
  M1_TEST_REQUIRE(
        thin_selected == 0 && memcmp(&thin_state, &state_in, sizeof(thin_state)) == 0,
        "scattering non-selection changed state", 4509);
  require_zero_exchange(&thin_exchange, "scattering non-selection exchange", 4509);

  // An invalid provider rate and a non-finite lapse are rejected after the
  // output transaction is initialized, preserving the input state and zero
  // exchange.
  ghl_m1_neutrino_rates bad_thin_rates = rates;
  bad_thin_rates.eta_E = -DBL_MIN;
  thin_state = state_in;
  thin_exchange = (ghl_m1_neutrino_exchange){ .dE_rad = -4.0 };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_try_neutrino_explicit_thin_update_with_diagnostics(
              m1_params, &nu_params, &metric, &prims, &bad_thin_rates, 0.1, 2.0,
              &state_in, &thin_selected, &thin_state, &thin_exchange, &thin_diagnostics),
        ghl_error_m1_microphysics_failure, "invalid thin rates", 4510);
  M1_TEST_REQUIRE(
        memcmp(&thin_state, &state_in, sizeof(thin_state)) == 0,
        "invalid thin rates changed state", 4510);
  require_zero_exchange(&thin_exchange, "invalid thin rates exchange", 4510);
  ghl_metric_quantities bad_thin_metric = metric;
  bad_thin_metric.lapse = NAN;
  thin_state = state_in;
  thin_exchange = (ghl_m1_neutrino_exchange){ .dE_rad = -5.0 };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_try_neutrino_explicit_thin_update_with_diagnostics(
              m1_params, &nu_params, &bad_thin_metric, &prims, &rates, 0.1, 2.0,
              &state_in, &thin_selected, &thin_state, &thin_exchange, &thin_diagnostics),
        ghl_error_m1_invalid_state, "invalid thin lapse", 4511);
  M1_TEST_REQUIRE(
        memcmp(&thin_state, &state_in, sizeof(thin_state)) == 0,
        "invalid thin lapse changed state", 4511);
  require_zero_exchange(&thin_exchange, "invalid thin lapse exchange", 4511);

  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_assemble_exchange(
              NULL, &state_out, &rates, 0.1, 1.0, 2.0, &exchange),
        ghl_error_m1_null_pointer, "null exchange input state", 4080);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_assemble_exchange(
              &state_in, NULL, &rates, 0.1, 1.0, 2.0, &exchange),
        ghl_error_m1_null_pointer, "null exchange output state", 4081);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_assemble_exchange(
              &state_in, &state_out, NULL, 0.1, 1.0, 2.0, &exchange),
        ghl_error_m1_null_pointer, "null exchange rates", 4082);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_assemble_exchange(
              &state_in, &state_out, &rates, 0.1, 1.0, 2.0, NULL),
        ghl_error_m1_null_pointer, "null exchange output", 4083);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_assemble_exchange(
              &state_in, &state_out, &rates, 0.1, 0.0, 2.0, &exchange),
        ghl_error_m1_invalid_state, "nonpositive exchange determinant", 4084);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_assemble_exchange(
              &state_in, &state_out, &rates, NAN, 1.0, 2.0, &exchange),
        ghl_error_m1_invalid_state, "nonfinite lepton exchange", 4085);
  ghl_m1_neutrino_state bad_state = state_out;
  bad_state.N = NAN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_assemble_exchange(
              &state_in, &bad_state, &rates, 0.1, 1.0, 2.0, &exchange),
        ghl_error_m1_invalid_state, "nonfinite number exchange", 4086);
  bad_state = state_out;
  bad_state.E = NAN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_assemble_exchange(
              &state_in, &bad_state, &rates, 0.1, 1.0, 2.0, &exchange),
        ghl_error_m1_invalid_state, "nonfinite energy exchange", 4087);
  bad_state = state_out;
  bad_state.F[0] = NAN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_assemble_exchange(
              &state_in, &bad_state, &rates, 0.1, 1.0, 2.0, &exchange),
        ghl_error_m1_invalid_state, "nonfinite flux exchange", 4088);
  bad_state = state_out;
  bad_state.E = DBL_MAX;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_assemble_exchange(
              &state_in, &bad_state, &rates, 0.1, DBL_MAX, 2.0, &exchange),
        ghl_error_m1_invalid_state, "overflowed matter energy exchange", 4089);
  bad_state = state_out;
  bad_state.F[0] = DBL_MAX;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_assemble_exchange(
              &state_in, &bad_state, &rates, 0.1, DBL_MAX, 2.0, &exchange),
        ghl_error_m1_invalid_state, "overflowed matter momentum exchange", 4090);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_assemble_exchange(
              &state_in, &state_out, &rates, DBL_MAX, 1.0, DBL_MIN, &exchange),
        ghl_error_m1_invalid_state, "overflowed electron exchange", 4091);
  candidate = rates;
  candidate.lepton_weight = 0.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_assemble_exchange(
              &state_in, &state_out, &candidate, 0.1, 1.0, 2.0, &exchange),
        ghl_error_m1_microphysics_failure, "exchange lepton policy", 4092);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_assemble_exchange(
              &state_in, &state_out, &rates, 0.1, 1.0, 0.0, &exchange),
        ghl_error_m1_invalid_state, "exchange baryon normalization", 4093);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_assemble_exchange(
              &state_in, &state_out, &rates, 0.1, 1.0, 2.0, &exchange),
        ghl_success, "valid exchange assembly", 4094);
  require_exchange_contract(&state_in, &state_out, &exchange, &metric, 2.0, 4094);

  double N_update = -1.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_update_neutrino_number_backward_euler(
              NULL, &rates, 0.1, 1.0, 1.0, &N_update),
        ghl_error_m1_null_pointer, "null BE parameters", 4100);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_update_neutrino_number_backward_euler(
              &nu_params, NULL, 0.1, 1.0, 1.0, &N_update),
        ghl_error_m1_null_pointer, "null BE rates", 4101);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_update_neutrino_number_backward_euler(
              &nu_params, &rates, 0.1, 1.0, 1.0, NULL),
        ghl_error_m1_null_pointer, "null BE output", 4102);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_update_neutrino_number_backward_euler(
              &nu_params, &rates, NAN, 1.0, 1.0, &N_update),
        ghl_error_m1_invalid_state, "nonfinite BE timestep", 4103);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_update_neutrino_number_backward_euler(
              &nu_params, &rates, -0.1, 1.0, 1.0, &N_update),
        ghl_error_m1_invalid_state, "negative BE timestep", 4104);
  ghl_m1_neutrino_parameters zero_gamma_floor = nu_params;
  zero_gamma_floor.Gamma_N_floor = 0.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_update_neutrino_number_backward_euler(
              &zero_gamma_floor, &rates, 0.1, 1.0, 1.0, &N_update),
        ghl_success, "default BE Gamma floor", 4105);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_update_neutrino_number_backward_euler(
              &nu_params, &rates, 0.1, nu_params.Gamma_N_floor, 1.0, &N_update),
        ghl_error_m1_invalid_state, "BE Gamma floor boundary", 4106);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_update_neutrino_number_backward_euler(
              &nu_params, &rates, 0.1, NAN, 1.0, &N_update),
        ghl_error_m1_invalid_state, "nonfinite BE Gamma", 4107);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_update_neutrino_number_backward_euler(
              &nu_params, &rates, 0.1, 1.0, NAN, &N_update),
        ghl_error_m1_invalid_state, "nonfinite BE number", 4108);
  candidate = rates;
  candidate.eta_N = -1.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_update_neutrino_number_backward_euler(
              &nu_params, &candidate, 0.1, 1.0, 1.0, &N_update),
        ghl_error_m1_microphysics_failure, "invalid BE rates", 4109);
  candidate = rates;
  candidate.kappa_a_N = DBL_MAX;
  candidate.n_eq = 1.0;
  candidate.eta_N = DBL_MAX;
  candidate.kappa_a_N_cc = DBL_MAX;
  candidate.eta_N_cc = DBL_MAX;
  candidate.kappa_a_E = 0.0;
  candidate.kappa_s = 0.0;
  candidate.kappa_tr = 0.0;
  candidate.eta_E = 0.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_update_neutrino_number_backward_euler(
              &nu_params, &candidate, DBL_MAX, 1.0, 1.0, &N_update),
        ghl_success, "scaled BE denominator", 4110);
  M1_TEST_REQUIRE_CLOSE(
        N_update, 1.0, 2.0e-15, 0.0, "scaled BE denominator endpoint", 4110);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_update_neutrino_number_backward_euler(
              &nu_params, &candidate, 1.0, 1.0, DBL_MAX, &N_update),
        ghl_success, "scaled BE numerator", 4111);
  M1_TEST_REQUIRE_CLOSE(
        N_update, 2.0, 2.0e-15, 0.0, "scaled BE numerator endpoint", 4111);

  // dt_alpha*kappa overflows before division by Gamma_N although the
  // endpoint is finite and close to the equilibrium value eta/kappa = 0.01.
  make_rates(ghl_m1_neutrino_nue, 1.0e150, 0.0, 0.0, 0.01, 1.0, 0.0, 0.0, &candidate);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_validate_neutrino_rates(&candidate, NULL), ghl_success,
        "large finite BE rate bundle", 4113);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_update_neutrino_number_backward_euler(
              &nu_params, &candidate, 1.0e159, 100.0, 1.0, &N_update),
        ghl_success, "BE division after overflowing product", 4113);
  M1_TEST_REQUIRE_CLOSE(N_update, 1.0, 2.0e-15, 0.0, "scaled finite BE endpoint", 4113);

  // Scaled evaluation must still reject an endpoint whose mathematical value
  // exceeds binary64. Here the stiff limit is Gamma_N*n_eq = 2*DBL_MAX.
  make_rates(ghl_m1_neutrino_nue, 1.0, 0.0, 0.0, DBL_MAX, 1.0, 0.0, 0.0, &candidate);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_update_neutrino_number_backward_euler(
              &nu_params, &candidate, DBL_MAX, 2.0, 0.0, &N_update),
        ghl_error_m1_invalid_state, "nonrepresentable BE endpoint", 4114);
  candidate = rates;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_update_neutrino_number_backward_euler(
              &nu_params, &candidate, 0.0, 1.0, 1.0, &N_update),
        ghl_success, "zero-step BE update", 4112);
  M1_TEST_REQUIRE_CLOSE(N_update, 1.0, 0.0, 0.0, "zero-step BE number", 4112);

  // Repair and EN-bound APIs expose independent validation order and optional
  // diagnostics behavior.
  ghl_m1_neutrino_diagnostics repair_nd;
  ghl_m1_neutrino_diagnostics_initialize(&repair_nd);
  ghl_m1_neutrino_state repair_state = state_in;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_repair_neutrino_state(
              NULL, &nu_params, &metric, &repair_state, &repair_nd),
        ghl_error_m1_null_pointer, "null repair M1 parameters", 4120);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_repair_neutrino_state(
              m1_params, NULL, &metric, &repair_state, &repair_nd),
        ghl_error_m1_null_pointer, "null repair neutrino parameters", 4121);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_repair_neutrino_state(
              m1_params, &nu_params, NULL, &repair_state, &repair_nd),
        ghl_error_m1_null_pointer, "null repair metric", 4122);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_repair_neutrino_state(m1_params, &nu_params, &metric, NULL, &repair_nd),
        ghl_error_m1_null_pointer, "null repair state", 4123);
  bad_nu_params = nu_params;
  bad_nu_params.N_floor = NAN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_repair_neutrino_state(
              m1_params, &bad_nu_params, &metric, &repair_state, &repair_nd),
        ghl_error_m1_invalid_state, "invalid repair floor", 4125);
  repair_state = state_in;
  repair_state.N = NAN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_repair_neutrino_state(
              m1_params, &nu_params, &metric, &repair_state, &repair_nd),
        ghl_error_m1_invalid_state, "nonfinite repair number", 4126);
  repair_state = state_in;
  repair_state.F[1] = NAN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_repair_neutrino_state(
              m1_params, &nu_params, &metric, &repair_state, &repair_nd),
        ghl_error_m1_invalid_state, "nonfinite repair flux", 4127);
  repair_state = state_in;
  const ghl_m1_neutrino_state repair_before = repair_state;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_repair_neutrino_state(
              m1_params, &nu_params, &metric, &repair_state, NULL),
        ghl_success, "repair without diagnostics", 4128);
  M1_TEST_REQUIRE(
        memcmp(&repair_state, &repair_before, sizeof(repair_state)) == 0,
        "no-op repair changed an admissible state", 4128);

  ghl_m1_neutrino_current current = { 0 };
  current.J = 2.0;
  current.Gamma_N = 2.0;
  ghl_m1_neutrino_state bound_state = state_in;
  bound_state.N = 2.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_check_EN_bounds(NULL, &nu_params, &current),
        ghl_error_m1_null_pointer, "null EN state", 4130);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_check_EN_bounds(&bound_state, NULL, &current),
        ghl_error_m1_null_pointer, "null EN parameters", 4131);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_check_EN_bounds(&bound_state, &nu_params, NULL),
        ghl_error_m1_null_pointer, "null EN current", 4132);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_check_EN_bounds(&bound_state, &nu_params, &current), ghl_success,
        "disabled EN bounds", 4133);
  ghl_m1_neutrino_parameters bounded_nu_params = nu_params;
  bounded_nu_params.enforce_mean_energy_bounds = 1;
  bounded_nu_params.mean_energy_min = NAN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_check_EN_bounds(&bound_state, &bounded_nu_params, &current),
        ghl_error_m1_invalid_state, "nonfinite EN lower bound", 4134);
  bounded_nu_params.mean_energy_min = 3.0;
  bounded_nu_params.mean_energy_max = 2.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_check_EN_bounds(&bound_state, &bounded_nu_params, &current),
        ghl_error_m1_invalid_state, "reversed EN bounds", 4135);
  bounded_nu_params.mean_energy_min = 0.0;
  bounded_nu_params.mean_energy_max = 0.0;
  bound_state.N = NAN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_check_EN_bounds(&bound_state, &bounded_nu_params, &current),
        ghl_error_m1_invalid_state, "nonfinite EN number", 4136);
  bound_state.N = 0.5 * nu_params.N_floor;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_check_EN_bounds(&bound_state, &bounded_nu_params, &current),
        ghl_error_m1_invalid_state, "below-floor EN number", 4137);
  bound_state.N = 2.0;
  current.J = NAN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_check_EN_bounds(&bound_state, &bounded_nu_params, &current),
        ghl_error_m1_invalid_state, "nonfinite EN current", 4138);
  current.J = DBL_MAX;
  current.Gamma_N = DBL_MAX;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_check_EN_bounds(&bound_state, &bounded_nu_params, &current),
        ghl_error_m1_invalid_state, "overflowed EN ratio", 4139);
  current.J = 2.0;
  current.Gamma_N = 2.0;
  bounded_nu_params.mean_energy_min = 3.0;
  bounded_nu_params.mean_energy_max = 4.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_check_EN_bounds(&bound_state, &bounded_nu_params, &current),
        ghl_error_m1_invalid_state, "low EN ratio", 4140);
  bounded_nu_params.mean_energy_min = 0.0;
  bounded_nu_params.mean_energy_max = 1.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_check_EN_bounds(&bound_state, &bounded_nu_params, &current),
        ghl_error_m1_invalid_state, "high EN ratio", 4141);
  bounded_nu_params.mean_energy_max = 4.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_check_EN_bounds(&bound_state, &bounded_nu_params, &current),
        ghl_success, "valid EN ratio", 4142);
  bounded_nu_params.N_floor = 0.0;
  bound_state.N = DBL_MAX;
  current.J = DBL_MAX;
  current.Gamma_N = 2.;
  bounded_nu_params.mean_energy_min = bounded_nu_params.mean_energy_max = 2.;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_check_EN_bounds(&bound_state, &bounded_nu_params, &current),
        ghl_success, "finite mean energy despite overflow of J Gamma_N", 4144);
  bound_state.N = 0.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_check_EN_bounds(&bound_state, &bounded_nu_params, &current),
        ghl_success, "zero-number EN skip", 4143);

  // Public source boundaries are exercised with a known valid closure input;
  // the tests below check the pointer, state, and configuration arguments.
  const ghl_m1_rad_state rad_state = ghl_m1_neutrino_project_rad_state(&state_in);
  ghl_m1_sources sources = { 0 };
  double N_source = 0.0;
  bool fallback = false;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_EF_interaction_sources_validated(
              NULL, &metric, &prims, &rad_state, &rates, &fallback, &sources),
        ghl_error_m1_null_pointer, "null diagnostic source parameters", 4150);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_EF_interaction_sources_validated(
              m1_params, NULL, &prims, &rad_state, &rates, &fallback, &sources),
        ghl_error_m1_null_pointer, "null diagnostic source metric", 4151);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_EF_interaction_sources_validated(
              m1_params, &metric, NULL, &rad_state, &rates, &fallback, &sources),
        ghl_error_m1_null_pointer, "null diagnostic source primitives", 4152);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_EF_interaction_sources_validated(
              m1_params, &metric, &prims, NULL, &rates, &fallback, &sources),
        ghl_error_m1_null_pointer, "null diagnostic source radiation", 4153);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_EF_interaction_sources_validated(
              m1_params, &metric, &prims, &rad_state, NULL, &fallback, &sources),
        ghl_error_m1_null_pointer, "null diagnostic source rates", 4154);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_EF_interaction_sources_validated(
              m1_params, &metric, &prims, &rad_state, &rates, &fallback, NULL),
        ghl_error_m1_null_pointer, "null diagnostic source output", 4155);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_compute_EF_interaction_sources_validated(
              m1_params, &metric, &prims, &rad_state, &rates, NULL, &sources),
        ghl_success, "diagnostic source without fallback flag", 4156);

  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_interaction_sources(
              m1_params, &nu_params, &metric, &prims, &state_in, &rates, &sources,
              &N_source),
        ghl_success, "validated public interaction source", 4157);
  ghl_m1_neutrino_parameters invalid_source_nu = nu_params;
  invalid_source_nu.N_floor = NAN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_interaction_sources(
              m1_params, &invalid_source_nu, &metric, &prims, &state_in, &rates,
              &sources, &N_source),
        ghl_error_m1_invalid_state, "invalid public source number floor", 4158);
  ghl_m1_neutrino_rates invalid_source_rates = rates;
  invalid_source_rates.eta_E = NAN;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_interaction_sources(
              m1_params, &nu_params, &metric, &prims, &state_in, &invalid_source_rates,
              &sources, &N_source),
        ghl_error_m1_microphysics_failure, "invalid public source rates", 4158);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_interaction_sources_from_closure(
              m1_params, &nu_params, &metric, &prims, &state_in, NULL, &rates, &sources,
              &N_source),
        ghl_error_m1_null_pointer, "null source closure", 4159);
  ghl_m1_closure closure;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_closure(m1_params, &metric, &prims, &state_in, &closure),
        ghl_success, "source closure construction", 4160);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_interaction_sources_from_closure(
              m1_params, &nu_params, &metric, &prims, &state_in, &closure,
              &invalid_source_rates, &sources, &N_source),
        ghl_error_m1_microphysics_failure, "invalid closure-source rates", 4161);
  ghl_m1_closure invalid_source_closure = closure;
  invalid_source_closure.P[0][0] = NAN;
  sources = (ghl_m1_sources){ .S_E = -76.0, .S = { -77.0, -78.0, -79.0 } };
  N_source = -80.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_compute_neutrino_interaction_sources_from_closure(
              m1_params, &nu_params, &metric, &prims, &state_in, &invalid_source_closure,
              &rates, &sources, &N_source),
        ghl_error_m1_invalid_state, "invalid closure-source tensor", 4162);
  if(sources.S_E != -76.0 || sources.S[0] != -77.0 || N_source != -80.0) {
    ghl_error("M1 source-update case 4163: invalid closure-source published outputs\n");
  }

  thin_selected = 0;
  thin_exchange = (ghl_m1_neutrino_exchange){ 0 };
  thin_state = state_in;
  ghl_m1_neutrino_diagnostics_initialize(&thin_diagnostics);
  ghl_m1_neutrino_rates thick_rates = rates;
  thick_rates.kappa_a_E = 20.0;
  thick_rates.kappa_s = 20.0;
  thick_rates.kappa_tr = 40.0;
  thick_rates.eta_E = thick_rates.kappa_a_E * thick_rates.J_eq;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_try_neutrino_explicit_thin_update_with_diagnostics(
              m1_params, &nu_params, &metric, &prims, &thick_rates, 0.1, 2.0, &state_in,
              &thin_selected, &thin_state, &thin_exchange, &thin_diagnostics),
        ghl_success, "thin non-selection", 4160);
  M1_TEST_REQUIRE(
        thin_selected == 0 && memcmp(&thin_state, &state_in, sizeof(thin_state)) == 0,
        "thin non-selection mutated state", 4160);
  require_zero_exchange(&thin_exchange, "thin non-selection exchange", 4160);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_try_neutrino_explicit_thin_update_with_diagnostics(
              m1_params, &nu_params, &metric, &prims, &rates, NAN, 2.0, &state_in,
              &thin_selected, &thin_state, &thin_exchange, &thin_diagnostics),
        ghl_error_m1_invalid_state, "thin nonfinite timestep", 4161);
}
