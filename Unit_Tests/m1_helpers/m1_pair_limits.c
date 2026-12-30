#include "m1_source_checks.h"

#include <float.h>
#include <math.h>
#include <string.h>

static void
test_pair_effective_rate_failure_contracts(const ghl_m1_parameters *m1_params) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_parameters params[2];
  make_neutrino_parameters(&params[0]);
  make_neutrino_parameters(&params[1]);
  const ghl_m1_neutrino_state input[2]
        = { { .N = 1.0, .E = 1.0 }, { .N = 1.0, .E = 1.0 } };
  for(int i = 0; i < 8; ++i) {
    ghl_m1_neutrino_rates rates[2];
    make_rates(
          ghl_m1_neutrino_nue, 0.0, 0.0, 0.0, i == 1 ? 0.0 : 1.0, 1.0, 0.0, 0.0,
          &rates[0]);
    make_rates(
          ghl_m1_neutrino_anue, 0.0, 0.0, 0.0, i == 0 ? 0.0 : 1.0, 1.0, 0.0, 0.0,
          &rates[1]);
    if(i == 0) {
      rates[0].eta_E_pair[0] = 1.0;
    }
    if(i == 1) {
      rates[1].eta_E_pair[0] = 1.0;
    }
    if(i == 2) {
      rates[0].eta_E_pair[1] = DBL_MAX;
      rates[0].eta_E_pair[2] = DBL_MAX;
    }
    if(i == 3) {
      for(int species = 0; species < 2; ++species) {
        rates[species].eta_E_pair[0] = 0.3 * DBL_MAX;
        rates[species].eta_E_pair[1] = 0.3 * DBL_MAX;
        rates[species].eta_E_pair[2] = 0.3 * DBL_MAX;
      }
    }
    ghl_m1_neutrino_state pair_input[2] = { input[0], input[1] };
    if(i == 3) {
      pair_input[0].N = 2.0;
      pair_input[1].N = 2.0;
    }
    if(i == 4 || i == 5) {
      // At N/N_eq = 1/4 on each leg, a split of 2 makes an energy gain
      // negative. Two very large vacancy gains instead overflow their product.
      pair_input[0].N = pair_input[1].N = .25;
      rates[0].eta_E_pair[ghl_m1_neutrino_pair_process_pair] = 1.;
      if(i == 4) {
        rates[0].annihilation_vacuum.energy_asymmetry = 2.;
      }
      else {
        rates[0].annihilation_vacuum.unblocking[0] = DBL_MAX;
        rates[0].annihilation_vacuum.unblocking[1] = DBL_MAX;
      }
      rates[1].annihilation_vacuum = rates[0].annihilation_vacuum;
    }
    if(i >= 6) {
      // An active annihilation channel cannot use an occupation bound
      // outside [0,1], even when the independent source stage succeeds.
      rates[0].eta_E_pair[ghl_m1_neutrino_pair_process_pair] = 1.0;
      params[0].pair_max_occupation = i == 6 ? -0.1 : 1.1;
    }
    ghl_m1_neutrino_state output[2];
    ghl_m1_neutrino_exchange exchange[2];
    ghl_m1_neutrino_source_diagnostics diagnostics[2];
    ghl_m1_neutrino_diagnostics neutrino_diagnostics[2] = { { 0 } };
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_solve_neutrino_pair_source_update(
                m1_params, params, &metric, &prims, rates, pair_input, pair_input, 1.0,
                1.0, output, exchange, diagnostics, neutrino_diagnostics),
          i == 4 ? ghl_error_m1_microphysics_failure : ghl_error_m1_invalid_state,
          "invalid effective pair rates", 4820 + i);
    for(int species = 0; species < 2; ++species) {
      M1_TEST_REQUIRE(
            memcmp(&pair_input[species], &output[species], sizeof(input[species])) == 0,
            "effective pair failure changed state", 4820 + i);
      require_zero_exchange(
            &exchange[species], "effective pair failure exchange", 4820 + i);
    }
  }
}

static void test_pair_number_endpoint_failures(const ghl_m1_parameters *m1_params) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_parameters nu_params[2];
  ghl_m1_neutrino_rates rates[2];
  for(int species = 0; species < 2; ++species) {
    make_neutrino_parameters(&nu_params[species]);
    make_rates(
          species == 0 ? ghl_m1_neutrino_nue : ghl_m1_neutrino_anue, 0.0, 0.0, 0.0,
          DBL_MAX, 1.0, 1.0 / 3.0, 0.0, &rates[species]);
    nu_params[species].N_floor = 0.0;
  }
  const ghl_m1_neutrino_state transport[2]
        = { { .N = DBL_MAX, .E = 1.0 }, { .N = 0.0, .E = 1.0 } };
  ghl_m1_neutrino_state output[2];
  ghl_m1_neutrino_exchange exchange[2];
  ghl_m1_neutrino_source_diagnostics diagnostics[2];
  ghl_m1_neutrino_diagnostics nd[2] = { { 0 }, { 0 } };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, nu_params, &metric, &prims, rates, transport, transport,
              DBL_MAX, 1.0, output, exchange, diagnostics, nd),
        ghl_error_m1_implicit_terminal_fallback, "pair number endpoint overflow", 4830);
  for(int species = 0; species < 2; ++species) {
    M1_TEST_REQUIRE(
          memcmp(&output[species], &transport[species], sizeof(output[species])) == 0
                && diagnostics[species].path
                         == ghl_m1_neutrino_source_path_terminal_no_update
                && diagnostics[species].terminal_no_update
                && nd[species].source_terminal_fallbacks == 1,
          "pair number overflow was not transactional", 4830);
    require_zero_exchange(&exchange[species], "pair number overflow exchange", 4830);
  }

  // With Gamma_N=1.25, equal finite equilibrium populations produce an
  // unrepresentable smaller root too, not merely y + (N_e-N_a).
  prims.vU[0] = 0.6;
  prims.u0 = 1.25;
  const ghl_m1_neutrino_state moving[2]
        = { { .N = 1.0, .E = 1.75, .F = { 1.25, 0.0, 0.0 } },
            { .N = 1.0, .E = 1.75, .F = { 1.25, 0.0, 0.0 } } };
  for(int species = 0; species < 2; ++species) {
    make_rates(
          species == 0 ? ghl_m1_neutrino_nue : ghl_m1_neutrino_anue, 0.0, 0.0, 0.0,
          DBL_MAX, 1.0, DBL_MAX / 4.0, 0.0, &rates[species]);
    nd[species] = (ghl_m1_neutrino_diagnostics){ 0 };
    ghl_m1_neutrino_current current;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_neutrino_derive_current(
                m1_params, &nu_params[species], &metric, &prims, &moving[species],
                &current),
          ghl_success, "moving pair overflow current", 4833);
    M1_TEST_REQUIRE_CLOSE(
          current.Gamma_N, 1.25, 64.0 * DBL_EPSILON, 0.0,
          "moving pair number normalization", 4833);
  }
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, nu_params, &metric, &prims, rates, moving, moving, DBL_MAX, 1.0,
              output, exchange, diagnostics, nd),
        ghl_error_m1_implicit_terminal_fallback, "both pair number endpoints overflow",
        4833);
  for(int species = 0; species < 2; ++species) {
    M1_TEST_REQUIRE(
          memcmp(&output[species], &moving[species], sizeof(output[species])) == 0
                && diagnostics[species].terminal_no_update
                && nd[species].source_terminal_fallbacks == 1,
          "equal pair overflow changed state or diagnostics", 4833);
    require_zero_exchange(&exchange[species], "equal pair overflow exchange", 4833);
  }
  make_primitives(&prims);

  for(int species = 0; species < 2; ++species) {
    make_rates(
          species == 0 ? ghl_m1_neutrino_nue : ghl_m1_neutrino_anue, 0.0, 0.0, 0.0, 0.1,
          1.0, 100.0 / 3.0, 0.0, &rates[species]);
    nu_params[species].N_floor = 0.5;
  }
  const ghl_m1_neutrino_state above_floor[2]
        = { { .N = 1.0, .E = 1.0 }, { .N = 1.0, .E = 1.0 } };
  nd[0] = (ghl_m1_neutrino_diagnostics){ 0 };
  nd[1] = (ghl_m1_neutrino_diagnostics){ 0 };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, nu_params, &metric, &prims, rates, above_floor, above_floor,
              1.0, 1.0, output, exchange, diagnostics, nd),
        ghl_error_m1_implicit_terminal_fallback, "pair endpoint below number floor",
        4831);
  for(int species = 0; species < 2; ++species) {
    M1_TEST_REQUIRE(
          memcmp(&output[species], &above_floor[species], sizeof(output[species])) == 0
                && diagnostics[species].path
                         == ghl_m1_neutrino_source_path_terminal_no_update
                && nd[species].source_terminal_fallbacks == 1,
          "pair number-floor failure was not transactional", 4831);
    require_zero_exchange(&exchange[species], "pair number-floor exchange", 4831);
  }
}

static void test_pair_log_vacancy(void) {
  ghl_m1_neutrino_parameters nu[2] = { { 0 } };
  ghl_m1_neutrino_current current[2] = { { 0 } };
  ghl_m1_neutrino_rates rates[2], corrected[2];
  const double lte[2] = { 1., 1. }, zero[3] = { 0 }, energy[2][3] = { { 0 } };
  make_pair_oracle_rates(rates, lte, lte, zero, energy);
  ghl_m1_neutrino_log_annihilation *log_rates = &rates[0].log_annihilation;
  *log_rates = (ghl_m1_neutrino_log_annihilation){ .active = true,
                                                   .use_trial_vacancy = true,
                                                   .log_odds = { 800., 0. } };
  for(int i = 0; i < 2; ++i) {
    nu[1].pair_max_occupation = i ? 1.1 : -0.1;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_pair_prepare_log_rates(nu, current, rates, corrected),
          ghl_error_m1_invalid_state, "invalid pair occupation bound", 4860);
  }
  nu[1].pair_max_occupation = 1.;
  current[1].n_com = 1.;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_pair_prepare_log_rates(nu, current, rates, corrected),
        ghl_error_m1_invalid_state, "occupied logarithmic pair leg without energy",
        4860);
  current[1].n_com = 0.;
  // In vacuum each vacancy is one. Recover both unblocked moments even
  // when their LTE values rounded to zero or the gain exceeds DBL_MAX.
  const int ann = ghl_m1_neutrino_pair_process_pair;
  rates[0].annihilation_vacuum.energy_asymmetry = 0.25;
  for(int i = 0; i < 2; ++i) {
    log_rates->log_odds[0] = i ? 700. : 800.;
    log_rates->log_number = log_rates->log_energy = i ? -60. : 0.;
    rates[1].log_annihilation = *log_rates;
    const double gain = exp(log_rates->log_number);
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_pair_prepare_log_rates(nu, current, rates, corrected), ghl_success,
          "recover pair emission in vacuum", 4861);
    for(int s = 0; s < 2; ++s) {
      M1_TEST_REQUIRE_CLOSE(
            corrected[s].eta_N_pair[ann], gain, 1.e-13, 0., "vacuum number gain", 4861);
      M1_TEST_REQUIRE_CLOSE(
            corrected[s].eta_E_pair[ann], gain * (s ? 0.75 : 1.25), 1.e-13, 0.,
            "vacuum energy split", 4861);
    }
  }
  log_rates->log_odds[0] = 800.;
  for(int i = 0; i < 2; ++i) {
    log_rates->log_number = i ? 800. : 0.;
    log_rates->log_energy = i ? 0. : 800.;
    rates[1].log_annihilation = *log_rates;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_pair_prepare_log_rates(nu, current, rates, corrected),
          ghl_error_m1_invalid_state, "overflow in recovered pair emission", 4862);
  }
  log_rates->use_trial_vacancy = false;
  log_rates->log_number = log_rates->log_energy = 0.;
  rates[1].log_annihilation = *log_rates;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_pair_prepare_log_rates(nu, current, rates, corrected), ghl_success,
        "frozen vacancy with energy split", 4863);
  M1_TEST_REQUIRE(
        corrected[0].eta_N_pair[ann] == 0. && corrected[1].eta_E_pair[ann] == 0.,
        "frozen vacancy lost the blocked limit", 4863);
  rates[0].annihilation_vacuum.energy_asymmetry = 1.;
  double forward[3];
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_pair_forward_factors(nu, current, rates, forward),
        ghl_error_m1_invalid_state, "zero pair energy factor", 4864);
}

static void test_dilute_pair_update(ghl_m1_parameters params) {
  params.host_owns_source_retries = true;
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  const ghl_primitive_quantities rest = { .u0 = 1. };
  const ghl_m1_neutrino_parameters nu[2] = { { 0 } };
  const ghl_m1_neutrino_state input[2] = { { .E = 1. }, { .E = 1., .N = 1. } };
  ghl_m1_neutrino_state out[2];
  ghl_m1_neutrino_exchange exchange[2];
  ghl_m1_neutrino_source_diagnostics diagnostics[2];
  ghl_m1_neutrino_rates rates[2];
  for(int i = 0; i < 3; ++i) {
    ghl_m1_neutrino_diagnostics nd[2] = { { 0 } };
    for(int s = 0; s < 2; ++s) {
      make_rates(
            s ? ghl_m1_neutrino_anue : ghl_m1_neutrino_nue, 0., 0., 0., 1., 1., 0., 0.,
            &rates[s]);
      rates[s].dilute_lte = true;
      rates[s].spectral = (ghl_m1_neutrino_spectral_data){
        .available = true, .temperature_MeV = 1., .sign = rates[s].lepton_weight
      };
      rates[s].inverse_number = i ? 1. : 0.;
      rates[s].eta_N_pair[ghl_m1_neutrino_pair_process_plasmon] = i == 2 ? 0. : 1.;
    }
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_solve_neutrino_pair_source_update(
                &params, nu, &metric, &rest, rates, input, input, 1., 1., out, exchange,
                diagnostics, nd),
          ghl_success, "dilute pair with an empty leg", 4865);
    // y + y(y+1) = 1 with inverse reactions. Without emission the
    // empty leg prevents any inverse reaction.
    const double y = i == 0 ? 1. : i == 1 ? sqrt(2.) - 1. : 0.;
    for(int s = 0; s < 2; ++s) {
      M1_TEST_REQUIRE_CLOSE(
            out[s].N, input[s].N + y, 1.e-13, 0., "dilute pair number endpoint", 4865);
    }
  }
}

static void test_pair_private_input_validation(void) {
  const ghl_m1_neutrino_parameters params[2] = { { 0 }, { 0 } };
  const double lte[2] = { 1.0, 1.0 };
  const double eta_N[3] = { 0.1, 0.0, 0.0 }, eta_E[2][3] = { { 0 } };
  ghl_m1_neutrino_rates rates[2];
  make_pair_oracle_rates(rates, lte, lte, eta_N, eta_E);
  const ghl_m1_neutrino_current current[2]
        = { { .J = 0.0, .n_com = 1.0 }, { .J = 1.0, .n_com = 1.0 } };
  double forward[3];
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_pair_forward_factors(params, current, rates, forward),
        ghl_error_m1_invalid_state, "occupied pair current with zero comoving energy",
        4853);

  const ghl_m1_neutrino_current occupied[2]
        = { { .J = 1., .n_com = 1. }, { .J = 1., .n_com = 1. } };
  const double bad_equilibrium[] = { NAN, -1., 0. };
  for(int i = 0; i < 3; ++i) {
    rates[1].J_eq = bad_equilibrium[i];
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_pair_forward_factors(params, occupied, rates, forward),
          ghl_error_m1_invalid_state, "invalid partner equilibrium energy", 4853);
  }
  rates[1].dilute_lte = true;
  ghl_abort_if_error(ghl_m1_pair_forward_factors(params, occupied, rates, forward));
  M1_TEST_REQUIRE(forward[0] == 1., "dilute partner with vanishing LTE energy", 4853);
  rates[1].dilute_lte = false;
  rates[1].J_eq = lte[1];
  rates[0].pair_inverse = ghl_pair_inverse_off + 1;
  double extinction = -1.0;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_pair_energy_extinction(&rates[0], 1.0, 1.0, &extinction),
        ghl_error_m1_invalid_state, "unknown inverse channel in pair extinction", 4853);
  M1_TEST_REQUIRE(
        extinction == -1.0, "failed inverse selection published extinction", 4853);
  rates[0].dilute_lte = true;
  rates[0].pair_inverse = rates[0].dilute_pair_inverse = ghl_pair_inverse_off;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_pair_energy_extinction(&rates[0], 1., 1., &extinction),
        ghl_success, "disabled dilute inverse reaction", 4866);
  M1_TEST_REQUIRE(extinction == 0., "disabled inverse produced extinction", 4866);
  rates[0].inverse_energy = 1.;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_pair_energy_extinction(&rates[0], 1., 1., &extinction),
        ghl_error_m1_invalid_state, "nonzero disabled inverse coefficient", 4866);
  rates[0].inverse_annihilation = true;
  ghl_abort_if_error(ghl_m1_neutrino_pair_energy_extinction(rates, .5, 1., &extinction));
  M1_TEST_REQUIRE(extinction == .5, "independently enabled annihilation opacity", 4866);
  rates[0].spectral = (ghl_m1_neutrino_spectral_data){ .available = true,
                                                       .temperature_MeV = 1.,
                                                       .sign = 1 };
  ghl_abort_if_error(ghl_m1_validate_neutrino_rates(rates, NULL));
  rates[0].inverse_annihilation = false;
  extinction = 0.;
  rates[0].pair_inverse = rates[0].dilute_pair_inverse = rates[1].pair_inverse;
  for(int i = 0; i < 2; ++i) {
    rates[0].inverse_energy = i ? -1. : DBL_MAX;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_neutrino_pair_energy_extinction(&rates[0], 2., 1., &extinction),
          ghl_error_m1_invalid_state, "invalid dilute extinction product", 4866);
    M1_TEST_REQUIRE(extinction == 0., "failed dilute extinction changed output", 4866);
  }
}

static void test_collision_pair_consistency(void) {
  ghl_m1_neutrino_rates rates[3];
  for(int s = 0; s < 3; ++s) {
    make_rates((ghl_m1_neutrino_species_t)s, 0., 0., 0., 1., 1., 0., 0., &rates[s]);
    rates[s].spectral = (ghl_m1_neutrino_spectral_data){
      .available = true, .temperature_MeV = 1., .sign = rates[s].lepton_weight
    };
  }
  // With zero equilibrium density, equal emissivities can conceal a
  // difference between total and charged-current absorption.
  rates[0].n_eq = rates[0].J_eq = 0.;
  rates[0].kappa_a_N = 1.;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_validate_neutrino_rates(&rates[0], NULL), ghl_success,
        "zero equilibrium density", 4867);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_validate_collision_rates(rates),
        ghl_error_m1_microphysics_failure, "unpaired number absorption", 4867);
  rates[0].kappa_a_N_cc = 1.;
  rates[0].dilute_lte = true;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_validate_collision_rates(rates),
        ghl_error_m1_microphysics_failure, "mixed dilute policies", 4867);
  rates[1].dilute_lte = true;
  rates[0].inverse_number = 1.;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_validate_collision_rates(rates),
        ghl_error_m1_microphysics_failure, "unequal inverse rates", 4867);
  rates[1].inverse_number = 1.;
  for(int leg = 0; leg < 2; ++leg) {
    rates[0].annihilation_vacuum.unblocking[leg] = 1.;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_neutrino_validate_collision_rates(rates),
          ghl_error_m1_microphysics_failure, "unequal pair vacancy", 4867);
    rates[1].annihilation_vacuum.unblocking[leg] = 1.;
  }
  rates[0].annihilation_vacuum.energy_asymmetry = 0.5;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_validate_collision_rates(rates),
        ghl_error_m1_microphysics_failure, "unequal energy asymmetry", 4867);
  rates[1].annihilation_vacuum.energy_asymmetry = 0.5;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_validate_collision_rates(rates), ghl_success,
        "matching pair coefficients", 4867);
}

static void test_mixed_scattering_selection(const ghl_m1_parameters *params) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  const ghl_primitive_quantities rest = { .u0 = 1. };
  const ghl_m1_neutrino_parameters nu = { .transported_spectrum = true };
  ghl_m1_neutrino_rates rates;
  make_rates(ghl_m1_neutrino_nux, 0., 0., 1., 1., 1., 0., 0., &rates);
  rates.kappa_s_fixed = rates.kappa_s_energy_squared = 0.5;
  const ghl_m1_neutrino_state input = { .N = 1., .E = 1., .F = { 0.25 } };
  ghl_m1_neutrino_state out;
  ghl_m1_neutrino_exchange exchange;
  int admitted = -1;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_try_neutrino_explicit_thin_update(
              params, &nu, &metric, &rest, &rates, 0.1, 1., &input, &admitted, &out,
              &exchange),
        ghl_success, "mixed scattering thin selector", 4868);
  M1_TEST_REQUIRE(
        !admitted && !memcmp(&input, &out, sizeof input),
        "mixed scattering must defer the explicit step", 4868);
  require_zero_exchange(&exchange, "deferred mixed scattering", 4868);
  ghl_m1_neutrino_diagnostics nd = { 0 };
  ghl_m1_implicit_solve_diagnostics solve;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_implicit_homogeneous_update_with_number_policy(
              params, &nu, &metric, &rest, &rates, 0.1, 1., 0., &input, &out, &exchange,
              &solve, &nd),
        ghl_error_m1_invalid_state, "mixed scattering excludes thermalized projection",
        4868);
  require_zero_exchange(&exchange, "rejected mixed scattering projection", 4868);

  // A purely fixed opacity leaves the thin step available even when the
  // radiation spectrum is transported. At rest the flux decays by dt kappa_s.
  rates.kappa_s_fixed = rates.kappa_s;
  rates.kappa_s_energy_squared = 0.;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_try_neutrino_explicit_thin_update(
              params, &nu, &metric, &rest, &rates, 0.1, 1., &input, &admitted, &out,
              &exchange),
        ghl_success, "fixed scattering thin selector", 4868);
  M1_TEST_REQUIRE(
        admitted && out.N == input.N && out.E == input.E,
        "fixed scattering changed number or energy at rest", 4868);
  M1_TEST_REQUIRE_CLOSE(
        out.F[0], 0.9 * input.F[0], 1.e-13, 0., "fixed scattering explicit flux", 4868);
}

static void test_pair_number_rate_sum_overflow(const ghl_m1_parameters *m1_params) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  const ghl_primitive_quantities rest = { .u0 = 1.0 };
  const ghl_m1_neutrino_parameters params[2] = { { 0 }, { 0 } };
  const ghl_m1_neutrino_state equilibrium[2]
        = { { .E = 1.0, .N = 1.0 }, { .E = 1.0, .N = 1.0 } };
  const double lte[2] = { 1.0, 1.0 };
  const double no_energy_sources[2][3] = { { 0 } };
  const double number_rates[2][3] = { { 0.0, 0.5 * DBL_MAX, 0.75 * DBL_MAX },
                                      { 0.75 * DBL_MAX, 0.5 * DBL_MAX, 0.0 } };
  for(int annihilation = 0; annihilation < 2; ++annihilation) {
    ghl_m1_neutrino_rates rates[2];
    make_pair_oracle_rates(
          rates, lte, lte, number_rates[annihilation], no_energy_sources);
    ghl_m1_neutrino_state result[2];
    ghl_m1_neutrino_exchange exchange[2];
    ghl_m1_neutrino_source_diagnostics diagnostics[2];
    ghl_m1_neutrino_diagnostics nd[2] = { { 0 }, { 0 } };
    // With forward annihilation the stiff limit has N^2 = 1.25/0.5.
    // The all-reciprocal overflow case checks rollback.
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_solve_neutrino_pair_source_update(
                m1_params, params, &metric, &rest, rates, equilibrium, equilibrium, 1.0,
                1.0, result, exchange, diagnostics, nd),
          annihilation ? ghl_success : ghl_error_m1_microphysics_failure,
          "overflowing pair number rate sum", annihilation);
    for(int s = 0; s < 2; ++s) {
      M1_TEST_REQUIRE_CLOSE(
            result[s].N, annihilation ? sqrt(2.5) : 1., 16.0 * DBL_EPSILON, 0.0,
            "pair number endpoint at rate-sum overflow", annihilation);
      M1_TEST_REQUIRE(
            result[s].E == 1.0 && exchange[s].dL_rad_cc == 0.0,
            "number-only pair update changed energy or lepton exchange", annihilation);
    }
  }
}

static void test_pair_number_subnormal_coefficients(const ghl_m1_parameters *m1_params) {
#if FLT_RADIX == 2 && DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  const ghl_primitive_quantities rest = { .u0 = 1.0 };
  const ghl_m1_neutrino_parameters params[2] = { { 0 }, { 0 } };
  const double mean[2] = { 1.0, 1.0 };
  const double no_energy_sources[2][3] = { { 0 } };
  const struct {
    double n_eq, n_initial, plasmon, dt, expected, annihilation;
  } cases[] = { { 1.0, 0.0, 0x1p-1023, 0x1p1023, 2.0 / (1.0 + sqrt(5.0)), 0.0 },
                { 1.0, 0.0, 1.0, 0x1p-1023, 0x1p-1023, 0.0 },
                { 0x1p-512, 0.0, 1.0, 1.0, 0x1p-512, 0.0 },
                { 1.0, 0x1p511, 0.5, 0x1p1023, 1.0, 0.0 },
                { 0x1p-511, 0.5, 1.0, 1.0, sqrt(1.5 * DBL_MIN), 0.0 },
                { 0x1p-511, 0x1p-32, 1.0, 1.0, 0x1p-511 * sqrt(1.0 + 0x1p-32), 0.0 },
                { 0x1p-511, 0x1p-32, 1.0, 0x1p64, 0x1p-511, 0.0 },
                { 1.0, 0.0, 0x1p-1023, 1.0, 1.0, 1.0 },
                { 0x1p-512, 0.0, 1.0, 1.0, sqrt(2.0) * 0x1p-512, 1.0 },
                { 1.0, 0.0, 0.0, 0x1p1023, 1.0, 0x1p-1023 },
                { 1.0, 0.0, 0x1p-1023, 0x1p1023, sqrt(2.0) * 0x1p511, 1.0 },
                { 1.0, 0.0, 1.0, 0x1p-1023, DBL_MIN, 1.0 },
                { 1.0, 0.0, 0x1p-1023, 0x1p-1023, 0x1p-1023, 1.0 },
                { 0x1p-600, 0.0, 1.0, 1.0, sqrt(2.0) * 0x1p-600, 1.0 },
                { 1.e200, 0.0, 1.0, 1.0, 2.0, 1.0 },
                { 1.0, 0.0, 1.e200, 1.e200, sqrt(2.0), 1.e200 } };
  /*
   * With equal populations and inverse plasmon decay,
   * y^2 + (D/H)y = D(q/plasmon + n_initial/H), where q is the total
   * number emissivity, D = n_eq^2, and H = dt*plasmon.
   * With only forward annihilation the gain is dt*annihilation.
   */
  for(size_t i = 0; i < sizeof cases / sizeof cases[0]; ++i) {
    const double n_eq[2] = { cases[i].n_eq, cases[i].n_eq };
    const double number_rates[3] = { cases[i].annihilation, cases[i].plasmon, 0.0 };
    ghl_m1_neutrino_rates rates[2];
    make_pair_oracle_rates(rates, n_eq, mean, number_rates, no_energy_sources);
    const ghl_m1_neutrino_state initial[2] = { { .E = 1.0, .N = cases[i].n_initial },
                                               { .E = 1.0, .N = cases[i].n_initial } };
    ghl_m1_neutrino_state result[2];
    ghl_m1_neutrino_exchange exchange[2];
    ghl_m1_neutrino_source_diagnostics diagnostics[2];
    ghl_m1_neutrino_diagnostics nd[2] = { { 0 }, { 0 } };
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_solve_neutrino_pair_source_update(
                m1_params, params, &metric, &rest, rates, initial, initial, cases[i].dt,
                1.0, result, exchange, diagnostics, nd),
          ghl_success, "pair update with subnormal number coefficient", (int)i);
    for(int s = 0; s < 2; ++s) {
      M1_TEST_REQUIRE_CLOSE(
            result[s].N, cases[i].expected, 32.0 * DBL_EPSILON, 0.0,
            "subnormal coefficient pair number root", (int)i);
      M1_TEST_REQUIRE(
            result[s].E == initial[s].E && exchange[s].dL_rad_cc == 0.0,
            "number-only pair update changed energy or lepton exchange", (int)i);
    }
  }
  // The LTE number product is the smallest positive double. A population
  // difference of four puts the smaller quadratic root below binary64.
  const double dilute_lte[2] = { 0x1p-537, 0x1p-537 };
  const double emission[3] = { 0.0, 1.0, 0.0 };
  ghl_m1_neutrino_rates rates[2];
  make_pair_oracle_rates(rates, dilute_lte, mean, emission, no_energy_sources);
  const ghl_m1_neutrino_state unequal[2] = { { .E = 1.0 }, { .E = 1.0, .N = 4.0 } };
  ghl_m1_neutrino_state result[2];
  ghl_m1_neutrino_exchange exchange[2];
  ghl_m1_neutrino_source_diagnostics diagnostics[2];
  ghl_m1_neutrino_diagnostics nd[2] = { { 0 }, { 0 } };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, params, &metric, &rest, rates, unequal, unequal, 1.0, 1.0,
              result, exchange, diagnostics, nd),
        ghl_error_m1_implicit_terminal_fallback, "pair number root below binary64 range",
        4850);
  for(int s = 0; s < 2; ++s) {
    M1_TEST_REQUIRE(
          diagnostics[s].terminal_no_update
                && memcmp(&result[s], &unequal[s], sizeof result[s]) == 0,
          "underflowing pair number root changed the input state", 4850);
    require_zero_exchange(&exchange[s], "pair number root underflow exchange", 4850);
  }

  // A large forward annihilation rate raises the smaller root while the
  // plasmon coefficient alone sets the inverse reaction. Adding the
  // smaller root to the initial number difference overflows.
  const double dense_lte[2] = { 1.e154, 1.e154 };
  const double large_emission[3] = { DBL_MAX / 2.0, 1.0, 0.0 };
  const ghl_m1_neutrino_state large_difference[2]
        = { { .E = 1.0 }, { .E = 1.0, .N = DBL_MAX } };
  make_pair_oracle_rates(rates, dense_lte, mean, large_emission, no_energy_sources);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, params, &metric, &rest, rates, large_difference,
              large_difference, 1.0, 1.0, result, exchange, diagnostics, nd),
        ghl_error_m1_implicit_terminal_fallback, "larger pair endpoint overflow", 4850);
  for(int s = 0; s < 2; ++s) {
    M1_TEST_REQUIRE(
          diagnostics[s].terminal_no_update
                && memcmp(&result[s], &large_difference[s], sizeof result[s]) == 0,
          "overflowing larger pair endpoint changed the input state", 4850);
    require_zero_exchange(&exchange[s], "larger pair endpoint overflow exchange", 4850);
  }

  // Even at dt/16 the forward gain is above DBL_MAX. Inverse plasmon
  // decay at this rate cannot bring the equal-population root into range.
  const double overflow_emission[][3]
        = { { DBL_MAX / 2.0, 0.0, 0.0 }, { DBL_MAX / 2.0, 0.03125, 0.0 } };
  const ghl_m1_neutrino_state empty[2] = { { .E = 1.0 }, { .E = 1.0 } };
  for(size_t i = 0; i < sizeof overflow_emission / sizeof overflow_emission[0]; ++i) {
    make_pair_oracle_rates(
          rates, dense_lte, mean, overflow_emission[i], no_energy_sources);
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_solve_neutrino_pair_source_update(
                m1_params, params, &metric, &rest, rates, empty, empty, 256.0, 1.0,
                result, exchange, diagnostics, nd),
          ghl_error_m1_implicit_terminal_fallback, "pair endpoint above DBL_MAX", 4850);
    for(int s = 0; s < 2; ++s) {
      M1_TEST_REQUIRE(
            diagnostics[s].terminal_no_update
                  && memcmp(&result[s], &empty[s], sizeof result[s]) == 0,
            "overflowing pair endpoint changed the input state", 4850);
      require_zero_exchange(&exchange[s], "pair endpoint overflow exchange", 4850);
    }
  }
#else
  (void)m1_params;
#endif
}

static void test_pair_scaled_opacity_fallback(const ghl_m1_parameters *m1_params) {
  /*
   * Zero pair number emissivity leaves both number endpoints unchanged.
   * For nue, eta_E_pair/J_eq = 2^-67; multiplying the anti-nue occupancy
   * 2^-1074 rounds to zero before division by its n_eq = DBL_MIN.
   * The scaled quotient remains representable at 2^-119.
   */
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_parameters nu_params[2];
  ghl_m1_neutrino_rates rates[2];
  for(int species = 0; species < 2; ++species) {
    make_neutrino_parameters(&nu_params[species]);
    make_rates(
          species == 0 ? ghl_m1_neutrino_nue : ghl_m1_neutrino_anue, 0.0, 0.0, 0.0,
          species == 0 ? 1.0 : DBL_MIN, 1.0, 0.0, 0.0, &rates[species]);
    rates[species].eta_E_pair[ghl_m1_neutrino_pair_process_plasmon]
          = species == 0 ? 0x1p-67 : 0.0;
    nu_params[species].N_floor = 0.0;
  }
  const double partner_n = 0x1p-1074;
  const ghl_m1_neutrino_state state[2]
        = { { .N = 1.0, .E = 1.0 }, { .N = partner_n, .E = 1.0 } };
  ghl_m1_neutrino_state output[2];
  ghl_m1_neutrino_exchange exchange[2];
  ghl_m1_neutrino_source_diagnostics diagnostics[2];
  ghl_m1_neutrino_diagnostics nd[2] = { { 0 } };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, nu_params, &metric, &prims, rates, state, state, 0.25, 1.0,
              output, exchange, diagnostics, nd),
        ghl_success, "scaled pair effective-opacity fallback", 4846);
  M1_TEST_REQUIRE(
        output[0].N == state[0].N && output[1].N == state[1].N,
        "zero pair emissivity changed number endpoints", 4846);
  M1_TEST_REQUIRE(
        !diagnostics[0].terminal_no_update && !diagnostics[1].terminal_no_update,
        "scaled pair opacity fallback published terminal no-update", 4846);
  for(int species = 0; species < 2; ++species) {
    require_state_finite_and_admissible(
          m1_params, &nu_params[species], &metric, &output[species], 4846);
    M1_TEST_REQUIRE(
          nd[species].source_failures == 0,
          "scaled pair opacity fallback did not converge cleanly", 4846);
  }
}

static void test_pair_vacancy_step(const ghl_m1_parameters *m1_params, bool use_bound) {
  const int case_index = 4833;
  ghl_metric_quantities metric;
  ghl_initialize_metric(1., 0., 0., 0., 1., 0., 0., 1., 0., 1., &metric);
  const ghl_primitive_quantities prims = { .rho = 1.0 };
  ghl_m1_neutrino_parameters params[2];
  ghl_m1_neutrino_rates rates[2];
  for(int s = 0; s < 2; ++s) {
    make_neutrino_parameters(&params[s]);
    make_rates((ghl_m1_neutrino_species_t)s, 0., 0., 0., 1., 2., 0., 0., &rates[s]);
    rates[s].eta_N_pair[0] = .1;
    rates[s].eta_E_pair[0] = .2;
    rates[s].annihilation_vacuum
          = (ghl_nrpyleakage_pair_vacuum){ .unblocking = { .25, .5 },
                                           .energy_asymmetry = .2 };
  }
  params[0].pair_max_occupation = use_bound ? .01 : 0.;
  const ghl_m1_neutrino_state state[2]
        = { { .N = .25, .E = 1. }, { .N = .25, .E = 1. } };
  ghl_m1_neutrino_state output[2];
  ghl_m1_neutrino_exchange exchange[2];
  ghl_m1_neutrino_source_diagnostics diagnostics[2];
  ghl_m1_neutrino_diagnostics nd[2] = { { 0 } };
  const double dt = .1;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, params, &metric, &prims, rates, state, state, dt, 1., output,
              exchange, diagnostics, nd),
        ghl_success, "forward vacancy pair step", case_index);

  // When supplied, the bound guarantees at least 99% vacancy on the first leg.
  const double first_gain = use_bound ? .99 * 1.25 : 1. + .75 * .25;
  const double forward = first_gain * (1. + .75 * .5);
  M1_TEST_REQUIRE_CLOSE(
        output[0].N, output[1].N, 0., 0., "shared pair number", case_index);
  M1_TEST_REQUIRE_CLOSE(
        output[0].N, .25 + dt * .1 * forward, 1.e-12, 1.e-14,
        "vacuum factor in pair number step", case_index);
  const double split = .75 * .75 * .2;
  for(int s = 0; s < 2; ++s) {
    const double gain = .2 * forward * (1. + (s == 0 ? split : -split));
    M1_TEST_REQUIRE_CLOSE(
          output[s].E, 1. + dt * gain, 1.e-10, 1.e-13,
          "forward energy gain in pair step", case_index);
  }
}

static void test_pair_scaled_energy_step(const ghl_m1_parameters *m1_params) {
  ghl_metric_quantities metric;
  ghl_initialize_metric(1., 0., 0., 0., 1., 0., 0., 1., 0., 1., &metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_parameters nu[2];
  ghl_m1_neutrino_rates rates[2];
  for(int s = 0; s < 2; ++s) {
    make_neutrino_parameters(&nu[s]);
    nu[s].N_floor = 0.;
    make_rates((ghl_m1_neutrino_species_t)s, 0., 0., 0., 1., 1., 0., 0., &rates[s]);
  }
  rates[0].eta_E_pair[ghl_m1_neutrino_pair_process_plasmon] = 0x1p1023;
  rates[0].eta_E_pair[ghl_m1_neutrino_pair_process_bremsstrahlung] = 0x1p1023;
  const ghl_m1_neutrino_state state[2]
        = { { .E = 1., .N = 1. }, { .E = 1., .N = 0x1p-20 } };
  ghl_m1_neutrino_state out[2];
  ghl_m1_neutrino_exchange exchange[2];
  ghl_m1_neutrino_source_diagnostics diagnostics[2];
  ghl_m1_neutrino_diagnostics nd[2] = { { 0 } };
  // Two energy emissivities sum to 2^1024. Multiplying by dt gives
  // emission of 2 and absorption of 2 * N_anue at the endpoint.
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, nu, &metric, &prims, rates, state, state, 0x1p-1023, 1., out,
              exchange, diagnostics, nd),
        ghl_success, "scaled pair energy step", 4847);
  M1_TEST_REQUIRE_CLOSE(
        out[0].E, 3. / (1. + 0x1p-19), 1.e-12, 0., "pair energy balance", 4847);
  M1_TEST_REQUIRE(
        out[0].N == state[0].N && out[1].N == state[1].N && out[1].E == state[1].E,
        "energy-only pair step changed other moments", 4847);

  rates[0].eta_E_pair[ghl_m1_neutrino_pair_process_pair] = -1.;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, nu, &metric, &prims, rates, state, state, 0., 1., out, exchange,
              diagnostics, nd),
        ghl_error_m1_microphysics_failure,
        "zero duration with negative forward annihilation emissivity", 4848);
  for(int s = 0; s < 2; ++s) {
    M1_TEST_REQUIRE(
          out[s].E == state[s].E && out[s].N == state[s].N,
          "invalid pair rate changed radiation moments", 4848);
    require_zero_exchange(&exchange[s], "invalid pair rate exchange", 4848);
  }

  const double emissivity = 0.75 * DBL_MAX;
  const struct {
    double energy, dt;
  } predictor_overflow[] = {
    { emissivity, 1.0 }, /* E + dt*eta */
    { emissivity, 2.0 }, /* dt*eta */
    { 0.75, 2.0 }        /* 1 + dt*kappa */
  };
  for(size_t i = 0; i < sizeof predictor_overflow / sizeof predictor_overflow[0]; ++i) {
    const double energy = predictor_overflow[i].energy;
    const ghl_m1_neutrino_state equilibrium[2]
          = { { .E = energy, .N = 1.0 }, { .E = energy, .N = 1.0 } };
    for(int s = 0; s < 2; ++s) {
      make_rates(
            (ghl_m1_neutrino_species_t)s, 0.0, 0.0, 0.0, 1.0, energy, 0.0, 0.0,
            &rates[s]);
      rates[s].eta_E_pair[ghl_m1_neutrino_pair_process_plasmon] = emissivity;
    }
    // The predictor can overflow while the original Newton starting state
    // already balances the finite emission and absorption terms.
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_solve_neutrino_pair_source_update(
                m1_params, nu, &metric, &prims, rates, equilibrium, equilibrium,
                predictor_overflow[i].dt, 1.0, out, exchange, diagnostics, nd),
          ghl_success, "Newton fallback after pair predictor overflow", 4849);
    for(int s = 0; s < 2; ++s) {
      M1_TEST_REQUIRE(
            out[s].E == energy && out[s].N == 1.0,
            "overflowing pair predictor changed LTE moments", 4849);
      require_zero_exchange(&exchange[s], "pair predictor overflow exchange", 4849);
    }
  }
}

static void test_pair_zero_partner_occupancy(const ghl_m1_parameters *m1_params) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_parameters nu_params[2];
  ghl_m1_neutrino_rates rates[2];
  for(int species = 0; species < 2; ++species) {
    make_neutrino_parameters(&nu_params[species]);
    make_rates(
          species == 0 ? ghl_m1_neutrino_nue : ghl_m1_neutrino_anue, 0.0, 0.0, 0.0, 1.0,
          1.0, 0.0, 0.1, &rates[species]);
  }
  nu_params[1].N_floor = 0.0;
  const ghl_m1_neutrino_state input[2]
        = { { .N = 1.0, .E = 1.0 }, { .N = 0.0, .E = 1.0 } };
  ghl_m1_neutrino_state output[2];
  ghl_m1_neutrino_exchange exchange[2];
  ghl_m1_neutrino_source_diagnostics diagnostics[2];
  ghl_m1_neutrino_diagnostics nd[2] = { { 0 }, { 0 } };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, nu_params, &metric, &prims, rates, input, input, 0.1, 1.0,
              output, exchange, diagnostics, nd),
        ghl_success, "pair emission with empty partner", 4832);
  M1_TEST_REQUIRE(
        output[0].N == input[0].N && output[1].N == 0.0 && output[0].E > input[0].E
              && output[1].E >= m1_params->E_floor,
        "empty pair partner did not retain its number and emission", 4832);
  for(int species = 0; species < 2; ++species) {
    require_state_finite_and_admissible(
          m1_params, &nu_params[species], &metric, &output[species], 4832);
  }
}

static void test_pair_quadratic_range_rejection(void) {
  ghl_m1_parameters params;
  ghl_abort_if_error(ghl_m1_initialize_with_newton_tolerances(
        1.0e-10, 1.0e-30, 1.0e-6, 1.0e-6, 1.0e-8, 40, 1.0e-10, 1.0e-12, &params));
  const struct {
    double q, n_eq, N, dt;
  } cases[] = {
    { DBL_MIN, 1.0, 1.0, DBL_MIN }, /* H underflows. */
    { 1.0, DBL_MIN, 1.0, 1.0 },     /* D underflows. */
    { 1.0, 1.0, 1.0, 1.0e-310 },    /* D/H and B overflow. */
    { 1.0, 1.0e100, 1.0e200, 1.0 }  /* C overflows while B is finite. */
  };
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_primitive_quantities prims = { .rho = 1.0, .u0 = 1.0 };
  for(size_t c = 0; c < sizeof(cases) / sizeof(cases[0]); ++c) {
    // The plasmon number reaction obeys the occupancy-product quadratic.
    ghl_m1_neutrino_parameters nu[2] = { { 0 } };
    ghl_m1_neutrino_rates rates[2];
    ghl_m1_neutrino_state input[2], output[2];
    ghl_m1_neutrino_exchange exchange[2];
    ghl_m1_neutrino_source_diagnostics diagnostics[2];
    ghl_m1_neutrino_diagnostics nd[2] = { { 0 }, { 0 } };
    for(int s = 0; s < 2; ++s) {
      rates[s] = (ghl_m1_neutrino_rates){ .species = s == 0 ? ghl_m1_neutrino_nue
                                                            : ghl_m1_neutrino_anue,
                                          .lepton_weight = s == 0 ? 1.0 : -1.0,
                                          .mean_energy = 1.0,
                                          .n_eq = cases[c].n_eq,
                                          .J_eq = cases[c].n_eq };
      rates[s].eta_N_pair[ghl_m1_neutrino_pair_process_plasmon] = cases[c].q;
      M1_TEST_REQUIRE_ERROR(
            ghl_m1_validate_neutrino_rates(&rates[s], NULL), ghl_success,
            "range-test pair rates", 790 + (int)c);
      input[s] = (ghl_m1_neutrino_state){ .E = 1.0, .N = cases[c].N };
    }
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_solve_neutrino_pair_source_update(
                &params, nu, &metric, &prims, rates, input, input, cases[c].dt, 1.0,
                output, exchange, diagnostics, nd),
          c < 2 ? ghl_error_m1_implicit_terminal_fallback : ghl_success,
          "pair quadratic range handling", 790 + (int)c);
    for(int s = 0; s < 2; ++s) {
      if(c >= 2) {
        const double expected = c == 2 ? 1.0 : 1.0e200 * (2.0 / (1.0 + sqrt(5.0)));
        M1_TEST_REQUIRE_CLOSE(
              output[s].N, expected, 2.0e-14, 0.0, "scaled pair quadratic endpoint",
              790 + (int)c);
        M1_TEST_REQUIRE(
              !diagnostics[s].terminal_no_update && nd[s].source_terminal_fallbacks == 0,
              "scaled pair quadratic fallback", 790 + (int)c);
        continue;
      }
      M1_TEST_REQUIRE(
            memcmp(&output[s], &input[s], sizeof(input[s])) == 0,
            "range rejection changed state", 790 + (int)c);
      M1_TEST_REQUIRE(
            diagnostics[s].terminal_no_update
                  && diagnostics[s].path
                           == ghl_m1_neutrino_source_path_terminal_no_update
                  && nd[s].source_terminal_fallbacks == 1,
            "range rejection lost terminal diagnostics", 790 + (int)c);
      M1_TEST_REQUIRE(
            exchange[s].dN_rad_total == 0.0 && exchange[s].dL_rad_cc == 0.0
                  && exchange[s].dE_rad == 0.0 && exchange[s].dTau_matter == 0.0
                  && exchange[s].dYe_matter == 0.0,
            "range rejection published exchange", 790 + (int)c);
      for(int i = 0; i < 3; ++i) {
        M1_TEST_REQUIRE(
              exchange[s].dF_rad[i] == 0.0 && exchange[s].dS_matter[i] == 0.0,
              "range rejection published momentum", 790 + (int)c);
      }
    }
  }
}

static void test_projected_number_range_rejection(void) {
  const ghl_m1_neutrino_parameters params = { .Gamma_N_floor = DBL_MIN * 0.5 };
  const ghl_m1_neutrino_rates rates
        = { .species = ghl_m1_neutrino_nux, .mean_energy = DBL_MIN };
  const ghl_m1_neutrino_state input = { .N = 1.0 };
  const ghl_m1_neutrino_current current = { .Gamma_N = 1.0, .J = DBL_MAX };
  double N = -7.0;
  bool projected = false;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_validate_neutrino_rates(&rates, NULL), ghl_success,
        "projection overflow rates", 794);
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_neutrino_update_endpoint_number_with_policy(
              &params, &rates, 1.0, 1.0, 0.0, &input, &current, &N, &projected),
        ghl_error_m1_invalid_state, "projected quotient overflow", 794);
  M1_TEST_REQUIRE(N == -7.0 && !projected, "failed projection modified outputs", 794);
  const struct {
    double gamma, J, mean, expected;
  } representable[] = { { DBL_MAX, 2.0, DBL_MAX, 2.0 },
                        { DBL_MIN, DBL_MIN, DBL_MIN, DBL_MIN },
                        { 1.0, 0.0, 1.0, 0.0 } };
  for(size_t c = 0; c < sizeof(representable) / sizeof(representable[0]); ++c) {
    const ghl_m1_neutrino_rates r
          = { .species = ghl_m1_neutrino_nux, .mean_energy = representable[c].mean };
    const ghl_m1_neutrino_current endpoint
          = { .Gamma_N = representable[c].gamma, .J = representable[c].J };
    N = -7.0;
    projected = false;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_validate_neutrino_rates(&r, NULL), ghl_success,
          "representable projection rates", 795 + (int)c);
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_neutrino_update_endpoint_number_with_policy(
                &params, &r, 1.0, 1.0, 0.0, &input, &endpoint, &N, &projected),
          ghl_success, "representable scaled projection", 795 + (int)c);
    M1_TEST_REQUIRE(
          N == representable[c].expected && projected,
          "scaled projection lost finite endpoint", 795 + (int)c);
  }
}

void check_pair_limits(const ghl_m1_parameters *m1_params) {
  test_pair_quadratic_range_rejection();
  test_projected_number_range_rejection();
  test_pair_effective_rate_failure_contracts(m1_params);
  test_pair_number_endpoint_failures(m1_params);
  test_collision_pair_consistency();
  test_mixed_scattering_selection(m1_params);
  test_pair_log_vacancy();
  test_dilute_pair_update(*m1_params);
  test_pair_private_input_validation();
  test_pair_number_rate_sum_overflow(m1_params);
  test_pair_number_subnormal_coefficients(m1_params);
  test_pair_scaled_opacity_fallback(m1_params);
  test_pair_scaled_energy_step(m1_params);
  test_pair_zero_partner_occupancy(m1_params);
  test_pair_vacancy_step(m1_params, false);
  test_pair_vacancy_step(m1_params, true);
}
