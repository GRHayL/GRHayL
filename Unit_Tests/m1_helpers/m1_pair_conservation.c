#include "../../GRHayL/Radiation/ghl_m1_utils.h"
#include "m1_source_checks.h"

#include <float.h>
#include <math.h>
#include <string.h>

static void test_pair_source_conservation(
      const ghl_m1_parameters *restrict m1_params,
      m1_test_rng *restrict rng) {
  for(int case_index = 0; case_index < PAIR_RANDOM_CASES; ++case_index) {
    ghl_metric_quantities metric;
    make_metric(rng, m1_test_rng_between(rng, 0.75, 1.25), &metric);
    ghl_primitive_quantities prims;
    make_primitives(&prims);
    ghl_m1_neutrino_parameters nu_params[2];
    make_neutrino_parameters(&nu_params[0]);
    make_neutrino_parameters(&nu_params[1]);
    ghl_m1_neutrino_rates active_rates[2], base_rates[2];
    make_rates(
          ghl_m1_neutrino_nue, 0.08, 0.12, 0.10, 1.0, 2.0, 0.02, 0.03, &active_rates[0]);
    make_rates(
          ghl_m1_neutrino_anue, 0.08, 0.12, 0.10, 1.0, 2.1, 0.02, 0.04,
          &active_rates[1]);
    base_rates[0] = active_rates[0];
    base_rates[1] = active_rates[1];
    for(int species = 0; species < 2; ++species) {
      for(int process = 0; process < ghl_m1_neutrino_pair_process_count; ++process) {
        base_rates[species].eta_N_pair[process] = 0.0;
        base_rates[species].eta_E_pair[process] = 0.0;
      }
    }

    ghl_m1_neutrino_state state_input[2], state_transport[2];
    for(int species = 0; species < 2; ++species) {
      make_state(rng, &metric, &state_transport[species]);
      state_input[species] = state_transport[species];
      state_input[species].E *= 0.8;
      state_input[species].N *= 1.1;
      for(int i = 0; i < 3; ++i) {
        state_input[species].F[i] *= 0.8;
      }
    }
    ghl_m1_neutrino_state active_out[2], base_out[2];
    ghl_m1_neutrino_exchange active_exchange[2], base_exchange[2];
    ghl_m1_neutrino_source_diagnostics active_diag[2], base_diag[2];
    ghl_m1_neutrino_diagnostics active_nd[2], base_nd[2];
    for(int species = 0; species < 2; ++species) {
      ghl_m1_neutrino_diagnostics_initialize(&active_nd[species]);
      ghl_m1_neutrino_diagnostics_initialize(&base_nd[species]);
    }
    ghl_error_codes_t error = ghl_m1_solve_neutrino_pair_source_update(
          m1_params, nu_params, &metric, &prims, active_rates, state_input,
          state_transport, 0.25, 3.0, active_out, active_exchange, active_diag,
          active_nd);
    M1_TEST_REQUIRE_ERROR(error, ghl_success, "active pair source update", case_index);
    error = ghl_m1_solve_neutrino_pair_source_update(
          m1_params, nu_params, &metric, &prims, base_rates, state_input,
          state_transport, 0.25, 3.0, base_out, base_exchange, base_diag, base_nd);
    M1_TEST_REQUIRE_ERROR(error, ghl_success, "base pair source update", case_index);

    const double pair_delta_nue = active_out[0].N - base_out[0].N;
    const double pair_delta_anue = active_out[1].N - base_out[1].N;
    M1_TEST_REQUIRE_CLOSE(
          pair_delta_nue, pair_delta_anue, 2.0e-9, 2.0e-12,
          "shared pair number increment", case_index);
    for(int species = 0; species < 2; ++species) {
      require_state_finite_and_admissible(
            m1_params, &nu_params[species], &metric, &active_out[species],
            2000 + case_index);
      require_exchange_contract(
            &state_transport[species], &active_out[species], &active_exchange[species],
            &metric, 3.0, 2000 + case_index);
      M1_TEST_REQUIRE_CLOSE(
            active_exchange[species].dYe_matter, base_exchange[species].dYe_matter,
            2.0e-9, 2.0e-12, "pair-independent electron-fraction exchange",
            2000 + case_index);
      M1_TEST_REQUIRE_CLOSE(
            active_exchange[species].dL_rad_cc, base_exchange[species].dL_rad_cc, 2.0e-9,
            2.0e-12, "pair-independent charged-current exchange", 2000 + case_index);
      M1_TEST_REQUIRE(
            active_nd[species].source_converged == base_nd[species].source_converged + 1,
            "active pair did not add one E/F convergence", 2000 + case_index);
    }
  }
}

static void
test_pair_effective_opacity_overflow(const ghl_m1_parameters *restrict m1_params) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_parameters nu_params[2];
  ghl_m1_neutrino_rates rates[2];
  const ghl_m1_neutrino_state state[2]
        = { { .N = 1.0, .E = 1.0 }, { .N = 1.0, .E = 1.0 } };
  for(int species = 0; species < 2; ++species) {
    make_neutrino_parameters(&nu_params[species]);
    make_rates(
          species == 0 ? ghl_m1_neutrino_nue : ghl_m1_neutrino_anue, 0.0, 0.0, 0.0,
          DBL_MIN, 1.0, 0.0, 1.0, &rates[species]);
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_validate_neutrino_rates(&rates[species], NULL), ghl_success,
          "pair effective-opacity overflow input rates", 2101);
  }
  ghl_m1_neutrino_state output[2];
  ghl_m1_neutrino_exchange exchange[2];
  ghl_m1_neutrino_source_diagnostics diagnostics[2];
  ghl_m1_neutrino_diagnostics nd[2] = { { 0 }, { 0 } };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, nu_params, &metric, &prims, rates, state, state, 1.0, 1.0,
              output, exchange, diagnostics, nd),
        ghl_error_m1_invalid_state, "unrepresentable pair effective opacity", 2101);
  for(int species = 0; species < 2; ++species) {
    M1_TEST_REQUIRE(
          memcmp(&output[species], &state[species], sizeof(output[species])) == 0
                && diagnostics[species].path == ghl_m1_neutrino_source_path_hard_failure
                && nd[species].source_failures == 1,
          "pair effective-opacity failure was not transactional", 2101);
    require_zero_exchange(
          &exchange[species], "pair effective-opacity overflow exchange", 2101);
  }

  // The direct effective opacity can also overflow before the scaled
  // fallback, which then succeeds with a representable quotient.
  for(int species = 0; species < 2; ++species) {
    make_neutrino_parameters(&nu_params[species]);
    make_rates(
          species == 0 ? ghl_m1_neutrino_nue : ghl_m1_neutrino_anue, 0.0, 0.0, 0.0, 1.0,
          1.0, 0.0, DBL_MAX, &rates[species]);
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_validate_neutrino_rates(&rates[species], NULL), ghl_success,
          "pair effective-opacity scaled-fallback input rates", 2102);
  }
  for(int species = 0; species < 2; ++species) {
    nd[species] = (ghl_m1_neutrino_diagnostics){ 0 };
  }
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, nu_params, &metric, &prims, rates, state, state, 1.0, 1.0,
              output, exchange, diagnostics, nd),
        ghl_error_m1_invalid_state, "overflowing pair effective opacity fallback", 2102);
  for(int species = 0; species < 2; ++species) {
    M1_TEST_REQUIRE(
          memcmp(&output[species], &state[species], sizeof(output[species])) == 0
                && nd[species].source_failures == 1,
          "pair scaled-opacity failure was not transactional", 2102);
    require_zero_exchange(&exchange[species], "pair scaled-opacity exchange", 2102);
  }

  // A subnormal-tiny energy emissivity over an enormous equilibrium energy
  // sends the direct quotient to zero and the scaled quotient below the
  // representable range. Restore both input states and clear both exchanges.
  for(int species = 0; species < 2; ++species) {
    make_neutrino_parameters(&nu_params[species]);
    make_rates(
          species == 0 ? ghl_m1_neutrino_nue : ghl_m1_neutrino_anue, 0.0, 0.0, 0.0,
          DBL_MAX, 1.0, 0.0, nextafter(0.0, 1.0), &rates[species]);
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_validate_neutrino_rates(&rates[species], NULL), ghl_success,
          "pair effective-opacity underflow input rates", 2103);
  }
  for(int species = 0; species < 2; ++species) {
    nd[species] = (ghl_m1_neutrino_diagnostics){ 0 };
  }
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, nu_params, &metric, &prims, rates, state, state, 1.0, 1.0,
              output, exchange, diagnostics, nd),
        ghl_error_m1_invalid_state, "underflowed pair effective opacity", 2103);
  for(int species = 0; species < 2; ++species) {
    M1_TEST_REQUIRE(
          memcmp(&output[species], &state[species], sizeof(output[species])) == 0
                && nd[species].source_failures == 1,
          "pair underflow-opacity failure was not transactional", 2103);
    require_zero_exchange(&exchange[species], "pair underflow-opacity exchange", 2103);
  }
}

/*
 * Analytic solution for pair reactions alone.  With a flat metric and
 * zero fluid velocity, Gamma_N=1 and the model in PAIR_SOURCE_MODEL reduces
 * to
 *
 *   d = h [q - absorption * (N_e+d)(N_a+d)/(n_eq_e n_eq_a)]
 *
 * for the shared number increment.  The E/F equations are then scalar
 * backward-Euler updates with
 *   kappa_s = weighted_eta_E,s/J_eq,s * (N_partner+d)/n_eq,partner.
 * Compute this independently of the GRHayL source and closure functions.
 */
static double pair_oracle_number_root(
      const double h,
      const double q,
      const double absorption,
      const double N_e,
      const double N_a,
      const double n_eq_e,
      const double n_eq_a) {
  const long double H = (long double)h * absorption;
  const long double D = (long double)n_eq_e * (long double)n_eq_a;
  const long double B = D / H + (long double)N_e + (long double)N_a;
  // Preserve an exact zero at equilibrium even when multiply-add is fused.
  const long double delta_e = (long double)N_e - (long double)n_eq_e;
  const long double delta_a = (long double)N_a - (long double)n_eq_a;
  const long double C = delta_e * (long double)N_a + (long double)n_eq_e * delta_a
                        + D * (1.0L - (long double)q / absorption);
  const long double discriminant = B * B - 4.0L * C;
  M1_TEST_REQUIRE(
        isfinite((double)discriminant) && discriminant >= 0.0L,
        "pair oracle quadratic is invalid", 2050);
  // This form retains the root continuous with d=0 as h approaches zero.
  const long double d = -2.0L * C / (B + sqrtl(discriminant));
  M1_TEST_REQUIRE(isfinite((double)d), "pair oracle extent is nonfinite", 2050);
  return (double)d;
}

void make_pair_oracle_rates(
      ghl_m1_neutrino_rates rates[2],
      const double n_eq[2],
      const double mean_energy[2],
      const double eta_N_pair[3],
      const double eta_E_pair[2][3]) {
  make_rates(
        ghl_m1_neutrino_nue, 0.0, 0.0, 0.0, n_eq[0], mean_energy[0], 0.0, 0.0,
        &rates[0]);
  make_rates(
        ghl_m1_neutrino_anue, 0.0, 0.0, 0.0, n_eq[1], mean_energy[1], 0.0, 0.0,
        &rates[1]);
  for(int process = 0; process < 3; ++process) {
    rates[0].eta_N_pair[process] = eta_N_pair[process];
    rates[1].eta_N_pair[process] = eta_N_pair[process];
    rates[0].eta_E_pair[process] = eta_E_pair[0][process];
    rates[1].eta_E_pair[process] = eta_E_pair[1][process];
  }
}

static void test_pair_rotated_velocity(const ghl_m1_parameters *m1_params) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  const ghl_m1_neutrino_parameters nu[2] = { { 0 }, { 0 } };
  const double n_eq[2] = { 0.8, 1.4 }, mean[2] = { 2.0, 3.0 };
  const double eta_N_pair[3] = { 0.07, 0.02, 0.0 };
  const double eta_E_pair[2][3] = { { 0.20, 0.08 }, { 0.35, 0.12 } };
  ghl_m1_neutrino_rates rates[2];
  make_pair_oracle_rates(rates, n_eq, mean, eta_N_pair, eta_E_pair);

  ghl_m1_neutrino_state reference[2];
  for(int axis = 0; axis < 3; ++axis) {
    ghl_primitive_quantities fluid = { .u0 = 1.0 / sqrt(1.0 - 0.2 * 0.2) };
    fluid.vU[axis] = 0.2;
    ghl_m1_neutrino_state initial[2]
          = { { .E = 2.0, .N = 0.6 }, { .E = 3.0, .N = 1.1 } };
    initial[0].F[axis] = 0.3;
    initial[1].F[axis] = -0.1;
    ghl_m1_neutrino_state result[2];
    ghl_m1_neutrino_exchange exchange[2];
    ghl_m1_neutrino_source_diagnostics diagnostics[2];
    ghl_m1_neutrino_diagnostics nd[2] = { { 0 }, { 0 } };
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_solve_neutrino_pair_source_update(
                m1_params, nu, &metric, &fluid, rates, initial, initial, 0.15, 1.0,
                result, exchange, diagnostics, nd),
          ghl_success, "rotated moving pair source", axis);
    for(int s = 0; s < 2; ++s) {
      M1_TEST_REQUIRE(
            result[s].F[axis] != initial[s].F[axis] && exchange[s].dL_rad_cc == 0.0,
            "pair momentum update and charged-current exchange", axis);
      if(axis == 0) {
        reference[s] = result[s];
      }
      else {
        M1_TEST_REQUIRE_CLOSE(
              result[s].E, reference[s].E, 2.e-10, 2.e-12, "rotated pair energy", axis);
        M1_TEST_REQUIRE_CLOSE(
              result[s].N, reference[s].N, 2.e-10, 2.e-12, "rotated pair number", axis);
        M1_TEST_REQUIRE_CLOSE(
              result[s].F[axis], reference[s].F[0], 2.e-10, 2.e-12,
              "rotated pair longitudinal flux", axis);
      }
      for(int transverse = 1; transverse < 3; ++transverse) {
        M1_TEST_REQUIRE_CLOSE(
              result[s].F[(axis + transverse) % 3], 0.0, 0.0, 2.e-12,
              "rotated pair transverse flux", axis);
      }
    }
  }
}

static void test_pair_single_vacancy(const ghl_m1_parameters *m1_params) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  const ghl_primitive_quantities rest = { .u0 = 1.0 };
  const ghl_m1_neutrino_parameters nu[2] = { { 0 }, { 0 } };
  const double lte[2] = { 1.0, 1.0 };
  const double number_rates[3] = { 0.125, 0.0, 0.0 };
  const double energy_rates[2][3] = { { 0.25 }, { 0.5 } };
  ghl_m1_neutrino_rates rates[2];
  make_pair_oracle_rates(rates, lte, lte, number_rates, energy_rates);
  for(int s = 0; s < 2; ++s) {
    rates[s].pair_inverse = ghl_pair_inverse_off;
    rates[s].annihilation_vacuum.unblocking[1] = 1.0;
  }
  const ghl_m1_neutrino_state initial[2]
        = { { .E = 1.0, .N = 1.0 }, { .E = 1.0, .N = 0.5 } };
  ghl_m1_neutrino_state result[2];
  ghl_m1_neutrino_exchange exchange[2];
  ghl_m1_neutrino_source_diagnostics diagnostics[2];
  ghl_m1_neutrino_diagnostics nd[2] = { { 0 }, { 0 } };
  const double dt = 0.25, vacancy = 1.5;
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, nu, &metric, &rest, rates, initial, initial, dt, 1.0, result,
              exchange, diagnostics, nd),
        ghl_success, "forward pair update with only antineutrino vacancy", 4852);
  for(int s = 0; s < 2; ++s) {
    M1_TEST_REQUIRE_CLOSE(
          result[s].N, initial[s].N + dt * vacancy * number_rates[0], 8.0 * DBL_EPSILON,
          0.0, "antineutrino vacancy number gain", 4852);
    M1_TEST_REQUIRE_CLOSE(
          result[s].E, initial[s].E + dt * vacancy * energy_rates[s][0],
          8.0 * DBL_EPSILON, 0.0, "antineutrino vacancy energy gain", 4852);
    M1_TEST_REQUIRE(
          exchange[s].dL_rad_cc == 0.0,
          "single vacancy created charged-current exchange", 4852);
  }
}

static void
test_pair_source_independent_oracle(const ghl_m1_parameters *restrict m1_params) {
  ghl_metric_quantities metric = { 0 };
  metric.lapse = 1.0;
  metric.lapseinv = 1.0;
  metric.lapseinv2 = 1.0;
  metric.detgamma = 1.0;
  metric.sqrt_detgamma = 1.0;
  for(int direction = 0; direction < 3; ++direction) {
    metric.gammaDD[direction][direction] = 1.0;
    metric.gammaUU[direction][direction] = 1.0;
  }
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_parameters nu_params[2];
  make_neutrino_parameters(&nu_params[0]);
  make_neutrino_parameters(&nu_params[1]);

  const double n_eq[2] = { 0.8, 1.4 };
  const double mean_energy[2] = { 2.0, 3.0 };
  const double eta_N_pair[3] = { 0.07, 0.02, 0.01 };
  const double eta_E_pair[2][3] = { { 0.20, 0.08, 0.03 }, { 0.35, 0.12, 0.05 } };
  ghl_m1_neutrino_rates rates[2];
  make_pair_oracle_rates(rates, n_eq, mean_energy, eta_N_pair, eta_E_pair);

  const double dt = 0.25;
  const double state_number[2] = { 0.35, 1.20 };
  ghl_m1_neutrino_state state_transport[2]
        = { { .N = state_number[0], .E = 1.7, .F = { 0.30, -0.20, 0.10 } },
            { .N = state_number[1], .E = 1.3, .F = { -0.25, 0.15, 0.05 } } };
  const ghl_m1_neutrino_state state_input[2]
        = { state_transport[0], state_transport[1] };
  ghl_m1_neutrino_state state_out[2];
  ghl_m1_neutrino_exchange exchange[2];
  ghl_m1_neutrino_source_diagnostics diagnostics[2];
  ghl_m1_neutrino_diagnostics neutrino_diagnostics[2];
  for(int species = 0; species < 2; ++species) {
    ghl_m1_neutrino_diagnostics_initialize(&neutrino_diagnostics[species]);
  }

  const ghl_error_codes_t error = ghl_m1_solve_neutrino_pair_source_update(
        m1_params, nu_params, &metric, &prims, rates, state_input, state_transport, dt,
        3.0, state_out, exchange, diagnostics, neutrino_diagnostics);
  M1_TEST_REQUIRE_ERROR(error, ghl_success, "pair independent oracle update", 2050);
  for(int species = 0; species < 2; ++species) {
    M1_TEST_REQUIRE(
          diagnostics[species].implicit.fallback_substeps == 1
                && !diagnostics[species].implicit.used_fallback_substepping
                && (diagnostics[species].implicit.solution_path_flags
                    & ghl_m1_solution_path_primary_convergence)
                         != 0u
                && (diagnostics[species].implicit.solution_path_flags
                    & ghl_m1_solution_path_substepping)
                         == 0u,
          "pair emission oracle did not use one substep", 2050);
  }

  double q = 0.0;
  for(int process = 0; process < 3; ++process) {
    q += eta_N_pair[process];
  }
  const double absorption = eta_N_pair[1] + eta_N_pair[2];
  const double d = pair_oracle_number_root(
        dt, q, absorption, state_number[0], state_number[1], n_eq[0], n_eq[1]);
  const double expected_number[2] = { state_number[0] + d, state_number[1] + d };
  for(int species = 0; species < 2; ++species) {
    M1_TEST_REQUIRE_CLOSE(
          state_out[species].N, expected_number[species], 2.0e-9, 2.0e-12,
          "pair oracle number", 2051 + species);
    const int partner = 1 - species;
    double eta_E = 0.0;
    for(int process = 0; process < 3; ++process) {
      eta_E += eta_E_pair[species][process];
    }
    const double partner_ratio = expected_number[partner] / n_eq[partner];
    const double reciprocal_eta = eta_E_pair[species][1] + eta_E_pair[species][2];
    const double kappa_E = reciprocal_eta / rates[species].J_eq * partner_ratio;
    const double denominator = 1.0 + dt * kappa_E;
    const double expected_E = (state_transport[species].E + dt * eta_E) / denominator;
    M1_TEST_REQUIRE_CLOSE(
          state_out[species].E, expected_E, 2.0e-9, 2.0e-12, "pair oracle energy",
          2053 + species);
    for(int direction = 0; direction < 3; ++direction) {
      const double expected_F = state_transport[species].F[direction] / denominator;
      M1_TEST_REQUIRE_CLOSE(
            state_out[species].F[direction], expected_F, 2.0e-9, 2.0e-12,
            "pair oracle flux", 2055 + species * 3 + direction);
    }
    require_exchange_contract(
          &state_transport[species], &state_out[species], &exchange[species], &metric,
          3.0, 2060 + species);
  }

  // Pair energy emission can be active while the shared number reaction is
  // exactly zero. This reaches the q==0 source branch and proves that the
  // partner-weighted E/F damping still uses the unchanged partner number.
  ghl_m1_neutrino_rates zero_number_rates[2] = { rates[0], rates[1] };
  for(int species = 0; species < 2; ++species) {
    for(int process = 0; process < 3; ++process) {
      zero_number_rates[species].eta_N_pair[process] = 0.0;
    }
  }
  ghl_m1_neutrino_state zero_number_out[2];
  ghl_m1_neutrino_exchange zero_number_exchange[2];
  ghl_m1_neutrino_source_diagnostics zero_number_diagnostics[2];
  ghl_m1_neutrino_diagnostics zero_number_nd[2];
  for(int species = 0; species < 2; ++species) {
    ghl_m1_neutrino_diagnostics_initialize(&zero_number_nd[species]);
  }
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, nu_params, &metric, &prims, zero_number_rates, state_input,
              state_transport, dt, 3.0, zero_number_out, zero_number_exchange,
              zero_number_diagnostics, zero_number_nd),
        ghl_success, "pair zero-number source update", 2065);
  for(int species = 0; species < 2; ++species) {
    const int partner = 1 - species;
    double eta_E = 0.0;
    for(int process = 0; process < 3; ++process) {
      eta_E += eta_E_pair[species][process];
    }
    const double partner_ratio = state_number[partner] / n_eq[partner];
    const double reciprocal_eta = eta_E_pair[species][1] + eta_E_pair[species][2];
    const double denominator
          = 1.0 + dt * reciprocal_eta / rates[species].J_eq * partner_ratio;
    M1_TEST_REQUIRE_CLOSE(
          zero_number_out[species].N, state_number[species], 0.0, 0.0,
          "pair zero-number extent", 2066 + species);
    M1_TEST_REQUIRE_CLOSE(
          zero_number_out[species].E,
          (state_transport[species].E + dt * eta_E) / denominator, 2.0e-9, 2.0e-12,
          "pair zero-number energy", 2068 + species);
    for(int direction = 0; direction < 3; ++direction) {
      M1_TEST_REQUIRE_CLOSE(
            zero_number_out[species].F[direction],
            state_transport[species].F[direction] / denominator, 2.0e-9, 2.0e-12,
            "pair zero-number flux", 2070 + species * 3 + direction);
    }
  }

  ghl_m1_neutrino_state zero_step_out[2];
  ghl_m1_neutrino_exchange zero_step_exchange[2];
  ghl_m1_neutrino_source_diagnostics zero_step_diagnostics[2];
  ghl_m1_neutrino_diagnostics zero_step_nd[2];
  for(int species = 0; species < 2; ++species) {
    ghl_m1_neutrino_diagnostics_initialize(&zero_step_nd[species]);
  }
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, nu_params, &metric, &prims, rates, state_input, state_transport,
              0.0, 3.0, zero_step_out, zero_step_exchange, zero_step_diagnostics,
              zero_step_nd),
        ghl_success, "pair zero-timestep source update", 2078);
  for(int species = 0; species < 2; ++species) {
    M1_TEST_REQUIRE(
          memcmp(
                &zero_step_out[species], &state_transport[species],
                sizeof(zero_step_out[species]))
                == 0,
          "pair zero-timestep changed state", 2078);
    require_zero_exchange(
          &zero_step_exchange[species], "pair zero-timestep exchange", 2078);
  }

  /*
   * The same independent pair model is also checked on net absorption and
   * exact equilibrium inputs.  These cases retain nonzero flux for the
   * absorption endpoint, and require the solver to accept the
   * documented first (single-substep) attempt.
   */
  const ghl_m1_neutrino_state additional_transport[2][2]
        = { { { .N = 2.0, .E = 1.9, .F = { 0.18, -0.11, 0.07 } },
              { .N = 2.3, .E = 4.0, .F = { -0.14, 0.09, 0.05 } } },
            { { .N = n_eq[0], .E = rates[0].J_eq, .F = { 0.0, 0.0, 0.0 } },
              { .N = n_eq[1], .E = rates[1].J_eq, .F = { 0.0, 0.0, 0.0 } } } };
  const char *const additional_labels[2]
        = { "pair oracle net absorption", "pair oracle exact equilibrium" };
  for(int additional_case = 0; additional_case < 2; ++additional_case) {
    ghl_m1_neutrino_state additional_input[2]
          = { additional_transport[additional_case][0],
              additional_transport[additional_case][1] };
    ghl_m1_neutrino_state additional_out[2];
    ghl_m1_neutrino_exchange additional_exchange[2];
    ghl_m1_neutrino_source_diagnostics additional_diagnostics[2];
    ghl_m1_neutrino_diagnostics additional_nd[2];
    for(int species = 0; species < 2; ++species) {
      ghl_m1_neutrino_diagnostics_initialize(&additional_nd[species]);
    }
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_solve_neutrino_pair_source_update(
                m1_params, nu_params, &metric, &prims, rates, additional_input,
                additional_transport[additional_case], dt, 3.0, additional_out,
                additional_exchange, additional_diagnostics, additional_nd),
          ghl_success, additional_labels[additional_case], 2080 + additional_case);
    for(int species = 0; species < 2; ++species) {
      M1_TEST_REQUIRE(
            additional_diagnostics[species].implicit.fallback_substeps == 1
                  && !additional_diagnostics[species].implicit.used_fallback_substepping
                  && (additional_diagnostics[species].implicit.solution_path_flags
                      & ghl_m1_solution_path_primary_convergence)
                           != 0u
                  && (additional_diagnostics[species].implicit.solution_path_flags
                      & ghl_m1_solution_path_substepping)
                           == 0u,
            "pair oracle did not use one substep", 2082 + additional_case);
      const int partner = 1 - species;
      double q_case = 0.0;
      double eta_E = 0.0;
      for(int process = 0; process < 3; ++process) {
        q_case += eta_N_pair[process];
        eta_E += eta_E_pair[species][process];
      }
      const double d_case = pair_oracle_number_root(
            dt, q_case, absorption, additional_transport[additional_case][0].N,
            additional_transport[additional_case][1].N, n_eq[0], n_eq[1]);
      if(additional_case == 0) {
        M1_TEST_REQUIRE(d_case < 0.0, "pair absorption oracle did not absorb", 2083);
      }
      else {
        M1_TEST_REQUIRE(d_case > 0.0, "forward annihilation gain at material LTE", 2083);
      }
      const double expected_number
            = additional_transport[additional_case][species].N + d_case;
      const double partner_number
            = additional_transport[additional_case][partner].N + d_case;
      const double reciprocal_eta = eta_E_pair[species][1] + eta_E_pair[species][2];
      const double denominator = 1.0
                                 + dt * reciprocal_eta / rates[species].J_eq
                                         * partner_number / n_eq[partner];
      const double expected_energy
            = (additional_transport[additional_case][species].E + dt * eta_E)
              / denominator;
      M1_TEST_REQUIRE_CLOSE(
            additional_out[species].N, expected_number, 2.0e-9, 2.0e-12,
            "pair additional oracle number", 2084 + additional_case * 20 + species);
      M1_TEST_REQUIRE_CLOSE(
            additional_out[species].E, expected_energy, 2.0e-9, 2.0e-12,
            "pair additional oracle energy", 2086 + additional_case * 20 + species);
      for(int direction = 0; direction < 3; ++direction) {
        M1_TEST_REQUIRE_CLOSE(
              additional_out[species].F[direction],
              additional_transport[additional_case][species].F[direction] / denominator,
              2.0e-9, 2.0e-12, "pair additional oracle flux",
              2088 + additional_case * 20 + species * 3 + direction);
      }
      require_exchange_contract(
            &additional_transport[additional_case][species], &additional_out[species],
            &additional_exchange[species], &metric, 3.0,
            2092 + additional_case * 20 + species);
      if(additional_case == 1) {
        M1_TEST_REQUIRE_CLOSE(
              additional_out[species].N - n_eq[species], d_case, 2.0e-9, 2.0e-12,
              "pair number increment from material LTE", 2094 + species);
        M1_TEST_REQUIRE_CLOSE(
              additional_out[species].E - rates[species].J_eq,
              dt * (eta_E_pair[species][0] - reciprocal_eta * d_case / n_eq[partner])
                    / denominator,
              2.0e-9, 2.0e-12, "forward annihilation energy at LTE", 2096 + species);
        for(int direction = 0; direction < 3; ++direction) {
          M1_TEST_REQUIRE_CLOSE(
                additional_out[species].F[direction], 0.0, 0.0, 0.0,
                "pair equilibrium flux", 2098 + species * 3 + direction);
        }
      }
    }
  }
}

static void test_pair_inactive_delegation(
      const ghl_m1_parameters *restrict m1_params,
      m1_test_rng *restrict rng) {
  ghl_metric_quantities metric;
  make_metric(rng, 1.0, &metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_parameters nu_params[2];
  make_neutrino_parameters(&nu_params[0]);
  make_neutrino_parameters(&nu_params[1]);
  ghl_m1_neutrino_rates rates[2];
  make_rates(ghl_m1_neutrino_nue, 0.08, 0.12, 0.10, 1.0, 2.0, 0.0, 0.0, &rates[0]);
  make_rates(ghl_m1_neutrino_anue, 0.08, 0.12, 0.10, 1.1, 2.1, 0.0, 0.0, &rates[1]);

  ghl_m1_neutrino_state state_input[2], state_transport[2];
  for(int species = 0; species < 2; ++species) {
    make_state(rng, &metric, &state_transport[species]);
    state_input[species] = state_transport[species];
    state_input[species].N *= 1.15;
    state_input[species].E *= 0.83;
    for(int direction = 0; direction < 3; ++direction) {
      state_input[species].F[direction] *= 0.83;
    }
  }

  ghl_m1_neutrino_state pair_out[2], single_out[2];
  ghl_m1_neutrino_exchange pair_exchange[2], single_exchange[2];
  ghl_m1_neutrino_source_diagnostics pair_diagnostics[2], single_diagnostics[2];
  ghl_m1_neutrino_diagnostics pair_nd[2], single_nd[2];
  for(int species = 0; species < 2; ++species) {
    ghl_m1_neutrino_diagnostics_initialize(&pair_nd[species]);
    ghl_m1_neutrino_diagnostics_initialize(&single_nd[species]);
  }

  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, nu_params, &metric, &prims, rates, state_input, state_transport,
              0.25, 3.0, pair_out, pair_exchange, pair_diagnostics, pair_nd),
        ghl_success, "inactive pair source update", 2120);
  for(int species = 0; species < 2; ++species) {
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_solve_neutrino_source_update(
                NULL, m1_params, &nu_params[species], &metric, &prims, &rates[species],
                &state_input[species], &state_transport[species], 0.25, 3.0,
                &single_out[species], &single_exchange[species],
                &single_diagnostics[species], &single_nd[species]),
          ghl_success, "inactive pair single-species reference", 2121 + species);
    M1_TEST_REQUIRE(
          pair_diagnostics[species].path == ghl_m1_neutrino_source_path_general_implicit
                && !pair_diagnostics[species].terminal_no_update,
          "inactive pair did not publish general path", 2123 + species);
    M1_TEST_REQUIRE(
          memcmp(&pair_out[species], &single_out[species], sizeof(pair_out[species]))
                == 0,
          "inactive pair changed the single-species state", 2125 + species);
    M1_TEST_REQUIRE(
          memcmp(
                &pair_exchange[species], &single_exchange[species],
                sizeof(pair_exchange[species]))
                == 0,
          "inactive pair changed the single-species exchange", 2127 + species);
    M1_TEST_REQUIRE(
          pair_nd[species].source_converged == single_nd[species].source_converged
                && pair_nd[species].source_failures
                         == single_nd[species].source_failures,
          "inactive pair changed source diagnostics", 2129 + species);
  }

  // Without a pair reaction the independent CC floor repair is allowed.
  m1_setup_flat_metric(&metric);
  for(int s = 0; s < 2; ++s) {
    nu_params[s].N_floor = 0.9;
    make_rates(rates[s].species, 1., 0., 0., 0.1, 1., 0., 0., &rates[s]);
    state_transport[s] = (ghl_m1_neutrino_state){ .N = 1., .E = 1. };
    ghl_m1_neutrino_diagnostics_initialize(&pair_nd[s]);
  }
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              m1_params, nu_params, &metric, &prims, rates, state_transport,
              state_transport, 1., 1., pair_out, pair_exchange, pair_diagnostics,
              pair_nd),
        ghl_success, "inactive pair floor repair", 2131);
  for(int s = 0; s < 2; ++s) {
    M1_TEST_REQUIRE(
          pair_out[s].N == 0.9 && pair_nd[s].N_floor_repairs == 1,
          "inactive pair floor accounting", 2132 + s);
    M1_TEST_REQUIRE_CLOSE(
          pair_exchange[s].dL_rad_cc, -0.45 * rates[s].lepton_weight, 1.e-14, 0.,
          "inactive pair physical CC delta", 2134 + s);
  }
}

static void
test_pair_final_mean_energy_bounds(const ghl_m1_parameters *restrict m1_params) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  const ghl_m1_neutrino_state state[2]
        = { { .N = 0.1, .E = 0.18 }, { .N = 0.1, .E = 0.18 } };
  const double n_eq[2] = { 1.0, 1.0 };
  const double mean_energy[2] = { 2.0, 2.0 };
  // A plasmon reaction isolates the final mean-energy policy.
  const int plasmon = ghl_m1_neutrino_pair_process_plasmon;
  const double eta_N_pair[3] = { 0.0, 100.0, 0.0 };
  const double eta_E_pair[2][3] = { { 0.0, 10.0, 0.0 }, { 0.0, 10.0, 0.0 } };
  ghl_m1_neutrino_rates rates[2];
  make_pair_oracle_rates(rates, n_eq, mean_energy, eta_N_pair, eta_E_pair);
  for(int species = 0; species < 2; ++species) {
    rates[species].kappa_a_E = 10.0;
    rates[species].kappa_tr = 10.0;
    rates[species].eta_E = 20.0;
  }

  // At rest, the independent stage leaves N fixed while E obeys scalar
  // backward Euler. Its mean exceeds the bound, but the pair stage brings
  // the final mean back inside. Both initial means already satisfy it.
  const double independent_E
        = (state[0].E + rates[0].eta_E) / (1.0 + rates[0].kappa_a_E);
  const double expected_N = state[0].N
                            + pair_oracle_number_root(
                                  1.0, eta_N_pair[plasmon], eta_N_pair[plasmon],
                                  state[0].N, state[1].N, n_eq[0], n_eq[1]);
  const double expected_E
        = (independent_E + eta_E_pair[0][plasmon])
          / (1.0 + eta_E_pair[0][plasmon] / rates[0].J_eq * expected_N / n_eq[1]);
  M1_TEST_REQUIRE(
        state[0].E / state[0].N > 1.5 && state[0].E / state[0].N < 1.9
              && independent_E / state[0].N > 2.1 && expected_E / expected_N > 1.9
              && expected_E / expected_N < 2.1,
        "pair endpoint bound fixture", 2130);

  // Accept the valid final endpoint; reject a tighter final bound; preserve
  // endpoint checks when the pair stage is inactive.
  const double upper_bounds[] = { 2.1, 1.9, 2.1 };
  ghl_m1_neutrino_source_diagnostics expected_hard_diagnostics = { 0 };
  ghl_m1_initialize_implicit_solve_diagnostics(&expected_hard_diagnostics.implicit);
  expected_hard_diagnostics.path = ghl_m1_neutrino_source_path_hard_failure;
  for(int test_case = 0; test_case < 3; ++test_case) {
    ghl_m1_neutrino_parameters nu_params[2];
    for(int species = 0; species < 2; ++species) {
      make_neutrino_parameters(&nu_params[species]);
      nu_params[species].enforce_mean_energy_bounds = 1;
      nu_params[species].mean_energy_min = 1.5;
      nu_params[species].mean_energy_max = upper_bounds[test_case];
      if(test_case == 2) {
        rates[species].eta_N_pair[plasmon] = 0.0;
        rates[species].eta_E_pair[plasmon] = 0.0;
      }
    }
    const ghl_m1_neutrino_parameters saved_params[2] = { nu_params[0], nu_params[1] };
    ghl_m1_neutrino_state output[2];
    ghl_m1_neutrino_exchange exchange[2];
    ghl_m1_neutrino_source_diagnostics diagnostics[2];
    ghl_m1_neutrino_diagnostics neutrino_diagnostics[2] = { { 0 }, { 0 } };
    for(int species = 0; species < 2; ++species) {
      diagnostics[species] = (ghl_m1_neutrino_source_diagnostics){
        .path = ghl_m1_neutrino_source_path_thin_explicit,
        .closure_fallback_used = true,
        .terminal_no_update = true,
        .implicit = { .newton_iterations = 13 + species,
                      .line_search_backtracks = 14 + species,
                      .fallback_substeps = 15 + species,
                      .used_fallback_substepping = true,
                      .residual_max_norm = 16.0 + species,
                      .residual_scaled_norm = 17.0 + species,
                      .solution_path_flags = ghl_m1_solution_path_projection }
      };
    }
    const ghl_m1_neutrino_diagnostics neutrino_diagnostics_before[2]
          = { neutrino_diagnostics[0], neutrino_diagnostics[1] };
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_solve_neutrino_pair_source_update(
                m1_params, nu_params, &metric, &prims, rates, state, state, 1.0, 3.0,
                output, exchange, diagnostics, neutrino_diagnostics),
          test_case == 0 ? ghl_success : ghl_error_m1_invalid_state,
          "pair final mean-energy bounds", 2131 + test_case);
    M1_TEST_REQUIRE(
          memcmp(nu_params, saved_params, sizeof(nu_params)) == 0,
          "pair solve changed caller parameters", 2134 + test_case);
    for(int species = 0; species < 2; ++species) {
      if(test_case == 0) {
        M1_TEST_REQUIRE_CLOSE(
              output[species].N, expected_N, 2.0e-9, 2.0e-12,
              "bounded pair endpoint number", 2137 + species);
        M1_TEST_REQUIRE_CLOSE(
              output[species].E, expected_E, 2.0e-9, 2.0e-12,
              "bounded pair endpoint energy", 2139 + species);
      }
      else {
        M1_TEST_REQUIRE(
              memcmp(&output[species], &state[species], sizeof(output[species])) == 0,
              "pair bound rejection changed state", 2141 + species);
        require_zero_exchange(
              &exchange[species], "pair bound rejection exchange", 2143 + species);
        M1_TEST_REQUIRE(
              memcmp(
                    &diagnostics[species], &expected_hard_diagnostics,
                    sizeof(diagnostics[species]))
                    == 0,
              "pair bound rejection source diagnostics were not reset", 2145 + species);
        ghl_m1_neutrino_diagnostics expected_neutrino_diagnostics
              = neutrino_diagnostics_before[species];
        expected_neutrino_diagnostics.source_failures++;
        M1_TEST_REQUIRE(
              memcmp(
                    &neutrino_diagnostics[species], &expected_neutrino_diagnostics,
                    sizeof(neutrino_diagnostics[species]))
                    == 0,
              "pair bound rejection diagnostics changed unexpectedly", 2147 + species);
      }
    }
  }
}

/*
 * The pair stage derives each species' current from the state it is about to
 * advance (start of every substep) and from the final state. J_floor is
 * checked only by that derivation, so absorption that drives J below it must
 * restore both input states and clear both exchanges at either point.
 */
static void
test_pair_state_derivation_failures(const ghl_m1_parameters *restrict m1_params) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  const ghl_m1_neutrino_state state[2]
        = { { .N = 1.0, .E = 1.0 }, { .N = 1.0, .E = 1.0 } };

  /*
   * Case 0: no number source, so one substep succeeds and only the endpoint
   * derivation sees E = 0.13 < J_floor. Case 1: the one-substep number update
   * (0.0116) falls below N_floor and is retried; after the first of two
   * substeps (N = 0.0129, E = 0.52) the next substep's start derivation sees
   * J < J_floor.
   */
  const double pair_number[2] = { 0.0, 1.0 };
  const double N_floor[2] = { 1.0e-12, 0.012 };
  const double J_floor[2] = { 0.5, 0.7 };
  for(int test_case = 0; test_case < 2; ++test_case) {
    ghl_m1_neutrino_parameters nu_params[2];
    ghl_m1_neutrino_rates rates[2];
    for(int species = 0; species < 2; ++species) {
      make_neutrino_parameters(&nu_params[species]);
      nu_params[species].N_floor = N_floor[test_case];
      nu_params[species].J_floor = J_floor[test_case];
      make_rates(
            species == 0 ? ghl_m1_neutrino_nue : ghl_m1_neutrino_anue, 0.0, 0.0, 0.0,
            0.01, 2.0, pair_number[test_case], 0.01, &rates[species]);
    }
    ghl_m1_neutrino_state output[2];
    ghl_m1_neutrino_exchange exchange[2];
    ghl_m1_neutrino_source_diagnostics diagnostics[2];
    ghl_m1_neutrino_diagnostics neutrino_diagnostics[2] = { { 0 }, { 0 } };
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_solve_neutrino_pair_source_update(
                m1_params, nu_params, &metric, &prims, rates, state, state, 1.0, 1.0,
                output, exchange, diagnostics, neutrino_diagnostics),
          ghl_error_m1_invalid_state, "pair current derivation failure",
          2150 + test_case);
    for(int species = 0; species < 2; ++species) {
      M1_TEST_REQUIRE(
            memcmp(&output[species], &state[species], sizeof(output[species])) == 0,
            "pair derivation failure changed state", 2152 + test_case);
      require_zero_exchange(
            &exchange[species], "pair derivation failure exchange", 2154 + test_case);
      M1_TEST_REQUIRE(
            diagnostics[species].path == ghl_m1_neutrino_source_path_hard_failure
                  && !diagnostics[species].terminal_no_update
                  && neutrino_diagnostics[species].source_failures == 1
                  && neutrino_diagnostics[species].source_converged == 0,
            "pair derivation failure diagnostics", 2156 + test_case);
    }
  }
}

/*
 * The stage diagnostic is false when only the pair E/F solve leaves the
 * converged closure branch, so the flag must come from the pair
 * solver's choice of solution.
 */
static void
test_pair_newton_only_closure_fallback(const ghl_m1_parameters *restrict m1_params) {
  ghl_m1_parameters parameters = *m1_params;
  parameters.closure_root_max_iterations = 8;
  parameters.closure_root_residual_tolerance = 1.0;
  ghl_metric_quantities metric;
  ghl_initialize_metric(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.5, 0.0, 2.0, &metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_parameters nu_params[2];
  ghl_m1_neutrino_rates active_rates[2], inactive_rates[2];
  for(int species = 0; species < 2; ++species) {
    const ghl_m1_neutrino_species_t kind
          = species == 0 ? ghl_m1_neutrino_nue : ghl_m1_neutrino_anue;
    make_neutrino_parameters(&nu_params[species]);
    make_rates(kind, 0.0, 0.0, 0.0, 1.0, 2.0, 0.0, 0.1, &active_rates[species]);
    make_rates(kind, 0.0, 0.0, 0.0, 1.0, 2.0, 0.0, 0.0, &inactive_rates[species]);
  }
  const ghl_m1_neutrino_state input[2]
        = { { .N = 1.0, .E = 1.0, .F = { -0.8, 0.0, 0.0 } },
            { .N = 1.0, .E = 1.0, .F = { -0.8, 0.0, 0.0 } } };
  ghl_m1_neutrino_state output[2];
  ghl_m1_neutrino_exchange exchange[2];
  ghl_m1_neutrino_source_diagnostics diagnostics[2];
  ghl_m1_neutrino_diagnostics neutrino_diagnostics[2] = { { 0 }, { 0 } };
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              &parameters, nu_params, &metric, &prims, inactive_rates, input, input, 1.0,
              1.0, output, exchange, diagnostics, neutrino_diagnostics),
        ghl_success, "pair-inactive closure precheck", 2160);
  for(int species = 0; species < 2; ++species) {
    M1_TEST_REQUIRE(
          !diagnostics[species].closure_fallback_used,
          "closure fallback fixture failed its independent-stage precheck", 2161);
    neutrino_diagnostics[species] = (ghl_m1_neutrino_diagnostics){ 0 };
  }
  M1_TEST_REQUIRE_ERROR(
        ghl_m1_solve_neutrino_pair_source_update(
              &parameters, nu_params, &metric, &prims, active_rates, input, input, 1.0,
              1.0, output, exchange, diagnostics, neutrino_diagnostics),
        ghl_success, "pair-only closure fallback", 2162);
  for(int species = 0; species < 2; ++species) {
    M1_TEST_REQUIRE(
          diagnostics[species].closure_fallback_used
                && (diagnostics[species].implicit.solution_path_flags
                    & ghl_m1_solution_path_closure_fallback)
                         != 0,
          "pair-only closure fallback was not reported", 2163 + species);
  }
}

static void test_pair_public_transaction_publication(
      const ghl_m1_parameters *restrict initialized_params,
      m1_test_rng *restrict rng) {
  ghl_metric_quantities metric;
  make_metric(rng, 1.0, &metric);
  ghl_primitive_quantities prims;
  make_primitives(&prims);
  ghl_m1_neutrino_parameters nu_params[2];
  make_neutrino_parameters(&nu_params[0]);
  make_neutrino_parameters(&nu_params[1]);

  ghl_m1_neutrino_rates failure_rates[2];
  make_rates(
        ghl_m1_neutrino_nue, 0.08, 0.12, 0.10, 1.0, 2.0, 0.02, 0.03, &failure_rates[0]);
  make_rates(
        ghl_m1_neutrino_anue, 0.08, 0.12, 0.10, 1.0, 2.1, 0.02, 0.04, &failure_rates[1]);
  ghl_m1_neutrino_state state_transport[2];
  ghl_m1_neutrino_state state_input[2];
  for(int species = 0; species < 2; ++species) {
    make_state(rng, &metric, &state_transport[species]);
    state_input[species] = state_transport[species];
    state_input[species].N *= 1.1;
  }

  // An invalid timestep is rejected before either independent source stage.
  // Check all outputs returned by the pair solver on failure.
  ghl_m1_neutrino_state failure_out[2]
        = { { .N = -1.0, .E = -2.0, .F = { -3.0, -4.0, -5.0 } },
            { .N = -6.0, .E = -7.0, .F = { -8.0, -9.0, -10.0 } } };
  ghl_m1_neutrino_exchange failure_exchange[2]
        = { { .dN_rad_total = -1.0,
              .dL_rad_cc = -2.0,
              .dE_rad = -3.0,
              .dF_rad = { -4.0, -5.0, -6.0 },
              .dTau_matter = -7.0,
              .dS_matter = { -8.0, -9.0, -10.0 },
              .dYe_matter = -11.0 },
            { .dN_rad_total = -12.0,
              .dL_rad_cc = -13.0,
              .dE_rad = -14.0,
              .dF_rad = { -15.0, -16.0, -17.0 },
              .dTau_matter = -18.0,
              .dS_matter = { -19.0, -20.0, -21.0 },
              .dYe_matter = -22.0 } };
  ghl_m1_neutrino_source_diagnostics failure_diagnostics[2] = { { 0 }, { 0 } };
  ghl_m1_neutrino_diagnostics failure_nd[2];
  ghl_m1_neutrino_diagnostics failure_nd_before[2];
  for(int species = 0; species < 2; ++species) {
    failure_diagnostics[species].path = ghl_m1_neutrino_source_path_thin_explicit;
    failure_diagnostics[species].closure_fallback_used = true;
    failure_diagnostics[species].terminal_no_update = true;
    failure_diagnostics[species].implicit = (ghl_m1_implicit_solve_diagnostics){
      .newton_iterations = 2 + species,
      .line_search_backtracks = 3 + species,
      .fallback_substeps = 4 + species,
      .used_fallback_substepping = true,
      .residual_max_norm = 5.0 + species,
      .residual_scaled_norm = 6.0 + species,
      .solution_path_flags = ghl_m1_solution_path_closure_fallback
    };
    ghl_m1_neutrino_diagnostics_initialize(&failure_nd[species]);
    failure_nd[species].provider_validation_failures = 2 + species;
    failure_nd[species].source_converged = 7 + species;
    failure_nd[species].source_terminal_fallbacks = 11 + species;
    failure_nd[species].source_failures = 13 + species;
    failure_nd[species].N_floor_repairs = 17 + species;
    failure_nd[species].EF_repairs = 19 + species;
    failure_nd[species].limiter_reductions = 23 + species;
    failure_nd[species].mean_energy_diag = 0.25 + species;
    failure_nd[species].mean_energy_consistent = 29 + species;
    failure_nd[species].Jeq_over_neq_consistent = 31 + species;
    failure_nd[species].mean_energy_diag_invalid = 37 + species;
    failure_nd[species].repair_dN = 0.25 + species;
    failure_nd[species].repair_dE = 0.5 + species;
    failure_nd[species].repair_dF[0] = 0.75 + species;
    failure_nd[species].repair_dF[1] = 1.0 + species;
    failure_nd[species].repair_dF[2] = 1.25 + species;
    failure_nd[species].repair_dL_e = 1.5 + species;
    failure_nd[species].repair_stage = species == 0
                                             ? ghl_m1_neutrino_repair_stage_post_source
                                             : ghl_m1_neutrino_repair_stage_face_state;
    failure_nd[species].repair_lepton_weight = 0.5 + species;
    failure_nd[species].rate_product_underflows = 41 + species;
    failure_nd_before[species] = failure_nd[species];
  }
  ghl_m1_neutrino_source_diagnostics expected_failure_source_diagnostics = { 0 };
  ghl_m1_initialize_implicit_solve_diagnostics(
        &expected_failure_source_diagnostics.implicit);
  expected_failure_source_diagnostics.path = ghl_m1_neutrino_source_path_hard_failure;
  ghl_error_codes_t error = ghl_m1_solve_neutrino_pair_source_update(
        initialized_params, nu_params, &metric, &prims, failure_rates, state_input,
        state_transport, -0.25, 3.0, failure_out, failure_exchange, failure_diagnostics,
        failure_nd);
  M1_TEST_REQUIRE_ERROR(
        error, ghl_error_m1_invalid_state, "pair invalid-timestep publication", 3300);
  for(int species = 0; species < 2; ++species) {
    M1_TEST_REQUIRE(
          memcmp(
                &failure_out[species], &state_transport[species],
                sizeof(failure_out[species]))
                == 0,
          "pair hard failure changed transport state", 3300);
    require_zero_exchange(
          &failure_exchange[species], "pair hard-failure exchange", 3300);
    M1_TEST_REQUIRE(
          memcmp(
                &failure_diagnostics[species], &expected_failure_source_diagnostics,
                sizeof(failure_diagnostics[species]))
                == 0,
          "pair hard-failure source diagnostics were not reset", 3300);
    ghl_m1_neutrino_diagnostics expected_failure_neutrino_diagnostics
          = failure_nd_before[species];
    expected_failure_neutrino_diagnostics.source_failures++;
    M1_TEST_REQUIRE(
          memcmp(
                &failure_nd[species], &expected_failure_neutrino_diagnostics,
                sizeof(failure_nd[species]))
                == 0,
          "pair hard failure diagnostics were not isolated", 3300);
  }

  // Keep the independent stage trivial and valid, then make only the active
  // pair E/F solve exhaust every retry schedule. This reaches the public
  // terminal fallback after all attempts fail.
  ghl_m1_neutrino_rates terminal_rates[2];
  make_rates(
        ghl_m1_neutrino_nue, 0.0, 0.0, 0.0, 1.0, 2.0, 0.02, 0.03, &terminal_rates[0]);
  make_rates(
        ghl_m1_neutrino_anue, 0.0, 0.0, 0.0, 1.0, 2.1, 0.02, 0.03, &terminal_rates[1]);
  ghl_m1_parameters terminal_params = *initialized_params;
  terminal_params.newton_max_iterations = 1;
  terminal_params.newton_tolerance = DBL_MIN;
  terminal_params.newton_absolute_tolerance = DBL_MIN;
  ghl_m1_neutrino_state terminal_out[2]
        = { { .N = -23.0, .E = -24.0, .F = { -25.0, -26.0, -27.0 } },
            { .N = -28.0, .E = -29.0, .F = { -30.0, -31.0, -32.0 } } };
  ghl_m1_neutrino_exchange terminal_exchange[2]
        = { { .dN_rad_total = -23.0,
              .dL_rad_cc = -24.0,
              .dE_rad = -25.0,
              .dF_rad = { -26.0, -27.0, -28.0 },
              .dTau_matter = -29.0,
              .dS_matter = { -30.0, -31.0, -32.0 },
              .dYe_matter = -33.0 },
            { .dN_rad_total = -34.0,
              .dL_rad_cc = -35.0,
              .dE_rad = -36.0,
              .dF_rad = { -37.0, -38.0, -39.0 },
              .dTau_matter = -40.0,
              .dS_matter = { -41.0, -42.0, -43.0 },
              .dYe_matter = -44.0 } };
  ghl_m1_neutrino_source_diagnostics terminal_diagnostics[2] = { { 0 }, { 0 } };
  ghl_m1_neutrino_diagnostics terminal_nd[2];
  ghl_m1_neutrino_diagnostics terminal_nd_before[2];
  for(int species = 0; species < 2; ++species) {
    terminal_diagnostics[species].path = ghl_m1_neutrino_source_path_thick_equilibrium;
    terminal_diagnostics[species].closure_fallback_used = true;
    terminal_diagnostics[species].terminal_no_update = false;
    terminal_diagnostics[species].implicit = (ghl_m1_implicit_solve_diagnostics){
      .newton_iterations = 8 + species,
      .line_search_backtracks = 9 + species,
      .fallback_substeps = 10 + species,
      .used_fallback_substepping = true,
      .residual_max_norm = 11.0 + species,
      .residual_scaled_norm = 12.0 + species,
      .solution_path_flags = ghl_m1_solution_path_terminal_failure
    };
    ghl_m1_neutrino_diagnostics_initialize(&terminal_nd[species]);
    terminal_nd[species].provider_validation_failures = 3 + species;
    terminal_nd[species].source_converged = 11 + species;
    terminal_nd[species].source_terminal_fallbacks = 17 + species;
    terminal_nd[species].source_failures = 19 + species;
    terminal_nd[species].N_floor_repairs = 23 + species;
    terminal_nd[species].EF_repairs = 29 + species;
    terminal_nd[species].limiter_reductions = 31 + species;
    terminal_nd[species].mean_energy_diag = 0.75 + species;
    terminal_nd[species].mean_energy_consistent = 37 + species;
    terminal_nd[species].Jeq_over_neq_consistent = 41 + species;
    terminal_nd[species].mean_energy_diag_invalid = 43 + species;
    terminal_nd[species].repair_dE = 0.5 + species;
    terminal_nd[species].repair_dN = 0.75 + species;
    terminal_nd[species].repair_dF[0] = 1.0 + species;
    terminal_nd[species].repair_dF[1] = 1.25 + species;
    terminal_nd[species].repair_dF[2] = 1.5 + species;
    terminal_nd[species].repair_dL_e = 1.75 + species;
    terminal_nd[species].repair_stage
          = species == 0 ? ghl_m1_neutrino_repair_stage_post_transport
                         : ghl_m1_neutrino_repair_stage_post_source;
    terminal_nd[species].repair_lepton_weight = 0.75 + species;
    terminal_nd[species].rate_product_underflows = 47 + species;
    terminal_nd_before[species] = terminal_nd[species];
  }
  ghl_m1_neutrino_source_diagnostics expected_terminal_source_diagnostics = { 0 };
  ghl_m1_initialize_implicit_solve_diagnostics(
        &expected_terminal_source_diagnostics.implicit);
  expected_terminal_source_diagnostics.path
        = ghl_m1_neutrino_source_path_terminal_no_update;
  expected_terminal_source_diagnostics.terminal_no_update = true;
  error = ghl_m1_solve_neutrino_pair_source_update(
        &terminal_params, nu_params, &metric, &prims, terminal_rates, state_input,
        state_transport, 0.5, 3.0, terminal_out, terminal_exchange, terminal_diagnostics,
        terminal_nd);
  M1_TEST_REQUIRE_ERROR(
        error, ghl_error_m1_implicit_terminal_fallback, "pair terminal publication",
        3301);
  for(int species = 0; species < 2; ++species) {
    M1_TEST_REQUIRE(
          memcmp(
                &terminal_out[species], &state_transport[species],
                sizeof(terminal_out[species]))
                == 0,
          "pair terminal changed transport state", 3301);
    require_zero_exchange(&terminal_exchange[species], "pair terminal exchange", 3301);
    M1_TEST_REQUIRE(
          memcmp(
                &terminal_diagnostics[species], &expected_terminal_source_diagnostics,
                sizeof(terminal_diagnostics[species]))
                == 0,
          "pair terminal source diagnostics were not reset", 3301);
    ghl_m1_neutrino_diagnostics expected_terminal_neutrino_diagnostics
          = terminal_nd_before[species];
    expected_terminal_neutrino_diagnostics.source_terminal_fallbacks++;
    M1_TEST_REQUIRE(
          memcmp(
                &terminal_nd[species], &expected_terminal_neutrino_diagnostics,
                sizeof(terminal_nd[species]))
                == 0,
          "pair terminal diagnostics were not isolated", 3301);
  }
}

void check_pair_conservation(const ghl_m1_parameters *m1_params, m1_test_rng *rng) {
  test_pair_source_conservation(m1_params, rng);
  test_pair_effective_opacity_overflow(m1_params);
  test_pair_source_independent_oracle(m1_params);
  test_pair_rotated_velocity(m1_params);
  test_pair_single_vacancy(m1_params);
  test_pair_final_mean_energy_bounds(m1_params);
  test_pair_state_derivation_failures(m1_params);
  test_pair_newton_only_closure_fallback(m1_params);
  m1_test_rng pair_inactive_rng = *rng;
  test_pair_inactive_delegation(m1_params, &pair_inactive_rng);
  m1_test_rng pair_publication_rng = *rng;
  test_pair_public_transaction_publication(m1_params, &pair_publication_rng);
}
