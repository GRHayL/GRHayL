/* Exercise the coupled transported-spectrum solve and its thermalized
 * source dispatch with finite inputs and the compiled production kernels. */

#if defined(__linux__)
#define _GNU_SOURCE
#endif
#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_spectral_solve.h"
#include "../GRHayL/Radiation/ghl_m1_utils.h"
#include "ghl_m1.h"
#include "m1_test_utils.h"

#include <fenv.h>
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

static int failures;
#define CHECK(condition) M1_TEST_RECORD_CHECK(failures, condition)

static ghl_m1_parameters make_params(void) {
  ghl_m1_parameters p;
  memset(&p, 0, sizeof(p));
  ghl_abort_if_error(
        ghl_m1_initialize(1.e-10, 1.e-12, 1.e-6, 1.e-7, 1.e-12, 40, 1.e-10, &p));
  p.epsilon_c = 0.1;
  p.E_floor = 1.e-12;
  p.closure_root_tolerance = 1e-12;
  p.closure_root_max_iterations = 30;
  p.fd_epsilon_rel = 1e-7;
  p.fd_epsilon_abs = 1e-12;
  p.newton_max_iterations = 40;
  p.newton_tolerance = 1e-10;
  p.newton_absolute_tolerance = 1e-12;
  return p;
}

static ghl_m1_neutrino_parameters make_nu_params(void) {
  return (ghl_m1_neutrino_parameters){ .N_floor = 1.0e-12,
                                       .mean_energy_min = 0.0,
                                       .mean_energy_max = 0.0,
                                       .enforce_mean_energy_bounds = 0,
                                       .J_floor = 1.0e-14,
                                       .Gamma_N_floor = 1.0e-12,
                                       .transported_spectrum = true };
}

static void check_stiff_spectral_failure(void) {
  const ghl_m1_parameters m1 = make_params();
  const ghl_m1_neutrino_parameters nu = make_nu_params();
  ghl_metric_quantities metric;
  ghl_initialize_metric(1., 0., 0., 0., 1., 0., 0., 1., 0., 1., &metric);
  /* The range-safe elastic shortcut applies only at rest, with zero
   * absorption and representable transport opacity. Each case violates
   * one of those conditions while keeping the frozen packet valid. */
  for(int mode = 0; mode < 7; ++mode) {
    ghl_primitive_quantities fluid = { .u0 = 1. };
    ghl_m1_neutrino_state initial = { .E = 2., .F = { .2, .2, .2 }, .N = 1. };
    ghl_m1_neutrino_rates packet = { .species = ghl_m1_neutrino_nux,
                                     .opacities_are_energy_squared = true,
                                     .n_eq = 1.,
                                     .J_eq = 1.,
                                     .mean_energy = 1. };
    if(mode < 3) {
      fluid.vU[mode] = -.2;
      fluid.u0 = 1. / sqrt(1. - .2 * .2);
      packet.kappa_s = packet.kappa_tr = 1024.;
    }
    else if(mode == 3) {
      packet.eta_E = packet.kappa_a_E = packet.kappa_tr = 32.;
    }
    else if(mode == 4) {
      packet.eta_N = packet.kappa_a_N = 32.;
    }
    else if(mode == 5) {
      packet.kappa_s = packet.kappa_tr = DBL_MAX / 2.;
    }
    else {
      packet.opacities_are_energy_squared = false;
      packet.inelastic_scattering = true;
      packet.spectral = (ghl_m1_neutrino_spectral_data){ .available = true,
                                                         .temperature_MeV = 3. };
      ghl_abort_if_error(ghl_m1_neutrino_inelastic_equilibrium_moments(
            3., 0., 4., &packet.n_eq, &packet.J_eq));
      packet.mean_energy = packet.J_eq / packet.n_eq;
      packet.kappa_a_E = packet.kappa_tr = 32.;
      packet.eta_E = packet.kappa_a_E * packet.J_eq;
      initial = (ghl_m1_neutrino_state){ .E = packet.J_eq, .N = packet.n_eq };
    }
    ghl_m1_neutrino_state output;
    ghl_m1_neutrino_exchange exchange;
    ghl_m1_implicit_solve_diagnostics solve_diagnostics;
    ghl_m1_neutrino_diagnostics nu_diagnostics = { 0 };
    CHECK(ghl_m1_solve_neutrino_spectral_update(
                &m1, &nu, &metric, &fluid, &packet, DBL_MAX, 1., &initial, &output,
                &exchange, &solve_diagnostics, &nu_diagnostics)
          == ghl_error_m1_implicit_terminal_fallback);
    CHECK(memcmp(&output, &initial, sizeof output) == 0);
    CHECK(exchange.dE_rad == 0. && exchange.dN_rad_total == 0.);
    CHECK(nu_diagnostics.source_terminal_fallbacks == 1
          && solve_diagnostics.fallback_substeps == 16);
    ghl_m1_parameters host = m1;
    host.host_owns_source_retries = true;
    nu_diagnostics = (ghl_m1_neutrino_diagnostics){ 0 };
    CHECK(ghl_m1_solve_neutrino_spectral_update(
                &host, &nu, &metric, &fluid, &packet, DBL_MAX, 1., &initial, &output,
                &exchange, &solve_diagnostics, &nu_diagnostics)
          == ghl_error_m1_implicit_terminal_fallback);
    CHECK(solve_diagnostics.fallback_substeps == 1
          && nu_diagnostics.source_terminal_fallbacks == 1);
    CHECK(memcmp(&output, &initial, sizeof output) == 0);
  }

  /* In a stretched coordinate, the covariant flux divided by E can
   * exceed one. A finite damping coefficient can then overflow the
   * full-step residual without qualifying for the elastic shortcut. */
  ghl_initialize_metric(1., 0., 0., 0., 16., 0., 0., 1., 0., 1., &metric);
  const ghl_m1_neutrino_state beam = { .E = 1., .F = { 3.5 }, .N = 1. };
  const ghl_m1_neutrino_rates scattering = { .species = ghl_m1_neutrino_nux,
                                             .opacities_are_energy_squared = true,
                                             .n_eq = 1.,
                                             .J_eq = 1.,
                                             .mean_energy = 1.,
                                             .kappa_s = DBL_MAX / 4.,
                                             .kappa_tr = DBL_MAX / 4. };
  const ghl_primitive_quantities rest = { .u0 = 1. };
  ghl_m1_neutrino_state endpoint;
  ghl_m1_neutrino_exchange exchange;
  ghl_m1_implicit_solve_diagnostics solve_diagnostics;
  ghl_m1_neutrino_diagnostics nu_diagnostics = { 0 };
  ghl_abort_if_error(ghl_m1_solve_neutrino_spectral_update(
        &m1, &nu, &metric, &rest, &scattering, 2., 1., &beam, &endpoint, &exchange,
        &solve_diagnostics, &nu_diagnostics));
  CHECK(solve_diagnostics.used_fallback_substepping);
  CHECK(endpoint.E == beam.E && endpoint.N == beam.N);
  CHECK(endpoint.F[0] >= 0. && endpoint.F[0] < DBL_MIN);
  CHECK(exchange.dE_rad == 0. && exchange.dN_rad_total == 0.);
}

static void check_frozen_predictor_range(void) {
  const ghl_m1_parameters params = make_params();
  const ghl_m1_neutrino_parameters nu = make_nu_params();
  ghl_metric_quantities metric;
  ghl_initialize_metric(1., 0., 0., 0., 1., 0., 0., 1., 0., 1., &metric);
  const ghl_primitive_quantities rest = { .u0 = 1. };
  const ghl_m1_neutrino_rates rates = { .species = ghl_m1_neutrino_nux,
                                        .opacities_are_energy_squared = true,
                                        .J_eq = 1.,
                                        .n_eq = 1.,
                                        .mean_energy = 1.,
                                        .eta_E = 100.,
                                        .kappa_a_E = 100.,
                                        .kappa_s = .6 * DBL_MAX,
                                        .kappa_tr = .6 * DBL_MAX };
  const ghl_m1_neutrino_state initial = { .E = .5, .N = .5 };
  const double dt = .25;
  ghl_m1_neutrino_state guess;
  /* A grey BE predictor heats to (.5 + 25)/26. At the conserved N=.5
   * the transported scattering opacity there exceeds DBL_MAX. */
  ghl_abort_if_error(ghl_m1_neutrino_frozen_spectral_predictor(
        &params, &nu, &metric, &rest, &rates, dt, &initial, &guess));
  ghl_m1_neutrino_opacities unused;
  CHECK(fabs(guess.E - 25.5 / 26.) < 1.e-9);
  CHECK(ghl_m1_compute_neutrino_spectral_opacities(
              &nu, &rates, guess.E, guess.N, &unused)
        == ghl_error_m1_invalid_state);

  ghl_m1_neutrino_state endpoint;
  ghl_m1_neutrino_exchange exchange;
  ghl_m1_implicit_solve_diagnostics solve_diagnostics;
  ghl_m1_neutrino_diagnostics diagnostics = { 0 };
  ghl_abort_if_error(ghl_m1_solve_neutrino_spectral_update(
        &params, &nu, &metric, &rest, &rates, dt, 1., &initial, &endpoint, &exchange,
        &solve_diagnostics, &diagnostics));
  CHECK(endpoint.E > .5 && endpoint.E < .64 && endpoint.N == initial.N);
  const double energy_balance
        = endpoint.E - initial.E
          - dt * 100. * (1. - 4. * endpoint.E * endpoint.E * endpoint.E);
  CHECK(fabs(energy_balance) < 1.e-9);
  CHECK(exchange.dE_rad == endpoint.E - initial.E && exchange.dN_rad_total == 0.);
  CHECK(diagnostics.source_converged == 1);
}

static ghl_metric_quantities identity_metric(void) {
  ghl_metric_quantities m;
  memset(&m, 0, sizeof(m));
  m.lapse = m.lapseinv = m.sqrt_detgamma = m.detgamma = 1.0;
  m.lapseinv2 = 1.0;
  for(int i = 0; i < 3; ++i) {
    m.gammaDD[i][i] = m.gammaUU[i][i] = 1.0;
  }
  return m;
}

static ghl_primitive_quantities make_prims(void) {
  ghl_primitive_quantities p;
  memset(&p, 0, sizeof(p));
  p.rho = 1.0;
  p.press = 0.1;
  p.eps = 0.1;
  p.Y_e = 0.5;
  p.temperature = 1.0;
  p.entropy = 1.0;
  p.u0 = 1.0;
  return p;
}

/* Manufactured E^2 absorption for testing the coupled backward-Euler solve. */
static ghl_m1_neutrino_rates make_spectral_rates(void) {
  ghl_m1_neutrino_rates r = { 0 };
  r.opacities_are_energy_squared = true;
  r.species = ghl_m1_neutrino_nue;
  r.lepton_weight = 1.0;
  const double mean_energy = 20.0;
  const double n_eq = 1.0;
  const double J_eq = n_eq * mean_energy;
  /* Number absorption: small but not rounded zero relative to n_eq. */
  const double kappa_a_N = 1e-4;
  const double kappa_a_E = 1e-4;
  const double kappa_s = 0;
  r.n_eq = n_eq;
  r.J_eq = J_eq;
  r.mean_energy = mean_energy;
  r.kappa_a_N = r.kappa_a_N_cc = kappa_a_N;
  r.kappa_a_E = kappa_a_E;
  r.kappa_s = kappa_s;
  r.kappa_tr = kappa_a_E + kappa_s;
  r.eta_N = r.eta_N_cc = kappa_a_N * n_eq;
  r.eta_E = kappa_a_E * J_eq;
  return r;
}

/* Call the private branched dispatcher with transported_spectrum=true so the
 * thermalized-number policy guard and the spectral forward pass are both
 * entered from a single boundary. */
static ghl_error_codes_t dispatch_spectral(
      const ghl_m1_parameters *m1,
      const ghl_m1_neutrino_parameters *nu,
      const ghl_metric_quantities *metric,
      const ghl_primitive_quantities *prims,
      const ghl_m1_neutrino_rates *rates,
      double dt,
      double n_b_cons,
      double thermalized_number_threshold,
      const ghl_m1_neutrino_state *state_in,
      ghl_m1_neutrino_state *state_out,
      ghl_m1_neutrino_exchange *exchange,
      ghl_m1_implicit_solve_diagnostics *solve_diag,
      ghl_m1_neutrino_diagnostics *neutrino_diag) {
  *state_out = *state_in;
  *exchange = (ghl_m1_neutrino_exchange){ 0 };
  ghl_m1_initialize_implicit_solve_diagnostics(solve_diag);
  return ghl_m1_solve_neutrino_implicit_homogeneous_update_with_number_policy(
        m1, nu, metric, prims, rates, dt, n_b_cons, thermalized_number_threshold,
        state_in, state_out, exchange, solve_diag, neutrino_diag);
}

static void check_collision_limits(void) {
  ghl_m1_parameters p = make_params();
  ghl_abort_if_error(ghl_m1_set_state_admission(ghl_m1_state_admission_positive, &p));
  const ghl_metric_quantities g = identity_metric();
  ghl_primitive_quantities fluid = make_prims();
  ghl_m1_neutrino_parameters nu[3] = { 0 };
  ghl_m1_neutrino_rates rates[3] = { 0 };
  ghl_m1_neutrino_state state[3] = { 0 }, out;
  for(int s = 0; s < 3; ++s) {
    rates[s].species = (ghl_m1_neutrino_species_t)s;
    rates[s].lepton_weight = s == 0 ? 1. : s == 1 ? -1. : 0.;
    rates[s].mean_energy = 1.;
  }
  ghl_m1_neutrino_collision_rhs rhs[3];
  ghl_m1_neutrino_collision_rhs jac[ghl_m1_neutrino_radiation_unknown_count][3];
  bool valid[ghl_m1_neutrino_radiation_unknown_count];
  ghl_m1_neutrino_collision_prepared prepared;
  ghl_abort_if_error(ghl_m1_compute_neutrino_collision_rhs_prepared(
        &p, nu, &g, &fluid, state, rates, rhs, &prepared));
  feclearexcept(FE_INVALID | FE_DIVBYZERO);
  ghl_abort_if_error(ghl_m1_compute_neutrino_collision_radiation_jacobian_prepared(
        &p, nu, &g, &fluid, state, rates, &prepared, jac, valid));
  CHECK(!fetestexcept(FE_INVALID | FE_DIVBYZERO));
  for(int i = 0; i < ghl_m1_neutrino_radiation_unknown_count; ++i) {
    CHECK(!valid[i]);
  }

  ghl_m1_neutrino_exchange exchange;
  ghl_m1_implicit_solve_diagnostics sd;
  ghl_m1_neutrino_diagnostics nd = { 0 };
  nu[0].transported_spectrum = true;
  rates[0].kappa_s = rates[0].kappa_s_energy_squared = rates[0].kappa_tr = 1.;
  CHECK(ghl_m1_solve_neutrino_implicit_homogeneous_update(
              &p, nu, &g, &fluid, rates, 1., 1., state, &out, &exchange, &sd, &nd)
        == ghl_success);
  CHECK(out.E == 0. && out.N == 0. && exchange.dYe_matter == 0.);

  nu[0].enforce_mean_energy_bounds = true;
  nu[0].mean_energy_min = NAN;
  CHECK(ghl_m1_solve_neutrino_implicit_homogeneous_update(
              &p, nu, &g, &fluid, rates, 1., 1., state, &out, &exchange, &sd, &nd)
        == ghl_error_m1_invalid_state);
  CHECK(out.E == 0. && out.N == 0. && exchange.dE_rad == 0.);
  nu[0].enforce_mean_energy_bounds = false;
  nu[0].mean_energy_min = 0.;

  /* A representable LTE number may have an energy below binary64. */
  rates[0].n_eq = rates[0].mean_energy = DBL_MIN;
  CHECK(ghl_m1_validate_neutrino_rates(rates, NULL) == ghl_success);
  CHECK(ghl_m1_solve_neutrino_implicit_homogeneous_update(
              &p, nu, &g, &fluid, rates, 1., 1., state, &out, &exchange, &sd, &nd)
        == ghl_error_m1_invalid_state);
  CHECK(out.E == 0. && out.N == 0. && exchange.dE_rad == 0.);
  rates[0].mean_energy = 1.;

  /* The scaled number 7/25 cannot round trip to exactly seven. */
  rates[0].n_eq = rates[0].J_eq = 25.;
  state[0] = (ghl_m1_neutrino_state){ .N = 7., .E = 7., .F = { 1., 0., 0. } };
  ghl_abort_if_error(ghl_m1_solve_neutrino_implicit_homogeneous_update(
        &p, nu, &g, &fluid, rates, 1., 1., state, &out, &exchange, &sd, &nd));
  CHECK(out.F[0] < state[0].F[0] && out.N == state[0].N && out.E == state[0].E);
  CHECK(exchange.dN_rad_total == 0. && exchange.dL_rad_cc == 0.
        && exchange.dYe_matter == 0.);

  /* A nonfinite accumulated repair budget must not publish either
   * solution, even if Newton has already converged. */
  for(int spectral = 0; spectral < 2; ++spectral) {
    nu[0].transported_spectrum = spectral;
    nd = (ghl_m1_neutrino_diagnostics){ .repair_dE = INFINITY };
    CHECK(ghl_m1_solve_neutrino_implicit_homogeneous_update(
                &p, nu, &g, &fluid, rates, 1., 1., state, &out, &exchange, &sd, &nd)
          == ghl_error_m1_invalid_state);
    CHECK(nd.source_failures == 1 && !nd.source_converged);
    CHECK(out.F[0] == state[0].F[0] && exchange.dF_rad[0] == 0.);
  }

  /* Strict NEPS material lookup fails independently of substep length. */
  ghl_m1_neutrino_rates *heavy = &rates[2];
  heavy->inelastic_scattering = true;
  heavy->spectral = (ghl_m1_neutrino_spectral_data){ .available = true,
                                                     .temperature_MeV = 3.,
                                                     .mu_e_MeV = 300. };
  ghl_abort_if_error(ghl_m1_neutrino_inelastic_equilibrium_moments(
        3., 0., 4., &heavy->n_eq, &heavy->J_eq));
  heavy->mean_energy = heavy->J_eq / heavy->n_eq;
  state[2] = (ghl_m1_neutrino_state){ .N = heavy->n_eq, .E = heavy->J_eq };
  nd = (ghl_m1_neutrino_diagnostics){ 0 };
  CHECK(ghl_m1_solve_neutrino_implicit_homogeneous_update(
              &p, nu + 2, &g, &fluid, heavy, 1., 1., state + 2, &out, &exchange, &sd,
              &nd)
        == ghl_error_m1_microphysics_failure);
  CHECK(nd.source_failures == 1 && !nd.source_terminal_fallbacks
        && sd.fallback_substeps == 1);
  CHECK(out.N == state[2].N && out.E == state[2].E && exchange.dE_rad == 0.);

  /* An opposing beam has exact number velocity -1 even for a fast fluid. */
  heavy->inelastic_scattering = false;
  nu[0].transported_spectrum = false;
  p.epsilon_c = 1.e-18;
  fluid.vU[0] = .9988;
  fluid.u0 = 1. / sqrt((1. - fluid.vU[0]) * (1. + fluid.vU[0]));
  state[0] = (ghl_m1_neutrino_state){ .N = 1., .E = 1., .F = { -1., 0., 0. } };
  state[1] = state[2] = state[0];
  CHECK(ghl_m1_compute_neutrino_collision_rhs_prepared(
              &p, nu, &g, &fluid, state, rates, rhs, &prepared)
        == ghl_success);
  CHECK(fabs(prepared.species[0].Gamma_N * fluid.u0 * (1. + fluid.vU[0]) - 1.) < 1.e-14);
}

int main(void) {
  check_collision_limits();
  check_stiff_spectral_failure();
  check_frozen_predictor_range();
  const ghl_m1_parameters m1 = make_params();
  const ghl_m1_neutrino_parameters nu = make_nu_params();
  const ghl_metric_quantities metric = identity_metric();
  const ghl_primitive_quantities prims = make_prims();
  const ghl_m1_neutrino_rates rates = make_spectral_rates();

  const ghl_m1_neutrino_state state_in
        = { .E = 1.5 * rates.J_eq, .F = { 0, 0, 0 }, .N = 1.5 * rates.n_eq };

  {
    const ghl_m1_neutrino_state saved = { .E = -1., .N = -2. };
    ghl_m1_neutrino_state state_out = saved;
    ghl_m1_neutrino_exchange exchange = { .dE_rad = -3. };
    ghl_m1_implicit_solve_diagnostics sd;
    ghl_m1_neutrino_diagnostics nd = { 0 };
    /* Missing arguments must give an error before touching outputs. */
    for(int missing = 0; missing < 10; ++missing) {
      CHECK(ghl_m1_solve_neutrino_spectral_update(
                  missing == 0 ? NULL : &m1, missing == 1 ? NULL : &nu,
                  missing == 2 ? NULL : &metric, missing == 3 ? NULL : &prims,
                  missing == 4 ? NULL : &rates, .1, 1.0, missing == 5 ? NULL : &state_in,
                  missing == 6 ? NULL : &state_out, missing == 7 ? NULL : &exchange,
                  missing == 8 ? NULL : &sd, missing == 9 ? NULL : &nd)
            == ghl_error_m1_null_pointer);
      CHECK(!memcmp(&state_out, &saved, sizeof saved));
      CHECK(exchange.dE_rad == -3. && nd.source_failures == 0);
    }

    const double invalid_step[][2]
          = { { NAN, 1.0 }, { -1.0, 1.0 }, { .1, NAN }, { .1, 0.0 } };
    for(size_t i = 0; i < sizeof invalid_step / sizeof invalid_step[0]; ++i) {
      nd = (ghl_m1_neutrino_diagnostics){ 0 };
      CHECK(ghl_m1_solve_neutrino_spectral_update(
                  &m1, &nu, &metric, &prims, &rates, invalid_step[i][0],
                  invalid_step[i][1], &state_in, &state_out, &exchange, &sd, &nd)
            == ghl_error_m1_invalid_state);
      CHECK(!memcmp(&state_out, &state_in, sizeof state_in));
      CHECK(exchange.dE_rad == 0. && nd.source_failures == 1);
    }

    for(int component = 0; component < 2; ++component) {
      const double invalid_metric_values[] = { NAN, 0.0 };
      for(size_t i = 0;
          i < sizeof invalid_metric_values / sizeof invalid_metric_values[0]; ++i) {
        ghl_metric_quantities bad = metric;
        double *value = component == 0 ? &bad.lapse : &bad.sqrt_detgamma;
        *value = invalid_metric_values[i];
        nd = (ghl_m1_neutrino_diagnostics){ 0 };
        CHECK(ghl_m1_solve_neutrino_spectral_update(
                    &m1, &nu, &bad, &prims, &rates, .1, 1.0, &state_in, &state_out,
                    &exchange, &sd, &nd)
              == ghl_error_m1_invalid_metric);
        CHECK(!memcmp(&state_out, &state_in, sizeof state_in));
        CHECK(exchange.dE_rad == 0. && nd.source_failures == 1);
      }
    }
    ghl_m1_neutrino_rates bad_rates = rates;
    bad_rates.eta_E = -1.0;
    nd = (ghl_m1_neutrino_diagnostics){ 0 };
    CHECK(ghl_m1_solve_neutrino_spectral_update(
                &m1, &nu, &metric, &prims, &bad_rates, .1, 1.0, &state_in, &state_out,
                &exchange, &sd, &nd)
          == ghl_error_m1_microphysics_failure);
    CHECK(!memcmp(&state_out, &state_in, sizeof state_in));
    CHECK(exchange.dE_rad == 0. && nd.source_failures == 1);
  }

  /* (a) Primary convergence: small dt, spectral rates, room-temperature beam
   * state. Spectral path must converge in one Newton step. */
  {
    ghl_m1_neutrino_state state_out;
    ghl_m1_neutrino_exchange exchange;
    ghl_m1_implicit_solve_diagnostics sd;
    ghl_m1_neutrino_diagnostics nd = { 0 };
    CHECK(dispatch_spectral(
                &m1, &nu, &metric, &prims, &rates, 1.0e-3, 1.0, -1.0 /* disabled */,
                &state_in, &state_out, &exchange, &sd, &nd)
          == ghl_success);
    CHECK(nd.source_converged == 1);
    CHECK(nd.source_failures == 0);
    CHECK(isfinite(state_out.N) && isfinite(state_out.E));
    CHECK(state_out.N >= nu.N_floor && state_out.E >= m1.E_floor);
    CHECK(isfinite(exchange.dN_rad_total) && isfinite(exchange.dE_rad));
    /* Thermalized projection must not be consulted on the spectral path. */
    CHECK((sd.solution_path_flags & ghl_m1_solution_path_endpoint_acceptance) != 0);
    if(failures) {
      return 1;
    }

    /* At fluid rest J = E. A floor between the initial and cooled energies
     * admits the initial current and rejects the converged endpoint. */
    CHECK(state_out.E < state_in.E);
    ghl_m1_neutrino_parameters strict_nu = nu;
    strict_nu.J_floor = 0.5 * (state_in.E + state_out.E);
    nd = (ghl_m1_neutrino_diagnostics){ 0 };
    CHECK(dispatch_spectral(
                &m1, &strict_nu, &metric, &prims, &rates, 1.0e-3, 1.0, -1.0, &state_in,
                &state_out, &exchange, &sd, &nd)
          == ghl_error_m1_invalid_state);
    CHECK(nd.source_failures == 1 && nd.source_converged == 0);
    CHECK(memcmp(&state_out, &state_in, sizeof state_out) == 0);
    CHECK(exchange.dE_rad == 0.0 && exchange.dN_rad_total == 0.0);
  }

  /* Equal E and N relaxation rates preserve E/N=mean_energy exactly at
   * fluid rest. The spectral opacity then stays at its LTE normalization,
   * giving an independent scalar backward-Euler solution at this dt. */
  {
    ghl_m1_neutrino_state state_out;
    ghl_m1_neutrino_exchange exchange;
    ghl_m1_implicit_solve_diagnostics sd;
    ghl_m1_neutrino_diagnostics nd = { 0 };
    const ghl_error_codes_t flags = dispatch_spectral(
          &m1, &nu, &metric, &prims, &rates, 1.5, 1.0, -1.0, &state_in, &state_out,
          &exchange, &sd, &nd);
    ghl_abort_if_error(flags);
    CHECK(nd.source_converged == 1);
    CHECK(fabs(state_out.N
               - (state_in.N + 1.5 * rates.eta_N) / (1 + 1.5 * rates.kappa_a_N))
          < 1.e-9);
    CHECK(fabs(state_out.E
               - (state_in.E + 1.5 * rates.eta_E) / (1 + 1.5 * rates.kappa_a_E))
          < 1.e-8);
  }

  /* Repeat the independent BE endpoint at a larger dt. Do not assert
   * backtracking/substepping merely from timestep size. */
  {
    ghl_m1_neutrino_state state_out;
    ghl_m1_neutrino_exchange exchange;
    ghl_m1_implicit_solve_diagnostics sd;
    ghl_m1_neutrino_diagnostics nd = { 0 };
    CHECK(dispatch_spectral(
                &m1, &nu, &metric, &prims, &rates, 100.0, 1.0, -1.0, &state_in,
                &state_out, &exchange, &sd, &nd)
          == ghl_success);
    CHECK(fabs(state_out.N
               - (state_in.N + 100 * rates.eta_N) / (1 + 100 * rates.kappa_a_N))
          < 1.e-9);
    CHECK(fabs(state_out.E
               - (state_in.E + 100 * rates.eta_E) / (1 + 100 * rates.kappa_a_E))
          < 1.e-8);
  }

  /* (d) Invalid-state branch: non-finite N in the incoming densitized state
   * hard-rejects transactionally and hits the spectral-path guard. */
  {
    const ghl_m1_neutrino_state bad_in
          = { .E = 1.5 * rates.J_eq, .F = { 0, 0, 0 }, .N = NAN };
    ghl_m1_neutrino_state state_out;
    ghl_m1_neutrino_exchange exchange;
    ghl_m1_implicit_solve_diagnostics sd;
    ghl_m1_neutrino_diagnostics nd = { 0 };
    const ghl_m1_neutrino_state sentinel_in = bad_in;
    state_out = sentinel_in;
    CHECK(dispatch_spectral(
                &m1, &nu, &metric, &prims, &rates, 1.0e-3, 1.0, -1.0, &bad_in,
                &state_out, &exchange, &sd, &nd)
          != ghl_success);
    CHECK(memcmp(&state_out, &sentinel_in, sizeof(state_out)) == 0);
    exchange = (ghl_m1_neutrino_exchange){ 0 };
    CHECK(nd.source_failures == 1);
  }

  /* (e) Terminal failure path: zero Newton budget forces the doubling loop
   * to exhaust and land on the terminal_no_update branch. The production
   * code still derives current/diag and publishes state_out = state_transport
   * with terminal flag before returning error. */
  {
    ghl_m1_parameters stiff_m1 = m1;
    stiff_m1.newton_max_iterations = 0;
    ghl_m1_neutrino_state state_out;
    ghl_m1_neutrino_exchange exchange;
    ghl_m1_implicit_solve_diagnostics sd;
    ghl_m1_neutrino_diagnostics nd = { 0 };
    const ghl_m1_neutrino_state in = state_in;
    state_out = in;
    CHECK(dispatch_spectral(
                &stiff_m1, &nu, &metric, &prims, &rates, 1.0, 1.0, -1.0, &in, &state_out,
                &exchange, &sd, &nd)
          == ghl_error_m1_implicit_terminal_fallback);
    CHECK((sd.solution_path_flags & ghl_m1_solution_path_terminal_failure) != 0);
    CHECK(nd.source_terminal_fallbacks == 1);
    CHECK(memcmp(&state_out, &in, sizeof(state_out)) == 0);
  }

  /* (f) Thermalized-projection guard: nonnegative or non-finite threshold
   * is forbidden when transported_spectrum=true and hard-rejects with
   * ghl_error_m1_invalid_state, covering implicit_solve.c:546-553. */
  {
    ghl_m1_neutrino_state state_out;
    ghl_m1_neutrino_exchange exchange;
    ghl_m1_implicit_solve_diagnostics sd;
    ghl_m1_neutrino_diagnostics nd = { 0 };
    state_out = state_in;
    CHECK(dispatch_spectral(
                &m1, &nu, &metric, &prims, &rates, 1.0e-3, 1.0,
                0.0 /* thermalized threshold >= 0 */, &state_in, &state_out, &exchange,
                &sd, &nd)
          == ghl_error_m1_invalid_state);
    exchange = (ghl_m1_neutrino_exchange){ 0 };
    state_out = state_in;
    nd = (ghl_m1_neutrino_diagnostics){ 0 };
    CHECK(dispatch_spectral(
                &m1, &nu, &metric, &prims, &rates, 1.0e-3, 1.0,
                NAN /* nonfinite threshold rejected too */, &state_in, &state_out,
                &exchange, &sd, &nd)
          == ghl_error_m1_invalid_state);
  }

  /* A finite coordinate duration can overflow after lapse scaling.
   * Validate it before starting a solve or publishing any exchange. */
  {
    ghl_m1_neutrino_state state_out = state_in;
    ghl_m1_neutrino_exchange exchange;
    ghl_m1_implicit_solve_diagnostics sd;
    ghl_m1_neutrino_diagnostics nd = { 0 };
    CHECK(ghl_m1_solve_neutrino_spectral_update(
                &m1, &nu, NULL, &prims, &rates, .1, 1., &state_in, &state_out, &exchange,
                &sd, &nd)
          == ghl_error_m1_null_pointer);
    CHECK(nd.source_failures == 0);
    ghl_metric_quantities scaled_time;
    ghl_initialize_metric(2., 0., 0., 0., 1., 0., 0., 1., 0., 1., &scaled_time);
    ghl_primitive_quantities at_rest = prims;
    at_rest.u0 = .5;
    CHECK(dispatch_spectral(
                &m1, &nu, &scaled_time, &at_rest, &rates, DBL_MAX, 1., -1., &state_in,
                &state_out, &exchange, &sd, &nd)
          == ghl_error_m1_invalid_state);
    CHECK(nd.source_failures == 1 && exchange.dE_rad == 0.
          && exchange.dN_rad_total == 0.);
    CHECK(!memcmp(&state_out, &state_in, sizeof state_out));
  }

  /* Both particle densities are zero. The Newton solver can use E divided
   * by the equilibrium mean to scale the number variable. The zero number
   * residual can still converge when its absolute tolerance rounds to zero. */
  {
    ghl_m1_parameters tight = m1;
    ghl_abort_if_error(ghl_m1_set_newton_tolerances(1.e-10, nextafter(0., 1.), &tight));
    const ghl_m1_neutrino_parameters grey = { 0 };
    const ghl_m1_neutrino_rates heavy
          = { .species = ghl_m1_neutrino_nux,
              .mean_energy = 3.,
              .inelastic_scattering = true,
              .omit_inelastic_outside_radiation_domain = true,
              .spectral = { .available = true, .temperature_MeV = 3. } };
    const ghl_m1_neutrino_state depleted = { .E = 3. };
    ghl_m1_neutrino_state state_out;
    ghl_m1_neutrino_exchange exchange;
    ghl_m1_implicit_solve_diagnostics sd;
    ghl_m1_neutrino_diagnostics nd = { 0 };
    CHECK(dispatch_spectral(
                &tight, &grey, &metric, &prims, &heavy, .1, 1., -1., &depleted,
                &state_out, &exchange, &sd, &nd)
          == ghl_success);
    CHECK(nd.source_converged == 1 && exchange.dE_rad == 0.
          && exchange.dN_rad_total == 0.);
    CHECK(!memcmp(&state_out, &depleted, sizeof state_out));
  }

  /* The thermal retry is reserved for radiation that is being heated.
   * With Newton iterations disabled, a cooling spectrum must roll back. */
  {
    ghl_m1_parameters limited = m1;
    ghl_abort_if_error(ghl_m1_set_newton_tolerances(1.e-12, 1.e-30, &limited));
    limited.newton_max_iterations = 0;
    const ghl_m1_neutrino_parameters grey = { .Gamma_N_floor = 1.e-14 };
    ghl_m1_neutrino_rates heavy
          = { .species = ghl_m1_neutrino_nux,
              .inelastic_scattering = true,
              .spectral = { .available = true, .temperature_MeV = 3., .mu_e_MeV = 6. } };
    ghl_abort_if_error(ghl_m1_neutrino_inelastic_equilibrium_moments(
          heavy.spectral.temperature_MeV, 0., 4, &heavy.n_eq, &heavy.J_eq));
    heavy.mean_energy = heavy.J_eq / heavy.n_eq;
    const ghl_m1_neutrino_state hot = { .E = 1.2 * heavy.J_eq, .N = heavy.n_eq };
    ghl_m1_neutrino_inelastic_coefficients coefficients = { 0 };
    ghl_abort_if_error(ghl_m1_compute_neutrino_inelastic_coefficients(
          &heavy, hot.E, hot.N, &coefficients));
    CHECK(coefficients.energy_source < 0.0 && coefficients.energy_relaxation > 0.0);
    ghl_m1_neutrino_state state_out;
    ghl_m1_neutrino_exchange exchange;
    ghl_m1_implicit_solve_diagnostics sd;
    ghl_m1_neutrino_diagnostics nd = { 0 };
    CHECK(dispatch_spectral(
                &limited, &grey, &metric, &prims, &heavy,
                1. / coefficients.energy_relaxation, 1., -1., &hot, &state_out,
                &exchange, &sd, &nd)
          == ghl_error_m1_implicit_terminal_fallback);
    CHECK(nd.source_terminal_fallbacks == 1);
    CHECK((sd.solution_path_flags & ghl_m1_solution_path_terminal_failure) != 0);
    CHECK(!memcmp(&state_out, &hot, sizeof state_out));
    CHECK(exchange.dE_rad == 0.0 && exchange.dN_rad_total == 0.0);
  }

  /* Elastic scattering at rest conserves E and N. The backward-Euler
   * flux remains representable even when dt times opacity overflows. */
  {
    static const struct {
      double kappa_s, dt, number;
    } elastic_cases[] = { { 1e2, 1.0, 1.0 },
                          { 1e10, 1.0, 1.0 },
                          { 1e305, 1e2, 1.0 },
                          { 1e305, 1e6, 1.0 },
                          { 1e305, 1e6, 0.5 } };
    for(size_t i_case = 0; i_case < sizeof elastic_cases / sizeof elastic_cases[0];
        ++i_case) {
      const ghl_m1_neutrino_rates elastic
            = { .species = ghl_m1_neutrino_nux,
                .opacities_are_energy_squared = true,
                .n_eq = 1.0,
                .J_eq = 1.0,
                .mean_energy = 1.0,
                .kappa_s = elastic_cases[i_case].kappa_s,
                .kappa_tr = elastic_cases[i_case].kappa_s };
      const ghl_m1_neutrino_state elastic_in
            = { .E = 1.0, .F = { 0.2, -0.2, 0.0 }, .N = elastic_cases[i_case].number };
      ghl_m1_neutrino_state state_out;
      ghl_m1_neutrino_exchange exchange;
      ghl_m1_neutrino_source_diagnostics src = { 0 };
      ghl_m1_neutrino_diagnostics nd = { 0 };
      CHECK(ghl_m1_solve_neutrino_source_update(
                  NULL, &m1, &nu, &metric, &prims, &elastic, &elastic_in, &elastic_in,
                  elastic_cases[i_case].dt, 1.0, &state_out, &exchange, &src, &nd)
            == ghl_success);
      /* At rest kappa_eff / kappa_s is the squared ratio of mean energies.
       * Divide through by kappa_eff to keep the reference in binary64 range. */
      const double mean_ratio = elastic_in.E / (elastic_in.N * elastic.mean_energy);
      const double opacity = elastic.kappa_s * mean_ratio * mean_ratio;
      const double expected
            = (elastic_in.F[0] / opacity) / (elastic_cases[i_case].dt + 1.0 / opacity);
      CHECK(state_out.E == elastic_in.E && state_out.N == elastic_in.N);
      CHECK(expected > 0.0 && fabs(state_out.F[0] / expected - 1.0) <= 1e-9);
      CHECK(fabs(state_out.F[1] / expected + 1.0) <= 1e-9 && state_out.F[2] == 0.0);
      CHECK((src.implicit.solution_path_flags & ghl_m1_solution_path_terminal_failure)
            == 0);
      CHECK(src.implicit.fallback_substeps == 1);
      CHECK(nd.source_converged == 1 && nd.source_failures == 0
            && nd.source_terminal_fallbacks == 0);
      CHECK(exchange.dE_rad == 0.0 && exchange.dN_rad_total == 0.0);
    }
  }

  if(failures) {
    return 1;
  }
  puts("Spectral solve dispatch checks passed");
  return 0;
}
