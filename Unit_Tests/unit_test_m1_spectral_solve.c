/* Exercise the coupled transported-spectrum solve and its thermalized
 * source dispatch with finite inputs and the compiled production kernels. */

#if defined(__linux__)
#define _GNU_SOURCE
#endif
#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_spectral_solve.h"
#include "../GRHayL/Radiation/ghl_m1_utils.h"
#include "ghl_m1.h"
#include "m1_test_prng.h"

#include <fenv.h>
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

static int failures;
#define CHECK(condition)                                           \
  do {                                                             \
    if(!(condition)) {                                             \
      fprintf(stderr, "FAIL line %d: %s\n", __LINE__, #condition); \
      ++failures;                                                  \
    }                                                              \
  } while(0)

static ghl_m1_parameters make_params(void) {
  ghl_m1_parameters p;
  memset(&p, 0, sizeof(p));
  CHECK(ghl_m1_initialize(1.e-10, 1.e-12, 1.e-6, 1.e-7, 1.e-12, 40, 1.e-10, &p)
        == ghl_success);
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

/* Charged-current rates with a spectral kernel present but opacities not yet
 * resolved. Cold degenerate gas: the dilute-recovery closure remains finite
 * and Newton converge with backward Euler in one step for dt below the
 * linearization floor. */
static ghl_m1_neutrino_rates make_spectral_rates(double eta, double T) {
  ghl_m1_neutrino_rates r = { 0 };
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
  r.spectral = (ghl_m1_neutrino_spectral_data){ .available = true,
                                                .temperature_MeV = T,
                                                .mu_e_MeV = 0.0,
                                                .reaction_shift_MeV = -80.0,
                                                .eta = eta,
                                                .target_absorption = 1.0,
                                                .sign = 1,
                                                .use_decay = true };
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

int main(void) {
  const ghl_m1_parameters m1 = make_params();
  const ghl_m1_neutrino_parameters nu = make_nu_params();
  const ghl_metric_quantities metric = identity_metric();
  const ghl_primitive_quantities prims = make_prims();
  const ghl_m1_neutrino_rates rates = make_spectral_rates(500.0, 0.1);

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
    CHECK(flags == ghl_success);
    CHECK(nd.source_converged == 1);
    CHECK(fabs(state_out.N
               - (state_in.N + 1.5 * rates.eta_N) / (1 + 1.5 * rates.kappa_a_N))
          < 1.e-9);
    CHECK(fabs(state_out.E
               - (state_in.E + 1.5 * rates.eta_E) / (1 + 1.5 * rates.kappa_a_E))
          < 1.e-8);
    (void)flags;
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
    CHECK(ghl_m1_set_newton_tolerances(1.e-10, nextafter(0., 1.), &tight)
          == ghl_success);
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

  /* Elastic scattering at rest conserves E and N. The backward-Euler
   * flux remains representable even when dt times opacity overflows. */
  {
    static const struct {
      double kappa_s, dt, number;
    } elastic_cases[]
          = { { 1e2, 1.0, 1.0 }, { 1e10, 1.0, 1.0 }, { 1e305, 1e2, 1.0 },
              { 1e305, 1e6, 1.0 }, { 1e305, 1e6, 0.5 } };
    for(size_t i_case = 0; i_case < sizeof elastic_cases / sizeof elastic_cases[0];
        ++i_case) {
      const ghl_m1_neutrino_rates elastic
            = { .species = ghl_m1_neutrino_nux,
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
      const double expected = (elastic_in.F[0] / opacity)
                              / (elastic_cases[i_case].dt + 1.0 / opacity);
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
