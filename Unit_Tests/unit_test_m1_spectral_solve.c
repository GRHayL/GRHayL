/*
 * Gap-closure: exercise the transported-spectrum coupled solver
 * (ghl_m1_neutrino_spectral_solve.c) and the thermalized-projection dispatch
 * branch in ghl_m1_neutrino_implicit_solve.c:546-553.
 *
 * Coverage targets per UNCOVERED_INVENTORY.md (2026-11-04 baseline
 * union=5909, uncovered=526): the spectral_solve static cluster (unpack,
 * pack, residual, merit, linear_step, jacobian, solve_step) and
 * ghl_m1_solve_neutrino_spectral_update entry/exit paths.
 *
 * Methods drive the production entry points with synthetic finite inputs
 * within documented contracts. No fault injection and no mocks.
 */

#if defined(__linux__)
#define _GNU_SOURCE
#endif
#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_implicit.h"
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
#define CHECK(condition) do { if(!(condition)) { \
  fprintf(stderr, "FAIL line %d: %s\n", __LINE__, #condition); ++failures; \
} } while(0)

static ghl_m1_parameters make_params(void) {
  ghl_m1_parameters p;
  memset(&p, 0, sizeof(p));
  CHECK(ghl_m1_initialize(1.e-10,1.e-12,1.e-6,1.e-7,1.e-12,40,1.e-10,&p)==ghl_success);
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
  return (ghl_m1_neutrino_parameters){
    .N_floor = 1.0e-12,
    .mean_energy_min = 0.0,
    .mean_energy_max = 0.0,
    .enforce_mean_energy_bounds = 0,
    .J_floor = 1.0e-14,
    .Gamma_N_floor = 1.0e-12,
    .transported_spectrum = true
  };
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
  p.rho = 1.0; p.press = 0.1; p.eps = 0.1; p.Y_e = 0.5;
  p.temperature = 1.0; p.entropy = 1.0;
  p.u0 = 1.0;
  return p;
}

/* Charged-current rates with a spectral kernel present but opacities not yet
 * resolved. Cold degenerate gas: the dilute-recovery closure remains finite
 * and Newton converge with backward Euler in one step for dt below the
 * linearization floor. */
static ghl_m1_neutrino_rates make_spectral_rates(double eta, double T) {
  ghl_m1_neutrino_rates r = {0};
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
  r.spectral = (ghl_m1_neutrino_spectral_data){
    .available = true,
    .temperature_MeV = T,
    .mu_e_MeV = 0.0,
    .reaction_shift_MeV = -80.0,
    .eta = eta,
    .target_absorption = 1.0,
    .sign = 1,
    .massive_phase = true,
    .has_absorption_scale = true,
    .log_absorption_scale = 0.0
  };
  return r;
}

/* Call the private branched dispatcher with transported_spectrum=true so the
 * thermalized-number policy guard and the spectral forward pass are both
 * entered from a single boundary. */
static ghl_error_codes_t dispatch_spectral(
      const ghl_m1_parameters *m1, const ghl_m1_neutrino_parameters *nu,
      const ghl_metric_quantities *metric, const ghl_primitive_quantities *prims,
      const ghl_m1_neutrino_rates *rates, double dt, double n_b_cons,
      double thermalized_number_threshold, const ghl_m1_neutrino_state *state_in,
      ghl_m1_neutrino_state *state_out, ghl_m1_neutrino_exchange *exchange,
      ghl_m1_implicit_solve_diagnostics *solve_diag,
      ghl_m1_neutrino_diagnostics *neutrino_diag) {
  *state_out = *state_in;
  *exchange = (ghl_m1_neutrino_exchange){ 0 };
  ghl_m1_initialize_implicit_solve_diagnostics(solve_diag);
  return ghl_m1_solve_neutrino_implicit_homogeneous_update_with_number_policy(
        m1, nu, metric, prims, rates, dt, n_b_cons,
        thermalized_number_threshold, state_in, state_out, exchange,
        solve_diag, neutrino_diag);
}

int main(void) {
  const ghl_m1_parameters m1 = make_params();
  const ghl_m1_neutrino_parameters nu = make_nu_params();
  const ghl_metric_quantities metric = identity_metric();
  const ghl_primitive_quantities prims = make_prims();
  const ghl_m1_neutrino_rates rates = make_spectral_rates(500.0, 0.1);

  const ghl_m1_neutrino_state state_in = {
    .E = 1.5 * rates.J_eq, .F = {0, 0, 0}, .N = 1.5 * rates.n_eq
  };

  /* (a) Primary convergence: small dt, spectral rates, room-temperature beam
   * state. Spectral path must converge in one Newton step. */
  {
    ghl_m1_neutrino_state state_out;
    ghl_m1_neutrino_exchange exchange;
    ghl_m1_implicit_solve_diagnostics sd;
    ghl_m1_neutrino_diagnostics nd = {0};
    CHECK(dispatch_spectral(&m1, &nu, &metric, &prims, &rates, 1.0e-3, 1.0,
          -1.0 /* disabled */, &state_in, &state_out, &exchange, &sd, &nd)
              == ghl_success);
    CHECK(nd.source_converged == 1);
    CHECK(nd.source_failures == 0);
    CHECK(isfinite(state_out.N) && isfinite(state_out.E));
    CHECK(state_out.N >= nu.N_floor && state_out.E >= m1.E_floor);
    CHECK(isfinite(exchange.dN_rad_total) && isfinite(exchange.dE_rad));
    /* Thermalized projection must not be consulted on the spectral path. */
    CHECK((sd.solution_path_flags & ghl_m1_solution_path_endpoint_acceptance) != 0);
    if(failures) return 1;
  }

  /* Equal E and N relaxation rates preserve E/N=mean_energy exactly at
   * fluid rest. The spectral opacity then stays at its LTE normalization,
   * giving an independent scalar backward-Euler solution at this dt. */
  {
    ghl_m1_neutrino_state state_out;
    ghl_m1_neutrino_exchange exchange;
    ghl_m1_implicit_solve_diagnostics sd;
    ghl_m1_neutrino_diagnostics nd = {0};
    const ghl_error_codes_t flags =
      dispatch_spectral(&m1, &nu, &metric, &prims, &rates, 1.5, 1.0, -1.0,
                        &state_in, &state_out, &exchange, &sd, &nd);
    CHECK(flags == ghl_success);
    CHECK(nd.source_converged == 1);
    CHECK(fabs(state_out.N-(state_in.N+1.5*rates.eta_N)/(1+1.5*rates.kappa_a_N))<1.e-9);
    CHECK(fabs(state_out.E-(state_in.E+1.5*rates.eta_E)/(1+1.5*rates.kappa_a_E))<1.e-8);
    (void)flags;
  }

  /* Repeat the independent BE endpoint at a larger dt. Do not assert
   * backtracking/substepping merely from timestep size. */
  {
    ghl_m1_neutrino_state state_out;
    ghl_m1_neutrino_exchange exchange;
    ghl_m1_implicit_solve_diagnostics sd;
    ghl_m1_neutrino_diagnostics nd = {0};
    CHECK(dispatch_spectral(&m1, &nu, &metric, &prims, &rates, 100.0, 1.0,
          -1.0, &state_in, &state_out, &exchange, &sd, &nd) == ghl_success);
    CHECK(fabs(state_out.N-(state_in.N+100*rates.eta_N)/(1+100*rates.kappa_a_N))<1.e-9);
    CHECK(fabs(state_out.E-(state_in.E+100*rates.eta_E)/(1+100*rates.kappa_a_E))<1.e-8);
  }

  /* (d) Invalid-state branch: non-finite N in the incoming densitized state
   * hard-rejects transactionally and hits the spectral-path guard. */
  {
    const ghl_m1_neutrino_state bad_in = {
      .E = 1.5 * rates.J_eq, .F = {0, 0, 0}, .N = NAN
    };
    ghl_m1_neutrino_state state_out;
    ghl_m1_neutrino_exchange exchange;
    ghl_m1_implicit_solve_diagnostics sd;
    ghl_m1_neutrino_diagnostics nd = {0};
    const ghl_m1_neutrino_state sentinel_in = bad_in;
    state_out = sentinel_in;
    CHECK(dispatch_spectral(&m1, &nu, &metric, &prims, &rates, 1.0e-3, 1.0,
          -1.0, &bad_in, &state_out, &exchange, &sd, &nd) != ghl_success);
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
    ghl_m1_neutrino_diagnostics nd = {0};
    const ghl_m1_neutrino_state in = state_in;
    state_out = in;
    CHECK(dispatch_spectral(&stiff_m1, &nu, &metric, &prims, &rates, 1.0, 1.0,
          -1.0, &in, &state_out, &exchange, &sd, &nd)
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
    ghl_m1_neutrino_diagnostics nd = {0};
    state_out = state_in;
    CHECK(dispatch_spectral(&m1, &nu, &metric, &prims, &rates, 1.0e-3, 1.0,
          0.0 /* thermalized threshold >= 0 */, &state_in, &state_out,
          &exchange, &sd, &nd) == ghl_error_m1_invalid_state);
    exchange = (ghl_m1_neutrino_exchange){ 0 }; state_out = state_in;
    nd = (ghl_m1_neutrino_diagnostics){0};
    CHECK(dispatch_spectral(&m1, &nu, &metric, &prims, &rates, 1.0e-3, 1.0,
          NAN /* nonfinite threshold rejected too */, &state_in, &state_out,
          &exchange, &sd, &nd) == ghl_error_m1_invalid_state);
  }

  if(failures) return 1;
  puts("Spectral solve dispatch checks passed");
  return 0;
}
