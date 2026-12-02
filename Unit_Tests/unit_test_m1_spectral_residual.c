/* Collision-free moving transport gives the exact residual x-base,
 * independent of the angular closure and finite timestep. */
#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_spectral_solve.h"
#include "m1_test_utils.h"
#include <string.h>

int main(void) {
  ghl_m1_parameters p;
  M1_TEST_CHECK(
        ghl_m1_initialize(1e-5, 1e-15, 1, 1e-6, 1e-10, 100, 1e-10, &p) == ghl_success);
  const ghl_m1_neutrino_parameters nu = { .transported_spectrum = true };
  ghl_metric_quantities g;
  ghl_initialize_metric(1, 0, 0, 0, 1, 0, 0, 1, 0, 1, &g);
  ghl_primitive_quantities prim = { .u0 = 1 / sqrt(.99), .vU = { .1, 0, 0 } };
  ghl_m1_neutrino_rates rates
        = { .species = ghl_m1_neutrino_nux, .n_eq = 1, .J_eq = 3, .mean_energy = 3 };
  ghl_m1_spectral_context c = { .m1 = &p,
                                .nu = &nu,
                                .metric = &g,
                                .prims = &prim,
                                .rates = &rates,
                                .h = .5,
                                .energy_scale = 1,
                                .number_scale = 1,
                                .base = { 3, .1, -.2, .3, 1 } };
  const double x[5] = { 3, .1, -.2, .3, 1 };
  double r[5], jac[5][5];
  M1_TEST_CHECK(ghl_m1_spectral_compute_residual(&c, x, r) == ghl_success);
  for(int i = 0; i < 5; ++i) {
    M1_TEST_CHECK(r[i] == 0);
  }
  M1_TEST_CHECK(ghl_m1_spectral_compute_jacobian(&c, x, r, jac) == ghl_success);
  for(int i = 0; i < 5; ++i) {
    for(int j = 0; j < 5; ++j) {
      M1_TEST_CHECK(jac[i][j] == (double)(i == j));
    }
  }
  double trial[5];
  memcpy(trial, x, sizeof(trial));
  trial[0] = 3.5;
  M1_TEST_CHECK(ghl_m1_spectral_compute_residual(&c, trial, r) == ghl_success);
  M1_TEST_CHECK(r[0] == .5);
  for(int i = 1; i < 5; ++i) {
    M1_TEST_CHECK(r[i] == 0);
  }
  c.number_scale = DBL_MAX;
  trial[4] = 2;
  M1_TEST_CHECK(
        ghl_m1_spectral_compute_residual(&c, trial, r)
        == ghl_error_m1_implicit_admissibility);
  c.number_scale = 1;
  memcpy(trial, x, sizeof(trial));
  prim = (ghl_primitive_quantities){ .u0 = 1 };
  /* Increasing the longitudinal flux leaves the cone; decreasing N crosses
   * zero. The one-sided derivatives still give the collision-free identity. */
  const double edge[5]
        = { 3., 3. * sqrt(1. - p.epsilon_c) * (1. - 1.e-10), 0., 0., 1.e-12 };
  memcpy(c.base, edge, sizeof edge);
  M1_TEST_CHECK(ghl_m1_spectral_compute_residual(&c, edge, r) == ghl_success);
  M1_TEST_CHECK(ghl_m1_spectral_compute_jacobian(&c, edge, r, jac) == ghl_success);
  for(int i = 0; i < 5; ++i) {
    for(int j = 0; j < 5; ++j) {
      M1_TEST_CHECK(jac[i][j] == (double)(i == j));
    }
  }

  /* A large absolute probe puts both transverse perturbations outside
   * the cone throughout the Jacobian retries. The solve must then fail
   * without publishing the trial endpoint. */
  const double saved_probe = p.fd_epsilon_abs;
  p.fd_epsilon_abs = 1.;
  c.base[0] += .1;
  double guess[5];
  memcpy(guess, edge, sizeof guess);
  ghl_m1_neutrino_state endpoint = { .E = -1., .N = -2. };
  ghl_m1_implicit_solve_diagnostics iteration = { 0 };
  M1_TEST_CHECK(ghl_m1_spectral_compute_residual(&c, guess, r) == ghl_success);
  M1_TEST_CHECK(
        ghl_m1_spectral_iterate_from_guess(&c, guess, r, &endpoint, &iteration)
        == ghl_error_m1_invalid_implicit_jacobian);
  M1_TEST_CHECK(
        endpoint.E == -1. && endpoint.N == -2. && !memcmp(guess, edge, sizeof guess));
  p.fd_epsilon_abs = saved_probe;

  /* Each perturbed energy residual fits. The opacity varies as E^2,
   * so the energy derivative at LTE is about 3*kappa_a_E and overflows. */
  const ghl_m1_neutrino_rates saved_rates = rates;
  rates.J_eq = rates.mean_energy = 1.;
  rates.kappa_a_E = rates.kappa_tr = rates.eta_E = DBL_MAX / 2.;
  const double lte[5] = { 1., 0., 0., 0., 1. };
  memcpy(c.base, lte, sizeof lte);
  c.h = 1.;
  M1_TEST_CHECK(
        ghl_m1_spectral_compute_residual(&c, lte, r) == ghl_success && r[0] == 0.);
  M1_TEST_CHECK(
        ghl_m1_spectral_compute_jacobian(&c, lte, r, jac)
        == ghl_error_m1_invalid_implicit_jacobian);
  rates = saved_rates;
  memcpy(c.base, x, sizeof x);

  /* The pressure closure is scale-safe at this energy, but converting
   * its moments to the moving fluid frame exceeds binary64 range. */
  prim = (ghl_primitive_quantities){ .u0 = 1. / .6, .vU = { .8 } };
  c.energy_scale = .2 * DBL_MAX;
  const double boosted[5] = { 1., .1, 0., 0., 1. };
  M1_TEST_CHECK(
        ghl_m1_spectral_compute_residual(&c, boosted, r) == ghl_error_m1_invalid_state);
  c.energy_scale = 1.;
  prim = (ghl_primitive_quantities){ .u0 = 1. };
  /* At rest, an unrepresentable BE coefficient must fail, not publish NaN. */
  rates.kappa_s = rates.kappa_tr = 2;
  rates.spectral
        = (ghl_m1_neutrino_spectral_data){ .available = true, .temperature_MeV = 1 };
  c.h = DBL_MAX;
  M1_TEST_CHECK(
        ghl_m1_spectral_compute_residual(&c, trial, r) == ghl_error_m1_invalid_state);

  const ghl_m1_neutrino_state in = { .N = 1, .E = 3 };
  ghl_m1_neutrino_state out;
  ghl_m1_neutrino_exchange exchange;
  ghl_m1_implicit_solve_diagnostics diag;
  ghl_m1_neutrino_diagnostics nd = { 0 };
  M1_TEST_CHECK(
        ghl_m1_solve_neutrino_spectral_update(
              NULL, &nu, &g, &prim, &rates, 1, 1, &in, &out, &exchange, &diag, &nd)
        == ghl_error_m1_null_pointer);
  M1_TEST_CHECK(
        ghl_m1_solve_neutrino_spectral_update(
              &p, &nu, &g, &prim, &rates, -1, 1, &in, &out, &exchange, &diag, &nd)
        == ghl_error_m1_invalid_state);
  M1_TEST_CHECK(out.E == in.E && out.N == in.N && exchange.dE_rad == 0);
  g.lapse = 0;
  M1_TEST_CHECK(
        ghl_m1_solve_neutrino_spectral_update(
              &p, &nu, &g, &prim, &rates, 1, 1, &in, &out, &exchange, &diag, &nd)
        == ghl_error_m1_invalid_metric);
  const struct {
    double dt, baryon_density, lapse, sqrt_detgamma;
    ghl_error_codes_t error;
  } invalid[] = { { NAN, 1., 1., 1., ghl_error_m1_invalid_state },
                  { 1., NAN, 1., 1., ghl_error_m1_invalid_state },
                  { 1., 0., 1., 1., ghl_error_m1_invalid_state },
                  { 1., 1., NAN, 1., ghl_error_m1_invalid_metric },
                  { 1., 1., 1., NAN, ghl_error_m1_invalid_metric },
                  { 1., 1., 1., 0., ghl_error_m1_invalid_metric } };
  for(size_t i = 0; i < sizeof invalid / sizeof invalid[0]; ++i) {
    g.lapse = invalid[i].lapse;
    g.sqrt_detgamma = invalid[i].sqrt_detgamma;
    nd = (ghl_m1_neutrino_diagnostics){ 0 };
    out.E = exchange.dE_rad = -1.;
    M1_TEST_CHECK(
          ghl_m1_solve_neutrino_implicit_homogeneous_update(
                &p, &nu, &g, &prim, &rates, invalid[i].dt, invalid[i].baryon_density,
                &in, &out, &exchange, &diag, &nd)
          == invalid[i].error);
    M1_TEST_CHECK(
          out.E == in.E && out.N == in.N && exchange.dE_rad == 0.
          && nd.source_failures == 1);
  }
  g.sqrt_detgamma = 1;
  g.lapse = 1;
  rates.species = (ghl_m1_neutrino_species_t)-1;
  M1_TEST_CHECK(
        ghl_m1_solve_neutrino_spectral_update(
              &p, &nu, &g, &prim, &rates, 1, 1, &in, &out, &exchange, &diag, &nd)
        == ghl_error_m1_microphysics_failure);
  M1_TEST_CHECK(out.E == in.E && out.N == in.N && exchange.dE_rad == 0);

  /* Different energy and number relaxation rates make this spectrum's
   * first Newton step too large. The converged endpoint must still solve
   * both backward-Euler equations with the same E/N opacity factor. */
  const ghl_m1_neutrino_rates absorption = { .species = ghl_m1_neutrino_nue,
                                             .lepton_weight = 1.,
                                             .n_eq = 1.,
                                             .J_eq = 3.,
                                             .mean_energy = 3.,
                                             .kappa_a_N = 4.,
                                             .kappa_a_N_cc = 4.,
                                             .eta_N = 4.,
                                             .eta_N_cc = 4.,
                                             .kappa_a_E = 1.,
                                             .kappa_tr = 1.,
                                             .eta_E = 3. };
  const ghl_m1_neutrino_state hot = { .E = 3., .N = .5 };
  const double dt = .5;
  ghl_abort_if_error(ghl_m1_solve_neutrino_implicit_homogeneous_update(
        &p, &nu, &g, &prim, &absorption, dt, 1., &hot, &out, &exchange, &diag, &nd));
  M1_TEST_CHECK(diag.line_search_backtracks > 0 && !diag.used_fallback_substepping);
  const double ratio = out.E / (3. * out.N);
  const double factor = ratio * ratio;
  M1_TEST_CHECK(fabs(out.E - hot.E - dt * (3. - factor * out.E)) < 2.e-10);
  M1_TEST_CHECK(fabs(out.N - hot.N - dt * 4. * (1. - factor * out.N)) < 2.e-10);
  M1_TEST_CHECK(exchange.dL_rad_cc == out.N - hot.N);

  /* Reject the converged endpoint if its mean drops below the allowed
   * range or its lepton exchange overflows at positive baryon density. */
  ghl_m1_neutrino_parameters bounded = nu;
  bounded.enforce_mean_energy_bounds = true;
  bounded.mean_energy_min = .5 * (out.E / out.N + hot.E / hot.N);
  const double density[] = { 1., nextafter(0., 1.) };
  for(int i = 0; i < 2; ++i) {
    nd = (ghl_m1_neutrino_diagnostics){ 0 };
    M1_TEST_CHECK(
          ghl_m1_solve_neutrino_implicit_homogeneous_update(
                &p, i == 0 ? &bounded : &nu, &g, &prim, &absorption, dt, density[i],
                &hot, &out, &exchange, &diag, &nd)
          == ghl_error_m1_invalid_state);
    M1_TEST_CHECK(nd.source_failures == 1 && nd.source_converged == 0);
    M1_TEST_CHECK(
          !memcmp(&out, &hot, sizeof out) && exchange.dE_rad == 0.
          && exchange.dL_rad_cc == 0.);
  }
  return 0;
}
