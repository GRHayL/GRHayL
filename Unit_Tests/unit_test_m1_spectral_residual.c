/*
 * Collision-free moving transport gives the exact residual x-base,
 * independent of the angular closure and finite timestep.
 */
#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_inelastic.h"
#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_spectral_solve.h"
#include "m1_test_utils.h"
#include <string.h>
#ifdef __linux__
#include "ghl_m1_dense_solver.h"
#include <dlfcn.h>
#include <stdlib.h>

static bool reject_newton_matrix;
static unsigned rejected_matrices;

ghl_error_codes_t ghl_m1_dense_linear_solve_checked(
      size_t n,
      double matrix[],
      double rhs[],
      double solution[]) {
  if(reject_newton_matrix && n == 5) {
    ++rejected_matrices;
    return ghl_error_m1_dense_singular_pivot;
  }
  typedef ghl_error_codes_t (*solve_fn)(size_t, double *, double *, double *);
  solve_fn solve = (solve_fn)dlsym(RTLD_NEXT, "ghl_m1_dense_linear_solve_checked");
  if(solve == NULL) {
    abort();
  }
  return solve(n, matrix, rhs, solution);
}
#endif

static void check_thermal_guess(void) {
  ghl_m1_parameters p;
  ghl_abort_if_error(
        ghl_m1_initialize(1.e-5, 1.e-15, 1., 1.e-6, 1.e-10, 100, 1.e-10, &p));
  ghl_abort_if_error(ghl_m1_set_state_admission(ghl_m1_state_admission_positive, &p));
  p.epsilon_c = 1.e-18;
  const ghl_m1_neutrino_parameters nu = { 0 };
  ghl_metric_quantities metric;
  ghl_initialize_metric(1., 0., 0., 0., 1., 0., 0., 1., 0., 1., &metric);
  ghl_primitive_quantities fluid = { .u0 = 1. };
  ghl_m1_neutrino_rates rates
        = { .species = ghl_m1_neutrino_nux,
            .inelastic_scattering = true,
            .spectral = { .available = true, .temperature_MeV = 3. } };
  ghl_abort_if_error(ghl_m1_neutrino_inelastic_equilibrium_moments(
        3., -11.9, 4., &rates.n_eq, &rates.J_eq));
  rates.mean_energy = rates.J_eq / rates.n_eq;
  ghl_abort_if_error(ghl_m1_validate_neutrino_rates(&rates, NULL));
  ghl_m1_spectral_context c = { .m1 = &p,
                                .nu = &nu,
                                .metric = &metric,
                                .prims = &fluid,
                                .rates = &rates,
                                .h = 1.,
                                .energy_scale = rates.J_eq,
                                .number_scale = rates.n_eq,
                                .conserved_number = rates.n_eq,
                                .base = { .8, 0., 0., 0., 1. } };
  double x[5], r[5];
  ghl_m1_neutrino_state state = { .E = .8 * rates.J_eq, .N = rates.n_eq };
  M1_TEST_CHECK(ghl_m1_spectral_thermal_guess(&c, &state, x, r));
  M1_TEST_CHECK(fabs(x[0] - 1.) < 1.e-9 && x[4] == 1. && isfinite(r[0]));
  state.N = -rates.n_eq;
  M1_TEST_CHECK(!ghl_m1_spectral_thermal_guess(&c, &state, x, r));
  state.N = 0.;
  M1_TEST_CHECK(!ghl_m1_spectral_thermal_guess(&c, &state, x, r));

  /*
   * A counterstreaming beam has Gamma_N = 1 / (W (1+v)).
   * Isotropizing at fixed lab number drops n_com by 1-v, taking
   * eta below the table edge at -12. Neither omission nor a hard
   * domain error supplies a usable thermal seed.
   */
  fluid.vU[0] = .4;
  fluid.u0 = 1. / sqrt(1. - .4 * .4);
  const double boost = fluid.u0 * 1.4;
  state.E = .8 * rates.J_eq / (boost * boost);
  state.F[0] = -state.E;
  state.N = rates.n_eq / boost;
  c.conserved_number = state.N;
  c.base[0] = state.E / c.energy_scale;
  c.base[1] = -c.base[0];
  c.base[4] = state.N / c.number_scale;
  ghl_abort_if_error(ghl_m1_spectral_compute_residual(&c, c.base, r));
  M1_TEST_CHECK(!ghl_m1_spectral_thermal_guess(&c, &state, x, r));
  rates.omit_inelastic_outside_radiation_domain = true;
  M1_TEST_CHECK(!ghl_m1_spectral_thermal_guess(&c, &state, x, r));
  M1_TEST_CHECK(c.inelastic_workspace.omitted_outside_radiation_domain);
}

static void check_scattering_boundary_jacobian(void) {
  ghl_m1_parameters p;
  ghl_abort_if_error(
        ghl_m1_initialize(1.e-5, 1.e-15, 1., 1.e-6, 1.e-10, 100, 1.e-10, &p));
  const ghl_m1_neutrino_parameters nu = { .transported_spectrum = true };
  ghl_metric_quantities metric;
  ghl_initialize_metric(1., 0., 0., 0., 1., 0., 0., 1., 0., 1., &metric);
  const ghl_primitive_quantities rest = { .u0 = 1. };
  ghl_m1_neutrino_rates rates
        = { .species = ghl_m1_neutrino_nux,
            .inelastic_scattering = true,
            .omit_inelastic_outside_radiation_domain = true,
            .spectral = { .available = true, .temperature_MeV = 3. } };
  ghl_abort_if_error(ghl_m1_neutrino_inelastic_equilibrium_moments(
        3., 0., 4., &rates.n_eq, &rates.J_eq));
  rates.mean_energy = rates.J_eq / rates.n_eq;
  double number, hot_edge;
  ghl_abort_if_error(
        ghl_m1_neutrino_inelastic_equilibrium_moments(12., 0., 4., &number, &hot_edge));
  ghl_m1_spectral_context context = { .m1 = &p,
                                      .nu = &nu,
                                      .metric = &metric,
                                      .prims = &rest,
                                      .rates = &rates,
                                      .h = 1.,
                                      .energy_scale = hot_edge,
                                      .number_scale = number,
                                      .conserved_number = number };
  // At fixed number the spectrum crosses the hot edge as energy rises.
  // With the base point on either side, the Jacobian must reject the
  // otherwise admissible perturbation that changes the scattering model.
  for(int omitted = 0; omitted < 2; ++omitted) {
    double x[5] = { 1. + (omitted ? .25 : -.25) * p.fd_epsilon_rel, 0., 0., 0., 1. };
    memcpy(context.base, x, sizeof x);
    double r[5], probe_r[5], jac[5][5];
    ghl_abort_if_error(ghl_m1_spectral_compute_residual(&context, x, r));
    M1_TEST_CHECK(
          context.inelastic_workspace.omitted_outside_radiation_domain == omitted);

    const double delta = fmax(p.fd_epsilon_rel * x[0], p.fd_epsilon_abs / hot_edge);
    double probe[5];
    memcpy(probe, x, sizeof probe);
    probe[0] += omitted ? -delta : delta;
    ghl_abort_if_error(ghl_m1_spectral_compute_residual(&context, probe, probe_r));
    M1_TEST_CHECK(
          context.inelastic_workspace.omitted_outside_radiation_domain != omitted);
    probe[0] = x[0] + (omitted ? delta : -delta);
    ghl_abort_if_error(ghl_m1_spectral_compute_residual(&context, probe, probe_r));
    M1_TEST_CHECK(
          context.inelastic_workspace.omitted_outside_radiation_domain == omitted);

    ghl_abort_if_error(ghl_m1_spectral_compute_jacobian(&context, x, r, jac));
    const double expected = (probe_r[0] - r[0]) / (probe[0] - x[0]);
    M1_TEST_CHECK(fabs(jac[0][0] - expected) <= 4. * DBL_EPSILON * fabs(expected));
    M1_TEST_CHECK(
          context.inelastic_workspace.omitted_outside_radiation_domain == omitted);
  }
}

static void check_unresolved_jacobian_probe(void) {
  ghl_m1_parameters params;
  ghl_abort_if_error(
        ghl_m1_initialize(1.e-5, 1., 1., DBL_MIN, DBL_MIN, 100, 1.e-10, &params));
  const ghl_m1_neutrino_parameters nu = { .transported_spectrum = true };
  ghl_metric_quantities metric;
  ghl_initialize_metric(1., 0., 0., 0., 1., 0., 0., 1., 0., 1., &metric);
  const ghl_primitive_quantities rest = { .u0 = 1. };
  const ghl_m1_neutrino_rates rates = { .species = ghl_m1_neutrino_nux,
                                        .opacities_are_energy_squared = true,
                                        .n_eq = 1.,
                                        .J_eq = 1.,
                                        .mean_energy = 1.,
                                        .kappa_s = DBL_MAX,
                                        .kappa_tr = DBL_MAX };
  ghl_m1_spectral_context context = { .m1 = &params,
                                      .nu = &nu,
                                      .metric = &metric,
                                      .prims = &rest,
                                      .rates = &rates,
                                      .h = .5,
                                      .energy_scale = 1.,
                                      .number_scale = 1.,
                                      .base = { 1., 0., 0., 0., 1. } };
  // Raising E overflows the transported opacity. Lowering E violates the
  // floor. Halving the probe eventually rounds back to the base state,
  // which cannot supply a finite difference either.
  const double x[5] = { 1., 0., 0., 0., 1. };
  double r[5], jac[5][5];
  ghl_abort_if_error(ghl_m1_spectral_compute_residual(&context, x, r));
  M1_TEST_CHECK(r[0] == 0.);
  M1_TEST_CHECK(
        ghl_m1_spectral_compute_jacobian(&context, x, r, jac)
        == ghl_error_m1_invalid_implicit_jacobian);
}

int main(void) {
  check_thermal_guess();
  check_scattering_boundary_jacobian();
  check_unresolved_jacobian_probe();
  ghl_m1_parameters p;
  M1_TEST_CHECK(
        ghl_m1_initialize(1e-5, 1e-15, 1, 1e-6, 1e-10, 100, 1e-10, &p) == ghl_success);
  const ghl_m1_neutrino_parameters nu = { .transported_spectrum = true };
  ghl_metric_quantities g;
  ghl_initialize_metric(1, 0, 0, 0, 1, 0, 0, 1, 0, 1, &g);
  ghl_primitive_quantities prim = { .u0 = 1 / sqrt(.99), .vU = { .1, 0, 0 } };
  ghl_m1_neutrino_rates rates = { .species = ghl_m1_neutrino_nux,
                                  .n_eq = 1,
                                  .J_eq = 3,
                                  .mean_energy = 3,
                                  .opacities_are_energy_squared = true };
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
  // A positive energy with zero particle number has no transported E/N.
  // Both the moving-frame projection and the rest-frame opacity must reject it.
  const double empty_number[5] = { 3., .1, -.2, .3, 0. };
  const ghl_primitive_quantities moving = prim;
  M1_TEST_CHECK(
        ghl_m1_spectral_compute_residual(&c, empty_number, r)
        == ghl_error_m1_invalid_state);
  prim = (ghl_primitive_quantities){ .u0 = 1. };
  M1_TEST_CHECK(
        ghl_m1_spectral_compute_residual(&c, empty_number, r)
        == ghl_error_m1_invalid_state);
  // The transported mean is half its LTE value. Multiplying the resulting
  // subnormal opacity by the timestep gives an optical depth of 1/4.
  ghl_m1_neutrino_rates small = rates;
  small.mean_energy = small.J_eq = 2.;
  small.kappa_a_E = small.kappa_a_N = small.kappa_s = DBL_MIN;
  small.kappa_tr = small.eta_E = 2. * DBL_MIN;
  small.eta_N = DBL_MIN;
  ghl_m1_spectral_context subnormal = c;
  subnormal.rates = &small;
  subnormal.h = 1. / DBL_MIN;
  const double moments[5] = { 1., .25, 0., 0., 1. };
  memcpy(subnormal.base, moments, sizeof moments);
  ghl_abort_if_error(ghl_m1_spectral_compute_residual(&subnormal, moments, r));
  M1_TEST_CHECK(fabs(r[0] + 1.75) < 4 * DBL_EPSILON);
  M1_TEST_CHECK(fabs(r[1] - .125) < 4 * DBL_EPSILON);
  M1_TEST_CHECK(fabs(r[4] + .75) < 4 * DBL_EPSILON);
  ghl_m1_neutrino_opacities effective;
  ghl_abort_if_error(
        ghl_m1_compute_neutrino_spectral_opacities(&nu, &small, 1., 1., &effective));
  M1_TEST_CHECK(
        effective.kappa_a_E == .25 * DBL_MIN && effective.kappa_tr == .5 * DBL_MIN);
  small.kappa_a_E = small.eta_E = 0.;
  small.kappa_tr = small.kappa_s;
  ghl_abort_if_error(ghl_m1_spectral_compute_residual(&subnormal, moments, r));
  M1_TEST_CHECK(r[0] == 0. && fabs(r[1] - .0625) < 4 * DBL_EPSILON);
  small.kappa_s = small.kappa_tr = 0.;
  ghl_abort_if_error(ghl_m1_spectral_compute_residual(&subnormal, moments, r));
  M1_TEST_CHECK(r[0] == 0. && r[1] == 0. && fabs(r[4] + .75) < 4 * DBL_EPSILON);
  // Exactly DBL_MIN is a normal opacity and must be counted only once.
  small.kappa_a_N = 4. * DBL_MIN;
  ghl_abort_if_error(ghl_m1_spectral_compute_residual(&subnormal, moments, r));
  M1_TEST_CHECK(r[4] == 0.);
  prim = moving;
  const ghl_m1_neutrino_parameters floor
        = { .transported_spectrum = true, .J_floor = 4. };
  c.nu = &floor;
  M1_TEST_CHECK(
        ghl_m1_spectral_compute_residual(&c, x, r) == ghl_error_m1_invalid_state);
  c.nu = &nu;
  double trial[5];
  memcpy(trial, x, sizeof(trial));
  trial[0] = 3.5;
  M1_TEST_CHECK(ghl_m1_spectral_compute_residual(&c, trial, r) == ghl_success);
  M1_TEST_CHECK(r[0] == .5);
  for(int i = 1; i < 5; ++i) {
    M1_TEST_CHECK(r[i] == 0);
  }
  // The collision-free residual is linear and reaches the root on the last
  // permitted step when the Newton budget is one.
  {
    const int saved_budget = p.newton_max_iterations;
    p.newton_max_iterations = 1;
    double guess[5];
    memcpy(guess, trial, sizeof guess);
    ghl_m1_neutrino_state endpoint;
    ghl_m1_implicit_solve_diagnostics diag = { 0 };
#ifdef __linux__
    // A singular linear system must prevent the solver from taking a spectral
    // Newton step even if all finite differences succeeded.
    endpoint = (ghl_m1_neutrino_state){ .E = -1., .N = -2. };
    reject_newton_matrix = true;
    M1_TEST_CHECK(
          ghl_m1_spectral_iterate_from_guess(&c, guess, r, &endpoint, &diag)
          == ghl_error_m1_invalid_implicit_jacobian);
    reject_newton_matrix = false;
    M1_TEST_CHECK(rejected_matrices == 1 && endpoint.E == -1. && endpoint.N == -2.);
    M1_TEST_CHECK(diag.newton_iterations == 0 && !memcmp(guess, trial, sizeof guess));
#endif
    M1_TEST_CHECK(
          ghl_m1_spectral_iterate_from_guess(&c, guess, r, &endpoint, &diag)
          == ghl_success);
    M1_TEST_CHECK(diag.newton_iterations == 1 && endpoint.E == c.base[0]);
    p.newton_max_iterations = saved_budget;
  }
  // The mixed tolerance can round to zero in the solver's scaled units.
  // A nonzero residual in that case cannot be accepted as converged.
  {
    ghl_m1_parameters tight = p;
    ghl_abort_if_error(ghl_m1_set_newton_tolerances(DBL_MIN, nextafter(0., 1.), &tight));
    tight.newton_max_iterations = 0;
    ghl_m1_spectral_context tiny = c;
    tiny.m1 = &tight;
    tiny.energy_scale = 1.e200;
    tiny.base[0] = 2.e-200;
    tiny.base[1] = tiny.base[2] = tiny.base[3] = 0.;
    double guess[5] = { 1.e-200, 0., 0., 0., 1. };
    double residual[5];
    ghl_m1_neutrino_state endpoint = { .E = -1. };
    ghl_m1_implicit_solve_diagnostics diag = { 0 };
    ghl_abort_if_error(ghl_m1_spectral_compute_residual(&tiny, guess, residual));
    M1_TEST_CHECK(residual[0] != 0.);
    M1_TEST_CHECK(
          ghl_m1_spectral_iterate_from_guess(&tiny, guess, residual, &endpoint, &diag)
          == ghl_error_m1_implicit_solve_failure);
    M1_TEST_CHECK(diag.residual_scaled_norm == INFINITY && endpoint.E == -1.);

    // Overflow in the relative tolerance must fail as well.
    tight.newton_tolerance = DBL_MAX;
    tiny = c;
    tiny.m1 = &tight;
    memcpy(guess, trial, sizeof guess);
    ghl_abort_if_error(ghl_m1_spectral_compute_residual(&tiny, guess, residual));
    M1_TEST_CHECK(
          ghl_m1_spectral_iterate_from_guess(&tiny, guess, residual, &endpoint, &diag)
          == ghl_error_m1_implicit_solve_failure);
    M1_TEST_CHECK(diag.residual_scaled_norm == INFINITY && endpoint.E == -1.);
  }
  c.number_scale = DBL_MAX;
  trial[4] = 2;
  M1_TEST_CHECK(
        ghl_m1_spectral_compute_residual(&c, trial, r)
        == ghl_error_m1_implicit_admissibility);
  // A non-finite Newton iterate is rejected before any state unpacking.
  trial[4] = NAN;
  M1_TEST_CHECK(
        ghl_m1_spectral_compute_residual(&c, trial, r)
        == ghl_error_m1_implicit_admissibility);
  c.number_scale = 1;
  memcpy(trial, x, sizeof(trial));
  prim = (ghl_primitive_quantities){ .u0 = 1 };
  // Increasing the longitudinal flux leaves the cone; decreasing N crosses
  // zero. The one-sided derivatives still give the collision-free identity.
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

  // A large absolute probe puts both transverse perturbations outside
  // the cone throughout the Jacobian retries. The solve must then fail
  // without returning the trial endpoint.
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

  // Each perturbed energy residual fits. The opacity varies as E^2,
  // so the energy derivative at LTE is about 3*kappa_a_E and overflows.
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

  const ghl_primitive_quantities valid_prims = prim;
  prim.vU[0] = 2.;
  M1_TEST_CHECK(ghl_m1_spectral_compute_residual(&c, x, r) == ghl_error_u0_singular);
  prim = valid_prims;

  // The pressure closure is scale-safe at this energy, but converting
  // its moments to the moving fluid frame exceeds binary64 range.
  prim = (ghl_primitive_quantities){ .u0 = 1. / .6, .vU = { .8 } };
  c.energy_scale = .4 * DBL_MAX;
  const double boosted[5] = { 1., .1, 0., 0., 1. };
  M1_TEST_CHECK(
        ghl_m1_spectral_compute_residual(&c, boosted, r) == ghl_error_m1_invalid_state);
  c.energy_scale = 1.;
  prim = (ghl_primitive_quantities){ .u0 = 1. };
  // At rest, reject an unrepresentable backward Euler coefficient instead of returning
  // NaN.
  rates.kappa_s = rates.kappa_tr = 2;
  rates.spectral
        = (ghl_m1_neutrino_spectral_data){ .available = true, .temperature_MeV = 1 };
  c.h = DBL_MAX;
  M1_TEST_CHECK(
        ghl_m1_spectral_compute_residual(&c, trial, r) == ghl_error_m1_invalid_state);

  // At LTE the collision coefficient fits, but the emission term h*eta_E
  // exceeds binary64. Reject the residual before using the infinite RHS.
  ghl_m1_neutrino_rates stiff_rates = saved_rates;
  ghl_m1_spectral_context stiff = c;
  stiff.rates = &stiff_rates;
  stiff.h = DBL_MAX / 2.;
  stiff_rates.kappa_a_E = stiff_rates.kappa_tr = 1.;
  stiff_rates.eta_E = stiff_rates.J_eq;
  M1_TEST_CHECK(
        ghl_m1_spectral_compute_residual(&stiff, x, r) == ghl_error_m1_invalid_state);
  // For pure scattering the RHS stays finite. A flux away from the BE
  // endpoint can still overflow when multiplied by its finite coefficient.
  stiff_rates = saved_rates;
  stiff_rates.kappa_s = stiff_rates.kappa_tr = 1.5;
  const double flux_trial[5] = { 3., 2.5, 0., 0., 1. };
  M1_TEST_CHECK(
        ghl_m1_spectral_compute_residual(&stiff, flux_trial, r)
        == ghl_error_m1_invalid_state);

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

  // With no equilibrium or transported number, the fallback number scale
  // can lose range even though the energy and mean energy are finite.
  const struct {
    double energy, mean_energy, dt, lapse;
  } invalid_scales[] = {
    { 8., DBL_MIN, 1., 1. },
    { 1.e-100, DBL_MAX, 1., 1. },
    { 3., 3., DBL_MAX, 2. },
  };
  ghl_m1_parameters scale_params = p;
  scale_params.E_floor = 1.e-110;
  for(size_t i = 0; i < sizeof invalid_scales / sizeof invalid_scales[0]; ++i) {
    const ghl_m1_neutrino_rates no_number = {
      .species = ghl_m1_neutrino_nux,
      .mean_energy = invalid_scales[i].mean_energy,
    };
    const ghl_m1_neutrino_state energy_only = { .E = invalid_scales[i].energy };
    g.lapse = invalid_scales[i].lapse;
    prim.u0 = 1. / g.lapse;
    ghl_m1_neutrino_current current;
    M1_TEST_CHECK(
          ghl_m1_neutrino_derive_current(
                &scale_params, &nu, &g, &prim, &energy_only, &current)
          == ghl_success);
    nd = (ghl_m1_neutrino_diagnostics){ 0 };
    M1_TEST_CHECK(
          ghl_m1_solve_neutrino_spectral_update(
                &scale_params, &nu, &g, &prim, &no_number, invalid_scales[i].dt, 1.,
                &energy_only, &out, &exchange, &diag, &nd)
          == ghl_error_m1_invalid_state);
    M1_TEST_CHECK(
          out.E == energy_only.E && out.N == 0. && exchange.dE_rad == 0.
          && nd.source_failures == 1);
  }
  g.lapse = prim.u0 = 1.;

  // A zero-duration step has a zero residual. It must still reject a
  // tolerance that overflows when converted to the scaled number units.
  ghl_m1_parameters invalid_merit = p;
  invalid_merit.newton_absolute_tolerance = DBL_MAX;
  invalid_merit.newton_max_iterations = 0;
  const ghl_m1_neutrino_state dilute = { .E = 1., .N = DBL_MIN };
  const ghl_m1_neutrino_rates transparent
        = { .species = ghl_m1_neutrino_nux, .mean_energy = 1. };
  nd = (ghl_m1_neutrino_diagnostics){ 0 };
  M1_TEST_CHECK(
        ghl_m1_solve_neutrino_spectral_update(
              &invalid_merit, &nu, &g, &prim, &transparent, 0., 1., &dilute, &out,
              &exchange, &diag, &nd)
        == ghl_error_m1_implicit_terminal_fallback);
  M1_TEST_CHECK(
        out.E == dilute.E && out.N == dilute.N && exchange.dE_rad == 0.
        && nd.source_terminal_fallbacks == 1);

  // Different energy and number relaxation rates make this spectrum's
  // first Newton step too large. The converged endpoint must still solve
  // both backward-Euler equations with the same E/N opacity factor.
  const ghl_m1_neutrino_rates absorption = { .species = ghl_m1_neutrino_nue,
                                             .opacities_are_energy_squared = true,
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

  // Reject the converged endpoint if its mean drops below the allowed
  // range or its lepton exchange overflows at positive baryon density.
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
  // With a limited Newton budget the hot spectrum requires substeps.
  // Check the accepted endpoint against each backward-Euler equation and
  // the charged-current lepton exchange over the whole interval.
  p.newton_max_iterations = 6;
  const double interval = .125;
  ghl_abort_if_error(ghl_m1_solve_neutrino_implicit_homogeneous_update(
        &p, &nu, &g, &prim, &absorption, interval, 1., &hot, &out, &exchange, &diag,
        &nd));
  const int steps = diag.fallback_substeps;
  M1_TEST_CHECK(steps > 1 && diag.used_fallback_substepping);
  M1_TEST_CHECK(diag.solution_path_flags & ghl_m1_solution_path_substepping);
  M1_TEST_CHECK(!(diag.solution_path_flags & ghl_m1_solution_path_primary_convergence));
  ghl_m1_neutrino_state start = hot;
  const double h = interval / steps;
  double lepton = 0.;
  for(int step = 0; step < steps; ++step) {
    ghl_m1_neutrino_state end;
    ghl_m1_neutrino_exchange subexchange;
    ghl_abort_if_error(ghl_m1_solve_neutrino_implicit_homogeneous_update(
          &p, &nu, &g, &prim, &absorption, h, 1., &start, &end, &subexchange, &diag,
          &nd));
    M1_TEST_CHECK(diag.fallback_substeps == 1);
    const double mean_ratio = end.E / (absorption.mean_energy * end.N);
    const double r2 = mean_ratio * mean_ratio;
    M1_TEST_CHECK(fabs(end.E - start.E - h * (3. - r2 * end.E)) < 2.e-10);
    M1_TEST_CHECK(fabs(end.N - start.N - h * 4. * (1. - r2 * end.N)) < 2.e-10);
    lepton += subexchange.dL_rad_cc;
    start = end;
  }
  M1_TEST_CHECK(fabs(start.E - out.E) < 2.e-10 && fabs(start.N - out.N) < 2.e-10);
  M1_TEST_CHECK(fabs(lepton - exchange.dL_rad_cc) < 2.e-10);
  return 0;
}
