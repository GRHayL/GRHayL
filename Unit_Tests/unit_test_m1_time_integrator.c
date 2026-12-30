#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_time_integrator.h"
#include "m1_test_utils.h"
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <string.h>
#ifdef __linux__
#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_implicit.h"
#include "ghl_m1_dense_solver.h"
#include <dlfcn.h>
#include <stdlib.h>
#endif

static int failures;
#define CHECK(condition) M1_TEST_RECORD_CHECK(failures, condition)

static ghl_m1_parameters p;
static ghl_metric_quantities g;
static ghl_primitive_quantities prim;
static ghl_m1_neutrino_rates rates;

#ifdef __linux__
static unsigned reject_quadrature;

ghl_error_codes_t
ghl_m1_accumulate_lepton(double increment, double *lepton, double *tail) {
  if(reject_quadrature && --reject_quadrature == 0) {
    return ghl_error_m1_invalid_state;
  }
  typedef ghl_error_codes_t (*add_fn)(double, double *, double *);
  add_fn add = (add_fn)dlsym(RTLD_NEXT, "ghl_m1_accumulate_lepton");
  if(add == NULL) {
    abort();
  }
  return add(increment, lepton, tail);
}

static unsigned reject_ros2_factor, reject_ros2_solve, ros2_factor_calls,
      ros2_solve_calls;
static unsigned reject_residual, reject_stage, residual_calls, stage_calls;
static bool report_closure_fallback, reject_at_time_resolution;
static double coarse_flux_override;
static ghl_m1_time_integrator_diagnostics *newton_counter_override;
static ghl_error_codes_t stage_error;

ghl_error_codes_t ghl_m1_neutrino_compute_implicit_residual_with_base_diagnostics(
      const ghl_m1_parameters *m1,
      const ghl_metric_quantities *metric,
      const ghl_primitive_quantities *prims,
      const ghl_m1_neutrino_rates *packet,
      double dt,
      const double base[4],
      const double trial[4],
      bool *fallback,
      double residual[4]) {
  if(reject_residual && ++residual_calls == reject_residual) {
    *fallback = report_closure_fallback;
    return report_closure_fallback ? ghl_success : stage_error;
  }
  typedef ghl_error_codes_t (*residual_fn)(
        const ghl_m1_parameters *, const ghl_metric_quantities *,
        const ghl_primitive_quantities *, const ghl_m1_neutrino_rates *, double,
        const double[4], const double[4], bool *, double[4]);
  residual_fn evaluate = (residual_fn)dlsym(
        RTLD_NEXT, "ghl_m1_neutrino_compute_implicit_residual_with_base_diagnostics");
  if(evaluate == NULL) {
    abort();
  }
  return evaluate(m1, metric, prims, packet, dt, base, trial, fallback, residual);
}

ghl_error_codes_t ghl_m1_neutrino_attempt_EF_newton_step(
      const ghl_m1_parameters *m1,
      const ghl_metric_quantities *metric,
      const ghl_primitive_quantities *prims,
      const ghl_m1_neutrino_rates *packet,
      double dt,
      const double base[4],
      double endpoint[4],
      ghl_m1_newton_diagnostics *diagnostics,
      bool *fallback) {
  if(reject_at_time_resolution) {
    ++stage_calls;
    if(stage_calls == 1 || stage_calls > 4) {
      return ghl_error_m1_implicit_solve_failure;
    }
  }
  if(reject_stage && ++stage_calls == reject_stage) {
    *fallback = report_closure_fallback;
    return report_closure_fallback ? ghl_success : stage_error;
  }
  typedef ghl_error_codes_t (*step_fn)(
        const ghl_m1_parameters *, const ghl_metric_quantities *,
        const ghl_primitive_quantities *, const ghl_m1_neutrino_rates *, double,
        const double[4], double[4], ghl_m1_newton_diagnostics *, bool *);
  step_fn solve = (step_fn)dlsym(RTLD_NEXT, "ghl_m1_neutrino_attempt_EF_newton_step");
  if(solve == NULL) {
    abort();
  }
  const ghl_error_codes_t error
        = solve(m1, metric, prims, packet, dt, base, endpoint, diagnostics, fallback);
  if(coarse_flux_override != 0.0 && ++stage_calls == 1 && error == ghl_success) {
    endpoint[1] = coarse_flux_override;
  }
  if(newton_counter_override != NULL && error == ghl_success) {
    newton_counter_override->newton_iterations = ULLONG_MAX;
    diagnostics->iterations = 1;
  }
  return error;
}

ghl_error_codes_t
ghl_m1_dense_lu_factor_checked(size_t n, double matrix[], size_t pivots[]) {
  if(reject_ros2_factor && ++ros2_factor_calls == reject_ros2_factor) {
    return ghl_error_m1_dense_singular_pivot;
  }
  typedef ghl_error_codes_t (*factor_fn)(size_t, double *, size_t *);
  factor_fn factor = (factor_fn)dlsym(RTLD_NEXT, "ghl_m1_dense_lu_factor_checked");
  if(factor == NULL) {
    abort();
  }
  return factor(n, matrix, pivots);
}

ghl_error_codes_t ghl_m1_dense_lu_solve_checked(
      size_t n,
      const double matrix[],
      const size_t pivots[],
      double b[]) {
  if(reject_ros2_solve && ++ros2_solve_calls == reject_ros2_solve) {
    return ghl_error_m1_dense_nonfinite_solution;
  }
  typedef ghl_error_codes_t (*solve_fn)(
        size_t, const double *, const size_t *, double *);
  solve_fn solve = (solve_fn)dlsym(RTLD_NEXT, "ghl_m1_dense_lu_solve_checked");
  if(solve == NULL) {
    abort();
  }
  return solve(n, matrix, pivots, b);
}
#endif

static long double amplification(int method, long double z) {
  if(method == 0) {
    return 1 / (1 - z);
  }
  const long double gamma = 1 - 1 / sqrtl(2);
  return (1 + (1 - 2 * gamma) * z) / ((1 - gamma * z) * (1 - gamma * z));
}

static void exact_rest(void) {
  const double initial[4] = { 3, .2, 0, 0 }, dt = .3;
  const long double equilibrium = (long double)rates.eta_E / rates.kappa_a_E;
  const long double exact
        = equilibrium
          + (initial[0] - equilibrium) * expl(-g.lapse * rates.kappa_a_E * dt);
  // Four accepted SDIRK stages; 1+(1-gamma)/gamma bounds propagation of a
  // stage perturbation through the shifted base for this dissipative case.
  // Add arithmetic roundoff to the configured nonlinear residual budget.
  const double gamma = 1 - 1 / sqrt(2.0);
  const double bound
        = 4 * (1 + (1 - gamma) / gamma)
                * (p.newton_absolute_tolerance + p.newton_tolerance * initial[0])
          + 64 * DBL_EPSILON * initial[0];
  for(int method = 0; method <= 1; ++method) {
    for(int n = 1; n <= 8; n *= 2) {
      double u[4];
      memcpy(u, initial, sizeof u);
      const ghl_m1_time_integrator_controls c = { method, .5, 0, 1, 1 };
      for(int step = 0; step < n; ++step) {
        ghl_m1_time_integrator_diagnostics d;
        ghl_abort_if_error(ghl_m1_time_integrator_evolve_EF(
              &p, &g, &prim, &rates, dt / n, u, u, &c, &d));
        CHECK(d.attempted_steps == 1 && d.accepted_steps == 1 && d.rejected_steps == 0);
        CHECK(d.largest_accepted_error <= 1 && !d.closure_fallback_observed);
      }
      const long double re = amplification(
            method, -(long double)g.lapse * rates.kappa_a_E * dt / (2 * n));
      const long double rf = amplification(
            method, -(long double)g.lapse * rates.kappa_tr * dt / (2 * n));
      const long double expected
            = equilibrium + (initial[0] - equilibrium) * powl(re, 2 * n);
      CHECK(fabsl(u[0] - expected) <= n * bound);
      CHECK(fabsl(u[1] - initial[1] * powl(rf, 2 * n)) <= n * bound);
      CHECK(u[2] == 0 && u[3] == 0);
      printf(
            "rest method=%d macro_steps=%d E=%.17g exact_discrete=%.17Lg "
            "continuum_error=%.9Lg\n",
            method, n, u[0], expected, fabsl(u[0] - exact));
    }
  }
}

static void check_invalid_time_controls(void) {
  const ghl_m1_time_integrator_method_t be = ghl_m1_time_integrator_backward_euler;
  const struct {
    double dt;
    ghl_m1_time_integrator_controls time;
  } invalid[] = { { NAN, { be, 1., 0., 1., 1 } },
                  { -1., { be, 1., 0., 1., 1 } },
                  { 1., { (ghl_m1_time_integrator_method_t)-1, 1., 0., 1., 1 } },
                  { 1., { be, NAN, 0., 1., 1 } },
                  { 1., { be, 0., 0., 1., 1 } },
                  { 1., { be, 1., NAN, 1., 1 } },
                  { 1., { be, 1., -1., 1., 1 } },
                  { 1., { be, 1., 0., NAN, 1 } },
                  { 1., { be, 1., 0., 0., 1 } },
                  { 1., { be, 1., 0., 2., 1 } },
                  { 1., { be, 1., 0., 1., 0 } } };
  const double in[4] = { 3., .2, 0., 0. }, sentinel[4] = { -1., -2., -3., -4. };
  const ghl_m1_neutrino_state state = { .N = 1., .E = 3., .F = { .2 } };
  const ghl_m1_neutrino_parameters nu = { 0 };
  for(size_t i = 0; i < sizeof invalid / sizeof invalid[0]; ++i) {
    ghl_m1_time_integrator_diagnostics diagnostics;
    double ef[4];
    memcpy(ef, sentinel, sizeof ef);
    CHECK(ghl_m1_time_integrator_evolve_EF(
                &p, &g, &prim, &rates, invalid[i].dt, in, ef, &invalid[i].time,
                &diagnostics)
          == ghl_error_m1_invalid_state);
    CHECK(!memcmp(ef, sentinel, sizeof ef) && diagnostics.accepted_steps == 0);
    const ghl_m1_source_integrator_controls controls = { .time = invalid[i].time };
    ghl_m1_neutrino_state out = { .E = -1., .N = -2. };
    ghl_m1_neutrino_exchange exchange = { .dE_rad = -3. };
    CHECK(ghl_m1_time_integrator_evolve_source(
                &p, &nu, &g, &prim, &rates, invalid[i].dt, 1., &state, &out, &exchange,
                &controls, &diagnostics)
          == ghl_error_m1_invalid_state);
    CHECK(out.E == -1. && out.N == -2. && exchange.dE_rad == -3.
          && diagnostics.accepted_steps == 0);
  }
}

/*
 * Each function must reject a missing argument before writing
 * the endpoint or exchange, including when diagnostics cannot be written.
 */
static void check_missing_arguments(void) {
  enum argument {
    params,
    metric,
    primitives,
    coefficients,
    input,
    output,
    diagnostics,
    controls,
    neutrino_params,
    matter_exchange
  };
  const ghl_m1_neutrino_parameters nu = { 0 };
  const ghl_m1_source_integrator_controls c
        = { .time = { ghl_m1_time_integrator_backward_euler, .5, 0., 1., 1 } };
  const ghl_m1_neutrino_state in = { .E = 3., .F = { .2 }, .N = 1. };
  const double u[4] = { 3., .2 };
  for(enum argument missing = params; missing <= matter_exchange; ++missing) {
    const ghl_m1_parameters *m1 = missing == params ? NULL : &p;
    const ghl_metric_quantities *geometry = missing == metric ? NULL : &g;
    const ghl_primitive_quantities *fluid = missing == primitives ? NULL : &prim;
    const ghl_m1_neutrino_rates *opacity = missing == coefficients ? NULL : &rates;
    ghl_m1_time_integrator_diagnostics d = { .attempted_steps = 1 };
    ghl_m1_time_integrator_diagnostics *diag = missing == diagnostics ? NULL : &d;
    if(missing <= controls) {
      double u_out[4] = { -1., -2., -3., -4. };
      CHECK(ghl_m1_time_integrator_evolve_EF(
                  m1, geometry, fluid, opacity, .3, missing == input ? NULL : u,
                  missing == output ? NULL : u_out, missing == controls ? NULL : &c.time,
                  diag)
            == ghl_error_m1_null_pointer);
      CHECK(u_out[0] == -1. && u_out[1] == -2. && u_out[2] == -3. && u_out[3] == -4.);
      CHECK(diag == NULL || d.attempted_steps == 0);
    }
    const ghl_m1_neutrino_parameters *species = missing == neutrino_params ? NULL : &nu;
    const ghl_m1_neutrino_state *state = missing == input ? NULL : &in;
    ghl_m1_neutrino_state out = { .E = -1., .N = -2. };
    ghl_m1_neutrino_state *endpoint = missing == output ? NULL : &out;
    ghl_m1_neutrino_exchange exchange = { .dE_rad = -3. };
    ghl_m1_neutrino_exchange *ex = missing == matter_exchange ? NULL : &exchange;
    d.attempted_steps = 1;
    CHECK(ghl_m1_time_integrator_evolve_source(
                m1, species, geometry, fluid, opacity, .3, 1., state, endpoint, ex,
                missing == controls ? NULL : &c, diag)
          == ghl_error_m1_null_pointer);
    CHECK(out.E == -1. && out.N == -2. && exchange.dE_rad == -3.);
    CHECK(diag == NULL || d.attempted_steps == 0);
    if(missing != controls) {
      d.attempted_steps = 1;
      CHECK(ghl_m1_time_integrator_evolve_source_ros2(
                  m1, species, geometry, fluid, opacity, .3, 1., state, endpoint, ex,
                  diag)
            == ghl_error_m1_null_pointer);
      CHECK(out.E == -1. && out.N == -2. && exchange.dE_rad == -3.);
      CHECK(diag == NULL || d.attempted_steps == 0);
    }
  }
}

static void check_half_step_underflow(void) {
  const ghl_m1_neutrino_parameters nu = { 0 };
  const ghl_m1_neutrino_state initial = { .E = 3., .F = { .2 }, .N = 1. };
  const ghl_m1_neutrino_rates transparent
        = { .species = ghl_m1_neutrino_nux, .n_eq = 1., .J_eq = 3., .mean_energy = 3. };
  const double in[4] = { 3., .2 }, saved_ef[4] = { -1., -2., -3., -4. };
  double ef[4];
  memcpy(ef, saved_ef, sizeof ef);
  ghl_m1_neutrino_state out = { .E = -1., .N = -2. };
  ghl_m1_neutrino_exchange exchange = { .dE_rad = -3. };
  ghl_m1_time_integrator_diagnostics diagnostics;
  // Both h/2 for step doubling and gamma*h for the first SDIRK stage
  // round to zero at the smallest positive duration.
  const double dt = nextafter(0., 1.);
  const ghl_m1_time_integrator_method_t methods[]
        = { ghl_m1_time_integrator_backward_euler, ghl_m1_time_integrator_sdirk2 };
  for(size_t i = 0; i < sizeof methods / sizeof methods[0]; ++i) {
    const ghl_m1_source_integrator_controls controls
          = { .time = { methods[i], 1., 0., 1., 1 } };
    CHECK(ghl_m1_time_integrator_evolve_EF(
                &p, &g, &prim, &transparent, dt, in, ef, &controls.time, &diagnostics)
          == ghl_error_m1_implicit_solve_failure);
    CHECK(diagnostics.rejected_steps == 1 && diagnostics.accepted_steps == 0);
    CHECK(!memcmp(ef, saved_ef, sizeof ef));
    CHECK(ghl_m1_time_integrator_evolve_source(
                &p, &nu, &g, &prim, &transparent, dt, 1., &initial, &out, &exchange,
                &controls, &diagnostics)
          == ghl_error_m1_implicit_solve_failure);
    CHECK(diagnostics.rejected_steps == 1 && diagnostics.accepted_steps == 0);
    CHECK(out.E == -1. && out.N == -2. && exchange.dE_rad == -3.);
  }
  CHECK(ghl_m1_time_integrator_evolve_source_ros2(
              &p, &nu, &g, &prim, &transparent, dt, 1., &initial, &out, &exchange,
              &diagnostics)
        == ghl_error_m1_implicit_solve_failure);
  CHECK(diagnostics.attempted_steps == 0 && diagnostics.accepted_steps == 0);
  CHECK(out.E == -1. && out.N == -2. && exchange.dE_rad == -3.);
  // Allow a retry. The first BE step succeeds, but the half-step rounds
  // to zero. On retry the full step also rounds to zero, before a solve.
  const ghl_m1_source_integrator_controls retry_controls
        = { .time = { ghl_m1_time_integrator_backward_euler, 1., 0., .5, 2 } };
  CHECK(ghl_m1_time_integrator_evolve_EF(
              &p, &g, &prim, &transparent, dt, in, ef, &retry_controls.time,
              &diagnostics)
        == ghl_error_m1_implicit_solve_failure);
  CHECK(diagnostics.attempted_steps == 1 && diagnostics.rejected_steps == 1
        && diagnostics.accepted_steps == 0);
  CHECK(!memcmp(ef, saved_ef, sizeof ef));
  CHECK(ghl_m1_time_integrator_evolve_source(
              &p, &nu, &g, &prim, &transparent, dt, 1., &initial, &out, &exchange,
              &retry_controls, &diagnostics)
        == ghl_error_m1_implicit_solve_failure);
  CHECK(diagnostics.attempted_steps == 1 && diagnostics.rejected_steps == 1
        && diagnostics.accepted_steps == 0);
  CHECK(out.E == -1. && out.N == -2. && exchange.dE_rad == -3.);
}

static void check_error_scale_range(void) {
  ghl_metric_quantities metric;
  ghl_initialize_metric(1., 0., 0., 0., 1., 0., 0., 1., 0., 1., &metric);
  const ghl_primitive_quantities rest = { .u0 = 1. };
  const ghl_m1_neutrino_rates transparent
        = { .species = ghl_m1_neutrino_nux, .n_eq = 1., .J_eq = 2., .mean_energy = 2. };
  const double in[4] = { 2., .125 }, sentinel[4] = { -1. };
  double out[4];
  memcpy(out, sentinel, sizeof out);
  const ghl_m1_time_integrator_controls controls
        = { ghl_m1_time_integrator_backward_euler, DBL_MAX, 0., 1., 1 };
  ghl_m1_time_integrator_diagnostics diagnostics;
  // The energy error scale is 2 * DBL_MAX.
  const ghl_error_codes_t error = ghl_m1_time_integrator_evolve_EF(
        &p, &metric, &rest, &transparent, 1., in, out, &controls, &diagnostics);
#if LDBL_MAX_EXP > DBL_MAX_EXP
  CHECK(error == ghl_success && !memcmp(out, in, sizeof out));
  CHECK(diagnostics.accepted_steps == 1);
#else
  CHECK(error == ghl_error_m1_invalid_state && !memcmp(out, sentinel, sizeof out));
  CHECK(diagnostics.accepted_steps == 0);
#endif
}

static void adaptive_and_failure(void) {
  const double in[4] = { 3, .2, 0, 0 }, sentinel[4] = { -1, -2, -3, -4 };
  double out[4];
  memcpy(out, sentinel, sizeof out);
  ghl_m1_time_integrator_controls c
        = { ghl_m1_time_integrator_sdirk2, 1e-8, 0, 1.0 / 1024, 1034 };
  ghl_m1_time_integrator_diagnostics d;
  ghl_abort_if_error(
        ghl_m1_time_integrator_evolve_EF(&p, &g, &prim, &rates, .3, in, out, &c, &d));
  CHECK(d.rejected_steps > 0 && d.accepted_steps > 1 && d.largest_accepted_error <= 1);
  const double exact
        = rates.J_eq + (in[0] - rates.J_eq) * exp(-g.lapse * rates.kappa_a_E * .3);
  const double error = fabs(out[0] - exact);
  printf(
        "adaptive accepted=%u rejected=%u continuum_error=%.9g\n", d.accepted_steps,
        d.rejected_steps, error);
  c.relative_tolerance = 1e-5;
  ghl_abort_if_error(
        ghl_m1_time_integrator_evolve_EF(&p, &g, &prim, &rates, .3, in, out, &c, &d));
  CHECK(error < fabs(out[0] - exact));
  memcpy(out, sentinel, sizeof out);
  c.relative_tolerance = 1e-8;
  c.max_step_attempts = 1;
  CHECK(ghl_m1_time_integrator_evolve_EF(&p, &g, &prim, &rates, .3, in, out, &c, &d)
        != ghl_success);
  CHECK(d.rejected_steps == 1 && memcmp(out, sentinel, sizeof out) == 0);
  c.max_step_attempts = 1034;
  c.min_substep_fraction = 1;
  CHECK(ghl_m1_time_integrator_evolve_EF(&p, &g, &prim, &rates, .3, in, out, &c, &d)
        != ghl_success);
  CHECK(memcmp(out, sentinel, sizeof out) == 0);
  c.relative_tolerance = 0;
  CHECK(ghl_m1_time_integrator_evolve_EF(&p, &g, &prim, &rates, .3, in, out, &c, &d)
        == ghl_error_m1_invalid_state);
  c.relative_tolerance = 1e-5;
  CHECK(ghl_m1_time_integrator_evolve_EF(NULL, &g, &prim, &rates, .3, in, out, &c, &d)
        == ghl_error_m1_null_pointer);
  CHECK(ghl_m1_time_integrator_evolve_EF(&p, &g, &prim, &rates, -1, in, out, &c, &d)
        == ghl_error_m1_invalid_state);
  ghl_m1_neutrino_rates paired = rates;
  paired.eta_E_pair[0] = 1;
  CHECK(ghl_m1_time_integrator_evolve_EF(&p, &g, &prim, &paired, .3, in, out, &c, &d)
        == ghl_error_m1_microphysics_failure);
  CHECK(memcmp(out, sentinel, sizeof out) == 0);
  paired.eta_E_pair[0] = 0.;
  paired.eta_E_pair[ghl_m1_neutrino_pair_process_plasmon] = 1.;
  CHECK(ghl_m1_time_integrator_evolve_EF(&p, &g, &prim, &paired, .3, in, out, &c, &d)
        == ghl_error_m1_microphysics_failure);
  CHECK(memcmp(out, sentinel, sizeof out) == 0);
  ghl_abort_if_error(
        ghl_m1_time_integrator_evolve_EF(&p, &g, &prim, &rates, 0, in, out, &c, &d));
  CHECK(memcmp(out, in, sizeof out) == 0 && d.accepted_steps == 0);
  // These settings are specific to this test.
  // 1034 attempts covers 1024 dyadic accepted intervals plus ten halvings.
  c.min_substep_fraction = 1.0 / 1024;
  c.relative_tolerance = 1e-3;
  ghl_abort_if_error(
        ghl_m1_time_integrator_evolve_EF(&p, &g, &prim, &rates, 10, in, out, &c, &d));
  CHECK(out[0] > 0 && d.rejected_steps > 0 && !d.closure_fallback_observed);
}

/*
 * Integrate the absorption source independently with RK4. Both calculations
 * use the same angular closure for Pxx, so this checks the time integration.
 */
static void rhs(const double u[2], double f[2]) {
  const double v = prim.vU[0], W = 1 / sqrt(1 - v * v);
  const ghl_m1_rad_state s = { .E = u[0], .F = { u[1], 0, 0 } };
  ghl_m1_closure cl;
  const int rc = ghl_m1_compute_closure_with_primitives(&p, &g, &prim, &s, &cl);
  CHECK(rc == ghl_success && cl.four_point_compatibility);
  if(rc != ghl_success) {
    f[0] = f[1] = NAN;
    return;
  }
  f[0] = W * (rates.eta_E - rates.kappa_a_E * (u[0] - v * u[1]));
  f[1] = W * (rates.eta_E * v - rates.kappa_a_E * (u[1] - v * cl.P[0][0]));
}

static void reference(int n, const double initial[2], double result[2]) {
  const double h = .1 / n;
  result[0] = initial[0];
  result[1] = initial[1];
  for(int j = 0; j < n; ++j) {
    double a[2], b[2], c[2], d[2], u[2];
    rhs(result, a);
    for(int i = 0; i < 2; ++i) {
      u[i] = result[i] + h * a[i] / 2;
    }
    rhs(u, b);
    for(int i = 0; i < 2; ++i) {
      u[i] = result[i] + h * b[i] / 2;
    }
    rhs(u, c);
    for(int i = 0; i < 2; ++i) {
      u[i] = result[i] + h * c[i];
    }
    rhs(u, d);
    for(int i = 0; i < 2; ++i) {
      result[i] += h * (a[i] + 2 * b[i] + 2 * c[i] + d[i]) / 6;
    }
  }
}

static void moving_reference(void) {
  ghl_initialize_metric(1, 0, 0, 0, 1, 0, 0, 1, 0, 1, &g);
  prim.vU[0] = .2;
  prim.u0 = 1 / sqrt(1 - .2 * .2);
  rates.kappa_a_E = rates.kappa_tr = 1;
  rates.kappa_s = 0;
  rates.eta_E = rates.J_eq = rates.mean_energy = .5;
  const double initial[4] = { 1.1, .25, 0, 0 };
  double ref[2], fine[2], be[4], sd[4];
  reference(128, initial, ref);
  reference(256, initial, fine);
  const double spread = fmax(fabs(ref[0] - fine[0]), fabs(ref[1] - fine[1]));
  ghl_m1_time_integrator_diagnostics d;
  ghl_m1_time_integrator_controls c
        = { ghl_m1_time_integrator_backward_euler, .5, 0, 1, 1 };
  ghl_abort_if_error(ghl_m1_time_integrator_evolve_EF(
        &p, &g, &prim, &rates, .1, initial, be, &c, &d));
  c = (ghl_m1_time_integrator_controls){ ghl_m1_time_integrator_sdirk2, 1e-8, 0,
                                         1.0 / 1024, 1034 };
  const ghl_error_codes_t status = ghl_m1_time_integrator_evolve_EF(
        &p, &g, &prim, &rates, .1, initial, sd, &c, &d);
  printf(
        "moving status=%d attempts=%u accepted=%u rejected=%u fallback=%d smallest=%g\n",
        (int)status, d.attempted_steps, d.accepted_steps, d.rejected_steps,
        d.closure_fallback_observed, d.smallest_accepted_step);
  ghl_abort_if_error(status);
  const double be_error = fmax(fabs(be[0] - fine[0]), fabs(be[1] - fine[1]));
  const double sd_error = fmax(fabs(sd[0] - fine[0]), fabs(sd[1] - fine[1]));
  printf(
        "moving same-model ODE reference_spread=%.9g BE_error=%.9g SDIRK2_error=%.9g\n",
        spread, be_error, sd_error);
  CHECK(sd_error + 2 * spread < be_error);
  // The original interpolation uses the Eulerian fallback at zero flux
  // in moving matter. The integrator must reject that endpoint.
  ghl_m1_parameters legacy = p;
  legacy.comoving_minerbo = false;
  const double fallback_state[4] = { 1, 0, 0, 0 }, sentinel[4] = { -1, -2, -3, -4 };
  memcpy(sd, sentinel, sizeof sd);
  CHECK(ghl_m1_time_integrator_evolve_EF(
              &legacy, &g, &prim, &rates, .1, fallback_state, sd, &c, &d)
        == ghl_error_m1_implicit_admissibility);
  CHECK(d.closure_fallback_observed && memcmp(sd, sentinel, sizeof sd) == 0);
}

static void complete_rest_and_rollback(void) {
  ghl_m1_neutrino_parameters nu = { 0 };
  ghl_initialize_metric(.8, 0, 0, 0, 1, 0, 0, 1, 0, 1, &g);
  prim = (ghl_primitive_quantities){ .u0 = 1 / .8 };
  rates = (ghl_m1_neutrino_rates){ .species = ghl_m1_neutrino_nue,
                                   .lepton_weight = 1,
                                   .eta_E = 2,
                                   .kappa_a_E = 1.5,
                                   .kappa_s = .5,
                                   .kappa_tr = 2,
                                   .eta_N = .7,
                                   .kappa_a_N = .7,
                                   .eta_N_cc = .7,
                                   .kappa_a_N_cc = .7,
                                   .n_eq = 1,
                                   .J_eq = 4.0 / 3,
                                   .mean_energy = 4.0 / 3 };
  const ghl_m1_neutrino_state initial = { .E = 3, .F = { .2, 0, 0 }, .N = 2 };
  ghl_m1_time_integrator_diagnostics d;
  for(int species = 0; species < 3; ++species) {
    rates.species = species;
    rates.lepton_weight = species == 0 ? 1 : species == 1 ? -1 : 0;
    rates.eta_N_cc = rates.kappa_a_N_cc = species == 2 ? 0 : .7;
    for(int method = 0; method <= 1; ++method) {
      double previous_error = INFINITY;
      for(int n = 1; n <= 8; n *= 2) {
        ghl_m1_neutrino_state s = initial;
        double lepton = 0;
        ghl_m1_source_integrator_controls c = { { method, .5, 0, 1, 1 }, 0, 0 };
        for(int step = 0; step < n; ++step) {
          ghl_m1_neutrino_exchange ex;
          const ghl_m1_neutrino_state old = s;
          ghl_abort_if_error(ghl_m1_time_integrator_evolve_source(
                &p, &nu, &g, &prim, &rates, .3 / n, 2, &s, &s, &ex, &c, &d));
          CHECK(d.accepted_steps == 1 && d.largest_accepted_error <= 1);
          CHECK(ex.dTau_matter == -g.sqrt_detgamma * (s.E - old.E));
          CHECK(ex.dS_matter[0] == -g.sqrt_detgamma * (s.F[0] - old.F[0]));
          CHECK(ex.dYe_matter == -ex.dL_rad_cc / 2);
          lepton += ex.dL_rad_cc;
        }
        const long double amp = amplification(method, -.8L * .7L * .3L / (2 * n));
        const long double expected = 1 + powl(amp, 2 * n);
        CHECK(fabsl(s.N - expected) < 128 * n * DBL_EPSILON);
        CHECK(fabs(lepton - rates.lepton_weight * (s.N - initial.N))
              < 128 * n * DBL_EPSILON);
        const double error = fabs(s.N - (1 + exp(-.8 * .7 * .3)));
        // The independent amplification identity above fixes the method's
        // order without introducing a fitted empirical convergence cutoff.
        if(n > 1) {
          CHECK(error < previous_error);
        }
        previous_error = error;
      }
    }
  }
  rates.species = ghl_m1_neutrino_nue;
  rates.lepton_weight = 1;
  rates.eta_N_cc = rates.kappa_a_N_cc = .7;
  ghl_m1_source_integrator_controls c = {
    { ghl_m1_time_integrator_sdirk2, 1e-7, 1e-10, 1.0 / 65536, 65552 }, 1e-10, 1e-10
  };
  ghl_m1_neutrino_state out;
  ghl_m1_neutrino_exchange ex;
  ghl_abort_if_error(ghl_m1_time_integrator_evolve_source(
        &p, &nu, &g, &prim, &rates, .3, 2, &initial, &out, &ex, &c, &d));
  const double tight_error = fabs(out.N - (1 + exp(-.8 * .7 * .3)));
  const unsigned successful_attempts = d.attempted_steps;
  c.time.relative_tolerance = 1e-4;
  ghl_abort_if_error(ghl_m1_time_integrator_evolve_source(
        &p, &nu, &g, &prim, &rates, .3, 2, &initial, &out, &ex, &c, &d));
  CHECK(tight_error < fabs(out.N - (1 + exp(-.8 * .7 * .3))));
  const ghl_m1_neutrino_state sentinel = { .E = -9, .N = -8, .F = { -7, -6, -5 } };
  ghl_m1_neutrino_exchange ex_sentinel;
  memset(&ex_sentinel, 0x5a, sizeof ex_sentinel);
  out = sentinel;
  ex = ex_sentinel;
  c.time.relative_tolerance = 1e-7;
  c.time.max_step_attempts = successful_attempts - 1;
  CHECK(ghl_m1_time_integrator_evolve_source(
              &p, &nu, &g, &prim, &rates, .3, 2, &initial, &out, &ex, &c, &d)
        != ghl_success);
  CHECK(d.accepted_steps > 0 && memcmp(&out, &sentinel, sizeof out) == 0);
  CHECK(memcmp(&ex, &ex_sentinel, sizeof ex) == 0);
  c.time.max_step_attempts = 65552;
  nu.enforce_mean_energy_bounds = true;
  nu.mean_energy_min = 1.49; /* initial E/N=1.5; the physical endpoint is below */
  out = sentinel;
  ex = ex_sentinel;
  c.time.max_step_attempts = successful_attempts;
  CHECK(ghl_m1_time_integrator_evolve_source(
              &p, &nu, &g, &prim, &rates, .3, 2, &initial, &out, &ex, &c, &d)
        != ghl_success);
  CHECK(memcmp(&out, &sentinel, sizeof out) == 0);
  CHECK(memcmp(&ex, &ex_sentinel, sizeof ex) == 0);
  nu.enforce_mean_energy_bounds = false;
  c.time.max_step_attempts = 65552;
  ghl_abort_if_error(ghl_m1_time_integrator_evolve_source(
        &p, &nu, &g, &prim, &rates, 0, 2, &initial, &out, &ex, &c, &d));
  CHECK(memcmp(&out, &initial, sizeof out) == 0 && ex.dL_rad_cc == 0);
  CHECK(ex.dE_rad == 0 && ex.dYe_matter == 0 && d.accepted_steps == 0);
#define REJECT_COMPLETE(expected)                                               \
  do {                                                                          \
    out = sentinel;                                                             \
    ex = ex_sentinel;                                                           \
    CHECK(ghl_m1_time_integrator_evolve_source(                                 \
                &p, &nu, &g, &prim, &rates, .3, 2, &initial, &out, &ex, &c, &d) \
          == (expected));                                                       \
    CHECK(memcmp(&out, &sentinel, sizeof out) == 0);                            \
    CHECK(memcmp(&ex, &ex_sentinel, sizeof ex) == 0);                           \
  } while(0)
  // The first energy stage cools below the comoving J floor while the
  // initial state satisfies it. Reject the stage before updating number.
  const ghl_m1_source_integrator_controls adaptive = c;
  c.time.method = ghl_m1_time_integrator_backward_euler;
  c.time.min_substep_fraction = 1.0;
  nu.J_floor = 2.9;
  REJECT_COMPLETE(ghl_error_m1_implicit_admissibility);
  CHECK(d.attempted_steps == 1 && d.rejected_steps == 1 && !d.closure_fallback_observed);
  nu.J_floor = 0.0;
  c = adaptive;
  c.number_absolute_tolerance = NAN;
  REJECT_COMPLETE(ghl_error_m1_invalid_state);
  c.number_absolute_tolerance = -1;
  REJECT_COMPLETE(ghl_error_m1_invalid_state);
  c.number_absolute_tolerance = 1e-10;
  c.lepton_absolute_tolerance = -1;
  REJECT_COMPLETE(ghl_error_m1_invalid_state);
  c.lepton_absolute_tolerance = NAN;
  REJECT_COMPLETE(ghl_error_m1_invalid_state);
  c.lepton_absolute_tolerance = 1e-10;
  nu.transported_spectrum = true;
  REJECT_COMPLETE(ghl_error_m1_invalid_state);
  nu.transported_spectrum = false;
  rates.eta_N_pair[0] = .1;
  REJECT_COMPLETE(ghl_error_m1_microphysics_failure);
  rates.eta_N_pair[0] = 0;
  rates.eta_E_pair[0] = .1;
  REJECT_COMPLETE(ghl_error_m1_microphysics_failure);
  rates.eta_E_pair[0] = 0.;
  rates.inelastic_scattering = rates.spectral.available = true;
  rates.spectral.temperature_MeV = 3.;
  rates.spectral.sign = 1;
  REJECT_COMPLETE(ghl_error_m1_microphysics_failure);
  rates.inelastic_scattering = false;
  rates.spectral = (ghl_m1_neutrino_spectral_data){ 0 };
  const ghl_metric_quantities saved_metric = g;
  g.sqrt_detgamma = NAN;
  REJECT_COMPLETE(ghl_error_m1_invalid_metric);
  g.sqrt_detgamma = 0.;
  REJECT_COMPLETE(ghl_error_m1_invalid_metric);
  g = saved_metric;
  g.lapse = NAN;
  REJECT_COMPLETE(ghl_error_m1_invalid_metric);
  g.lapse = 0.;
  REJECT_COMPLETE(ghl_error_m1_invalid_metric);
  g = saved_metric;
  // A converged step must still roll back if the matter lepton increment
  // cannot be expressed at the supplied positive baryon density.
  out = sentinel;
  ex = ex_sentinel;
  CHECK(ghl_m1_time_integrator_evolve_source(
              &p, &nu, &g, &prim, &rates, .3, nextafter(0., 1.), &initial, &out, &ex, &c,
              &d)
        == ghl_error_m1_invalid_state);
  CHECK(d.accepted_steps > 0 && !memcmp(&out, &sentinel, sizeof out));
  CHECK(!memcmp(&ex, &ex_sentinel, sizeof ex));
  CHECK(ghl_m1_time_integrator_evolve_source_ros2(
              &p, &nu, &g, &prim, &rates, .3, nextafter(0., 1.), &initial, &out, &ex, &d)
        == ghl_error_m1_invalid_state);
  CHECK(d.accepted_steps == 2 && !memcmp(&out, &sentinel, sizeof out));
  CHECK(!memcmp(&ex, &ex_sentinel, sizeof ex));
  rates.kappa_a_N = rates.kappa_a_N_cc = 0; /* emission-only violates Kirchhoff */
  REJECT_COMPLETE(ghl_error_m1_microphysics_failure);
  rates.kappa_a_N = rates.kappa_a_N_cc = .7;
  // Strong damping at fluid rest has a finite BE endpoint even when
  // multiplying the initial number density by its opacity overflows.
  const ghl_m1_source_integrator_controls stiff_be
        = { { ghl_m1_time_integrator_backward_euler, .5, 0., 1., 1 }, 0., 0. };
  ghl_m1_neutrino_rates stiff_rates = rates;
  stiff_rates.eta_N = stiff_rates.eta_N_cc = stiff_rates.kappa_a_N
        = stiff_rates.kappa_a_N_cc = 1.e307;
  const ghl_m1_neutrino_state excess = { .E = rates.J_eq, .N = 64. };
  // At the larger duration h*alpha*kappa also overflows. The same
  // backward-Euler quotient still relaxes to the finite LTE density.
  const double intervals[] = { .5, 128. };
  for(size_t i = 0; i < sizeof intervals / sizeof intervals[0]; ++i) {
    ghl_abort_if_error(ghl_m1_time_integrator_evolve_source(
          &p, &nu, &g, &prim, &stiff_rates, intervals[i], 2., &excess, &out, &ex,
          &stiff_be, &d));
    CHECK(out.N == rates.n_eq && ex.dL_rad_cc == out.N - excess.N);
  }

  // Strong damping takes the first SDIRK stage from N=64 to N=1. Its
  // extrapolated second-stage base is negative, so no update is admissible.
  ghl_m1_source_integrator_controls stiff_sdirk = stiff_be;
  stiff_sdirk.time.method = ghl_m1_time_integrator_sdirk2;
  out = sentinel;
  ex = ex_sentinel;
  CHECK(ghl_m1_time_integrator_evolve_source(
              &p, &nu, &g, &prim, &stiff_rates, .5, 2., &excess, &out, &ex, &stiff_sdirk,
              &d)
        == ghl_error_m1_implicit_admissibility);
  CHECK(d.accepted_steps == 0 && d.rejected_steps == 1);
  CHECK(!memcmp(&out, &sentinel, sizeof out) && !memcmp(&ex, &ex_sentinel, sizeof ex));
  // The rounded endpoint can remain unchanged while physical exchange is
  // nonzero. The independent amplification formula must still hold for L.
  ghl_m1_neutrino_state near = { .E = 4.0 / 3, .N = nextafter(1.0, 2.0) };
  const long double amp = amplification(1, -.8L * .7L * .3L / 2);
  const long double tiny_lepton = ((long double)near.N - 1) * (amp * amp - 1);
  ghl_m1_source_integrator_controls near_controls
        = { { ghl_m1_time_integrator_sdirk2, .5, 0, 1, 1 }, 0, 0 };
  ghl_abort_if_error(ghl_m1_time_integrator_evolve_source(
        &p, &nu, &g, &prim, &rates, .3, 2, &near, &out, &ex, &near_controls, &d));
  CHECK(fabsl(ex.dL_rad_cc - tiny_lepton) <= 128 * DBL_EPSILON * fabsl(tiny_lepton));
  CHECK(ghl_m1_time_integrator_evolve_source(
              NULL, &nu, &g, &prim, &rates, .3, 2, &initial, &out, &ex, &c, &d)
        == ghl_error_m1_null_pointer);
  // Strong number damping exercises the quotient rather than cancellation
  // of base.N with an almost equal decrement.
  rates.eta_N = rates.kappa_a_N = rates.eta_N_cc = rates.kappa_a_N_cc = 1e16;
  c.time.method = ghl_m1_time_integrator_backward_euler;
  c.time.relative_tolerance = 1;
  ghl_abort_if_error(ghl_m1_time_integrator_evolve_source(
        &p, &nu, &g, &prim, &rates, .3, 2, &initial, &out, &ex, &c, &d));
  CHECK(out.N == 1 && fabs(ex.dL_rad_cc + 1) < 16 * DBL_EPSILON);
#undef REJECT_COMPLETE
}

/*
 * Independent number ODE contraction; only angular closure is shared.
 * Gamma_N = W(E-vF)/J and J=W^2(E-2vF+v^2 Pxx) in this flat 1D case.
 */
static void complete_rhs(const double y[3], double f[3]) {
  rhs(y, f);
  const double v = prim.vU[0], W = prim.u0;
  const ghl_m1_rad_state s = { .E = y[0], .F = { y[1], 0, 0 } };
  ghl_m1_closure cl;
  ghl_abort_if_error(ghl_m1_compute_closure_with_primitives(&p, &g, &prim, &s, &cl));
  const double J = W * W * (y[0] - 2 * v * y[1] + v * v * cl.P[0][0]);
  const double Gamma = W * (y[0] - v * y[1]) / J;
  f[2] = rates.eta_N - rates.kappa_a_N * y[2] / Gamma;
}

static void complete_reference(int n, const double initial[3], double result[3]) {
  memcpy(result, initial, 3 * sizeof(double));
  const double h = .1 / n;
  for(int k = 0; k < n; ++k) {
    double a[3], b[3], c[3], d[3], y[3];
    complete_rhs(result, a);
    for(int i = 0; i < 3; ++i) {
      y[i] = result[i] + h * a[i] / 2;
    }
    complete_rhs(y, b);
    for(int i = 0; i < 3; ++i) {
      y[i] = result[i] + h * b[i] / 2;
    }
    complete_rhs(y, c);
    for(int i = 0; i < 3; ++i) {
      y[i] = result[i] + h * c[i];
    }
    complete_rhs(y, d);
    for(int i = 0; i < 3; ++i) {
      result[i] += h * (a[i] + 2 * b[i] + 2 * c[i] + d[i]) / 6;
    }
  }
}

static void complete_moving(void) {
  // moving_reference has prepared a flat, pure absorption background.
  rates.eta_N = rates.eta_N_cc = .7;
  rates.kappa_a_N = rates.kappa_a_N_cc = .7;
  const double initial[3] = { 1.1, .25, 2 };
  double coarse[3], ref[3];
  complete_reference(128, initial, coarse);
  complete_reference(256, initial, ref);
  const double uncertainty = fmax(fabs(ref[2] - coarse[2]), 256 * DBL_EPSILON);
  ghl_m1_neutrino_parameters nu = { 0 };
  ghl_m1_neutrino_state in
        = { .E = initial[0], .F = { initial[1], 0, 0 }, .N = initial[2] },
        out;
  ghl_m1_neutrino_exchange ex;
  ghl_m1_time_integrator_diagnostics d;
  ghl_m1_source_integrator_controls c
        = { { ghl_m1_time_integrator_backward_euler, .5, 0, 1, 1 }, 0, 0 };
  ghl_abort_if_error(ghl_m1_time_integrator_evolve_source(
        &p, &nu, &g, &prim, &rates, .1, 2, &in, &out, &ex, &c, &d));
  const double be_error = fabs(out.N - ref[2]);
  c.time = (ghl_m1_time_integrator_controls){ ghl_m1_time_integrator_sdirk2, 1e-8, 1e-12,
                                              1.0 / 65536, 65552 };
  c.number_absolute_tolerance = c.lepton_absolute_tolerance = 1e-12;
  ghl_abort_if_error(ghl_m1_time_integrator_evolve_source(
        &p, &nu, &g, &prim, &rates, .1, 2, &in, &out, &ex, &c, &d));
  const double sd_error = fabs(out.N - ref[2]);
  CHECK(sd_error + 2 * uncertainty < be_error);
  CHECK(fabs(ex.dL_rad_cc - (ref[2] - in.N)) <= sd_error + 2 * uncertainty);
  printf(
        "complete moving N: BE_error=%.9g SDIRK_error=%.9g uncertainty=%.9g\n", be_error,
        sd_error, uncertainty);
  ghl_m1_parameters legacy = p;
  legacy.comoving_minerbo = false;
  in.F[0] = 0; // Trigger the Eulerian fallback in moving matter.
  const ghl_m1_neutrino_state saved = out;
  const ghl_m1_neutrino_exchange saved_ex = ex;
  CHECK(ghl_m1_time_integrator_evolve_source(
              &legacy, &nu, &g, &prim, &rates, .1, 2, &in, &out, &ex, &c, &d)
        == ghl_error_m1_implicit_admissibility);
  CHECK(d.closure_fallback_observed && memcmp(&out, &saved, sizeof out) == 0);
  CHECK(memcmp(&ex, &saved_ex, sizeof ex) == 0);
  CHECK(ghl_m1_time_integrator_evolve_source_ros2(
              &legacy, &nu, &g, &prim, &rates, .1, 2, &in, &out, &ex, &d)
        == ghl_error_m1_implicit_admissibility);
  CHECK(d.closure_fallback_observed && memcmp(&out, &saved, sizeof out) == 0);
  CHECK(memcmp(&ex, &saved_ex, sizeof ex) == 0);
  in.F[0] = .25;
  ghl_abort_if_error(ghl_m1_time_integrator_evolve_source_ros2(
        &p, &nu, &g, &prim, &rates, .1, 2, &in, &out, &ex, &d));
  const double ros2_error[3]
        = { fabs(out.E - ref[0]), fabs(out.F[0] - ref[1]), fabs(out.N - ref[2]) };
  CHECK(ros2_error[2] + 2 * uncertainty < be_error);
  ghl_m1_neutrino_state refined = in;
  for(int k = 0; k < 2; ++k) {
    ghl_abort_if_error(ghl_m1_time_integrator_evolve_source_ros2(
          &p, &nu, &g, &prim, &rates, .05, 2, &refined, &refined, &ex, &d));
  }
  CHECK(fabs(refined.E - ref[0]) + 2 * fabs(ref[0] - coarse[0]) < ros2_error[0]);
  CHECK(fabs(refined.F[0] - ref[1]) + 2 * fabs(ref[1] - coarse[1]) < ros2_error[1]);
  CHECK(fabs(refined.N - ref[2]) + 2 * uncertainty < ros2_error[2]);
  printf(
        "ros2 moving E_error=%.9g F_error=%.9g N_error=%.9g\n", ros2_error[0],
        ros2_error[1], ros2_error[2]);
  // Pure scattering keeps N and E-v.F fixed, even while E and F evolve.
  in.F[0] = .25;
  rates.kappa_a_E = rates.eta_E = 0;
  rates.kappa_s = rates.kappa_tr = 2;
  rates.kappa_a_N = rates.eta_N = rates.kappa_a_N_cc = rates.eta_N_cc = 0;
  ghl_abort_if_error(ghl_m1_time_integrator_evolve_source(
        &p, &nu, &g, &prim, &rates, .1, 2, &in, &out, &ex, &c, &d));
  CHECK(out.N == in.N && ex.dL_rad_cc == 0 && ex.dYe_matter == 0);
  CHECK(fabs((out.E - prim.vU[0] * out.F[0]) - (in.E - prim.vU[0] * in.F[0]))
        < 128 * p.newton_tolerance * in.E);
  CHECK(out.F[0] != in.F[0]);
  ghl_abort_if_error(ghl_m1_time_integrator_evolve_source_ros2(
        &p, &nu, &g, &prim, &rates, .1, 2, &in, &out, &ex, &d));
  CHECK(out.N == in.N && ex.dL_rad_cc == 0 && ex.dYe_matter == 0);
  CHECK(fabs((out.E - prim.vU[0] * out.F[0]) - (in.E - prim.vU[0] * in.F[0]))
        < 128 * DBL_EPSILON * in.E);
}

static long double ros2_amplification(long double z) {
  const long double c = 1 + 1 / sqrtl(2);
  return (1 + (1 - 2 * c) * z) / ((1 - c * z) * (1 - c * z));
}

/*
 * At fixed optical depth, kappa*N may underflow even though the stage
 * increment and the charged-current exchange are both representable.
 */
static void check_number_absorption_scaling(void) {
  ghl_metric_quantities metric;
  ghl_initialize_metric(1., 0., 0., 0., 1., 0., 0., 1., 0., 1., &metric);
  const ghl_primitive_quantities rest = { .rho = 1., .u0 = 1. };
  const ghl_m1_neutrino_parameters nu = { .Gamma_N_floor = 1e-12, .J_floor = 1e-14 };
  const ghl_m1_neutrino_state initial = { .E = 1., .N = 0x1p-100 };
  const double opacities[] = { 1., 0x1p-1000 };
  // Each accepted solution uses two half steps of optical depth 1/2.
  const double gamma = 1. - 1. / sqrt(2.);
  const double sdirk = (.5 + gamma) / ((1. + .5 * gamma) * (1. + .5 * gamma));
  const double factors[] = { 2. / 3., sdirk, (double)ros2_amplification(-.5L) };
  for(size_t i = 0; i < sizeof opacities / sizeof opacities[0]; ++i) {
    const ghl_m1_neutrino_rates packet = { .species = ghl_m1_neutrino_nue,
                                           .lepton_weight = 1.,
                                           .mean_energy = 1.,
                                           .kappa_a_N = opacities[i],
                                           .kappa_a_N_cc = opacities[i] };
    const double dt = 1. / opacities[i];
    ghl_m1_neutrino_state out;
    ghl_m1_neutrino_exchange exchange;
    ghl_m1_time_integrator_diagnostics d;
    for(int method = 0; method < 3; ++method) {
      if(method == 2) {
        ghl_abort_if_error(ghl_m1_time_integrator_evolve_source_ros2(
              &p, &nu, &metric, &rest, &packet, dt, 1., &initial, &out, &exchange, &d));
      }
      else {
        ghl_m1_source_integrator_controls c = { { method, 1e-4, 0., 1., 1 }, 0., 0. };
        CHECK(ghl_m1_time_integrator_evolve_source(
                    &p, &nu, &metric, &rest, &packet, dt, 1., &initial, &out, &exchange,
                    &c, &d)
              == ghl_error_m1_implicit_solve_failure);
        CHECK(d.rejected_steps == 1 && d.accepted_steps == 0);
        c.time.relative_tolerance = .5;
        ghl_abort_if_error(ghl_m1_time_integrator_evolve_source(
              &p, &nu, &metric, &rest, &packet, dt, 1., &initial, &out, &exchange, &c,
              &d));
        CHECK(d.largest_accepted_error > 0.);
      }
      const double ratio = factors[method] * factors[method];
      CHECK(fabs(out.N / initial.N - ratio) < 32. * DBL_EPSILON);
      CHECK(fabs(exchange.dN_rad_total / initial.N - (ratio - 1.)) < 32. * DBL_EPSILON);
      CHECK(fabs(exchange.dL_rad_cc / initial.N - (ratio - 1.)) < 32. * DBL_EPSILON);
    }
  }
}

static void ros2_fixed_source(void) {
  ghl_m1_neutrino_parameters nu = { 0 };
  ghl_initialize_metric(.8, 0, 0, 0, 4, 0, 0, 1, 0, 1, &g);
  prim = (ghl_primitive_quantities){ .u0 = 1 / .8 };
  rates = (ghl_m1_neutrino_rates){ .species = ghl_m1_neutrino_nue,
                                   .lepton_weight = 1,
                                   .eta_E = 2,
                                   .kappa_a_E = 1.5,
                                   .kappa_s = .5,
                                   .kappa_tr = 2,
                                   .eta_N = .7,
                                   .kappa_a_N = .7,
                                   .eta_N_cc = .7,
                                   .kappa_a_N_cc = .7,
                                   .n_eq = 1,
                                   .J_eq = 4.0 / 3,
                                   .mean_energy = 4.0 / 3 };
  const ghl_m1_neutrino_state initial = { .E = 3, .F = { .2, 0, 0 }, .N = 2 };
  ghl_m1_time_integrator_diagnostics d;
  ghl_m1_neutrino_state out;
  ghl_m1_neutrino_exchange ex;
  for(int species = 0; species < 3; ++species) {
    rates.species = species;
    rates.lepton_weight = species == 0 ? 1 : species == 1 ? -1 : 0;
    rates.eta_N_cc = rates.kappa_a_N_cc = species == 2 ? 0 : .7;
    double previous_error = INFINITY;
    for(int n = 1; n <= 8; n *= 2) {
      out = initial;
      double lepton = 0;
      for(int k = 0; k < n; ++k) {
        const ghl_m1_neutrino_state old = out;
        ghl_abort_if_error(ghl_m1_time_integrator_evolve_source_ros2(
              &p, &nu, &g, &prim, &rates, .3 / n, 2, &out, &out, &ex, &d));
        CHECK(d.attempted_steps == 2 && d.accepted_steps == 2 && d.rejected_steps == 0);
        CHECK(d.newton_iterations == 0 && d.largest_accepted_error == 0);
        CHECK(d.smallest_accepted_step == .5 && !d.closure_fallback_observed);
        CHECK(ex.dTau_matter == -g.sqrt_detgamma * (out.E - old.E));
        CHECK(ex.dS_matter[0] == -g.sqrt_detgamma * (out.F[0] - old.F[0]));
        CHECK(ex.dYe_matter == -ex.dL_rad_cc / 2);
        lepton += ex.dL_rad_cc;
      }
      const long double h = (long double)(.3 / n) / 2;
      const long double re = ros2_amplification(-g.lapse * rates.kappa_a_E * h);
      const long double rf = ros2_amplification(-g.lapse * rates.kappa_tr * h);
      const long double rn = ros2_amplification(-g.lapse * rates.kappa_a_N * h);
      const long double eq = (long double)rates.eta_E / rates.kappa_a_E;
      CHECK(fabsl(out.E - (eq + (initial.E - eq) * powl(re, 2 * n)))
            < 128 * n * DBL_EPSILON * initial.E);
      CHECK(fabsl(out.F[0] - initial.F[0] * powl(rf, 2 * n)) < 128 * n * DBL_EPSILON);
      CHECK(fabsl(out.N - (1 + powl(rn, 2 * n))) < 128 * n * DBL_EPSILON);
      CHECK(fabs(lepton - rates.lepton_weight * (out.N - initial.N))
            < 128 * n * DBL_EPSILON);
      const double error = fabs(out.N - (1 + exp(-g.lapse * rates.kappa_a_N * .3)));
      CHECK(error < previous_error);
      previous_error = error;
      if(species == 0) {
        printf("ros2 macro_steps=%d N_continuum_error=%.9g\n", n, error);
      }
    }
  }
  rates.species = ghl_m1_neutrino_nue;
  rates.lepton_weight = 1;
  rates.eta_N_cc = rates.kappa_a_N_cc = .7;
  ghl_abort_if_error(ghl_m1_time_integrator_evolve_source_ros2(
        &p, &nu, &g, &prim, &rates, 0, 2, &initial, &out, &ex, &d));
  CHECK(memcmp(&out, &initial, sizeof out) == 0 && d.accepted_steps == 0);
  CHECK(ex.dL_rad_cc == 0 && ex.dE_rad == 0 && ex.dYe_matter == 0);
  const ghl_m1_neutrino_state sentinel = { .E = -9, .F = { -7, -6, -5 }, .N = -8 };
  ghl_m1_neutrino_exchange saved_ex;
  memset(&saved_ex, 0x5a, sizeof saved_ex);
#define REJECT_ROS2(duration)                                                       \
  do {                                                                              \
    out = sentinel;                                                                 \
    ex = saved_ex;                                                                  \
    CHECK(ghl_m1_time_integrator_evolve_source_ros2(                                \
                &p, &nu, &g, &prim, &rates, (duration), 2, &initial, &out, &ex, &d) \
          != ghl_success);                                                          \
    CHECK(memcmp(&out, &sentinel, sizeof out) == 0);                                \
    CHECK(memcmp(&ex, &saved_ex, sizeof ex) == 0);                                  \
  } while(0)
  REJECT_ROS2(-1);
  REJECT_ROS2(NAN);
  nu.transported_spectrum = true;
  REJECT_ROS2(.3);
  nu.transported_spectrum = false;
  rates.eta_N_pair[0] = .1;
  REJECT_ROS2(.3);
  rates.eta_N_pair[0] = 0;
  // Choose a bound between the analytic first and final endpoints. The
  // first accepted half-step must be discarded when the full update fails.
  const long double eq = (long double)rates.eta_E / rates.kappa_a_E;
  const long double re = ros2_amplification(-g.lapse * rates.kappa_a_E * .15L);
  const long double rn = ros2_amplification(-g.lapse * rates.kappa_a_N * .15L);
  nu.enforce_mean_energy_bounds = true;
  nu.mean_energy_min = (double)(((eq + (initial.E - eq) * re) / (1 + rn)
                                 + (eq + (initial.E - eq) * re * re) / (1 + rn * rn))
                                / 2);
  REJECT_ROS2(.3);
  CHECK(d.accepted_steps == 1 && d.rejected_steps == 1);
  nu.enforce_mean_energy_bounds = false;
  CHECK(ghl_m1_time_integrator_evolve_source_ros2(
              NULL, &nu, &g, &prim, &rates, .3, 2, &initial, &out, &ex, &d)
        == ghl_error_m1_null_pointer);
  ghl_m1_neutrino_state near = { .E = 4.0 / 3, .N = nextafter(1, 2) };
  ghl_abort_if_error(ghl_m1_time_integrator_evolve_source_ros2(
        &p, &nu, &g, &prim, &rates, .3, 2, &near, &out, &ex, &d));
  const long double tiny = ((long double)near.N - 1) * (rn * rn - 1);
  CHECK(fabsl(ex.dL_rad_cc - tiny) <= 128 * DBL_EPSILON * fabsl(tiny));
  rates.eta_N = rates.eta_N_cc = rates.kappa_a_N = rates.kappa_a_N_cc = 1e8;
  near.N = 2;
  ghl_abort_if_error(ghl_m1_time_integrator_evolve_source_ros2(
        &p, &nu, &g, &prim, &rates, .3, 2, &near, &out, &ex, &d));
  const long double stiff = ros2_amplification(-g.lapse * rates.kappa_a_N * .15L);
  CHECK(fabsl(out.N - (1 + stiff * stiff)) < 128 * DBL_EPSILON);

  // At number equilibrium the source is zero, but the ROS2 stage
  // denominator must still be representable before updating the state.
  rates.eta_N = rates.eta_N_cc = rates.kappa_a_N = rates.kappa_a_N_cc = DBL_MAX;
  const ghl_m1_neutrino_state balance = { .E = rates.J_eq, .N = rates.n_eq };
  out = sentinel;
  ex = saved_ex;
  CHECK(ghl_m1_time_integrator_evolve_source_ros2(
              &p, &nu, &g, &prim, &rates, 4., 2., &balance, &out, &ex, &d)
        == ghl_error_m1_implicit_solve_failure);
  CHECK(d.attempted_steps == 1 && d.rejected_steps == 1 && d.accepted_steps == 0);
  CHECK(!memcmp(&out, &sentinel, sizeof out) && !memcmp(&ex, &saved_ex, sizeof ex));
#undef REJECT_ROS2
}

/*
 * Opacities at DBL_MAX overflow the ROS2 Jacobian columns while the small
 * moments keep the stage right-hand sides representable; the checked
 * Jacobian must reject the step without writing the state or exchange.
 */
static void ros2_jacobian_overflow_state(void) {
  const ghl_m1_neutrino_parameters nu = { 0 };
  ghl_initialize_metric(1, 0, 0, 0, 1, 0, 0, 1, 0, 1, &g);
  prim = (ghl_primitive_quantities){ .u0 = 1 / sqrt(1 - .2 * .2), .vU = { .2, 0, 0 } };
  rates = (ghl_m1_neutrino_rates){ .species = ghl_m1_neutrino_nux,
                                   .kappa_s = DBL_MAX,
                                   .kappa_tr = DBL_MAX,
                                   .n_eq = 1,
                                   .J_eq = 1,
                                   .mean_energy = 1 };
  const ghl_m1_neutrino_state in = { .E = .01, .F = { -.0075, 0, 0 }, .N = 1 };
  const ghl_m1_neutrino_state sentinel = { .E = -9, .F = { -7, -6, -5 }, .N = -8 };
  ghl_m1_neutrino_state out = sentinel;
  ghl_m1_neutrino_exchange ex;
  memset(&ex, 0x5a, sizeof ex);
  const ghl_m1_neutrino_exchange ex_sentinel = ex;
  ghl_m1_time_integrator_diagnostics d;
  const ghl_error_codes_t rc = ghl_m1_time_integrator_evolve_source_ros2(
        &p, &nu, &g, &prim, &rates, 1e-10, 1., &in, &out, &ex, &d);
  CHECK(rc == ghl_error_m1_invalid_state);
  CHECK(d.attempted_steps == 1 && d.accepted_steps == 0 && d.rejected_steps == 1);
  CHECK(!d.closure_fallback_observed);
  CHECK(!memcmp(&out, &sentinel, sizeof out) && !memcmp(&ex, &ex_sentinel, sizeof ex));
}

static void ros2_arithmetic_failures(void) {
  const ghl_m1_neutrino_parameters nu = { 0 };
  const ghl_m1_neutrino_state sentinel = { .E = -1., .N = -2. };
  const ghl_m1_neutrino_exchange saved_exchange = { .dE_rad = -3., .dN_rad_total = -4. };
  const struct {
    double lapse, dt, energy, number, equilibrium_energy;
    double absorption, scattering, number_absorption;
    ghl_error_codes_t error;
    unsigned attempts;
  } cases[] = {
    // A finite projected source can overflow when multiplied by the lapse.
    { 2., 1., 1., .125, .75 * DBL_MAX, 1., 0., 0., ghl_error_m1_invalid_state, 0 },
    // The energy RHS is finite but the lapse-scaled number RHS overflows.
    { 2., 1., 1., .125, 1., 0., 0., DBL_MAX, ghl_error_m1_invalid_state, 0 },
    // The Jacobian fits before forming the ROS2 matrix.
    { 1., 4., 1., .125, 1., 0., DBL_MAX / 2., 0., ghl_error_m1_implicit_solve_failure,
      1 },
    // The matrix fits, but the first stage's h times RHS does not.
    { 1., 8., 1., .125, .75 * DBL_MAX, 1., 0., 0., ghl_error_m1_implicit_solve_failure,
      1 },
    // Comoving absorption itself overflows before applying lapse or h.
    { 1., 1., DBL_MAX / 4., .125, 1., 8., 0., 0., ghl_error_m1_invalid_state, 0 },
    // Reject an invalid input before constructing a linear system.
    { 1., 1., INFINITY, .125, 1., 1., 0., 0., ghl_error_m1_implicit_admissibility, 0 },
    { 1., 1., 1., -1., 1., 1., 0., 0., ghl_error_m1_invalid_state, 0 },
  };
  for(size_t i = 0; i < sizeof cases / sizeof cases[0]; ++i) {
    ghl_metric_quantities metric;
    const double lapse = cases[i].lapse;
    ghl_initialize_metric(lapse, 0., 0., 0., 1., 0., 0., 1., 0., 1., &metric);
    const ghl_primitive_quantities rest = { .u0 = 1. / lapse };
    const double energy_eq = cases[i].equilibrium_energy;
    const ghl_m1_neutrino_state initial = { .E = cases[i].energy, .N = cases[i].number };
    const ghl_m1_neutrino_rates local_rates
          = { .species = ghl_m1_neutrino_nue,
              .lepton_weight = 1.,
              .n_eq = 1.,
              .J_eq = energy_eq,
              .mean_energy = energy_eq,
              .eta_E = cases[i].absorption * energy_eq,
              .kappa_a_E = cases[i].absorption,
              .kappa_s = cases[i].scattering,
              .kappa_tr = cases[i].absorption + cases[i].scattering,
              .eta_N = cases[i].number_absorption,
              .eta_N_cc = cases[i].number_absorption,
              .kappa_a_N = cases[i].number_absorption,
              .kappa_a_N_cc = cases[i].number_absorption };
    ghl_m1_neutrino_state out = sentinel;
    ghl_m1_neutrino_exchange exchange = saved_exchange;
    ghl_m1_time_integrator_diagnostics diagnostics;
    CHECK(ghl_m1_time_integrator_evolve_source_ros2(
                &p, &nu, &metric, &rest, &local_rates, cases[i].dt, 1., &initial, &out,
                &exchange, &diagnostics)
          == cases[i].error);
    CHECK(diagnostics.attempted_steps == cases[i].attempts
          && diagnostics.rejected_steps == cases[i].attempts
          && diagnostics.accepted_steps == 0);
    CHECK(memcmp(&out, &sentinel, sizeof out) == 0);
    CHECK(memcmp(&exchange, &saved_exchange, sizeof exchange) == 0);
  }
}

static void check_ros2_flux_norm_overflow(void) {
  ghl_m1_parameters params = p;
  // The original thin pressure normalizes the slightly superunit flux.
  params.comoving_minerbo = false;
  params.epsilon_c = 0.0;
  ghl_metric_quantities metric;
  ghl_initialize_metric(1., 0., 0., 0., 1., 0., 0., 1., 0., 1., &metric);
  const ghl_primitive_quantities rest = { .u0 = 1. };
  const ghl_m1_neutrino_parameters nu = { 0 };
  const ghl_m1_neutrino_rates packet
        = { .species = ghl_m1_neutrino_nux, .n_eq = 1., .J_eq = 1., .mean_energy = 1. };
  const ghl_m1_neutrino_state initial
        = { .E = DBL_MAX, .F = { DBL_MAX, 2.0 * sqrt(DBL_EPSILON) * DBL_MAX }, .N = 1. };
  const ghl_m1_neutrino_state saved = { .E = -1., .N = -2. };
  const ghl_m1_neutrino_exchange saved_exchange = { .dE_rad = -3. };
  ghl_m1_neutrino_state out = saved;
  ghl_m1_neutrino_exchange exchange = saved_exchange;
  ghl_m1_time_integrator_diagnostics diagnostics;
  // The normalized flux is within the roundoff tolerance at the streaming
  // limit. The absolute flux norm used by the ROS2 Jacobian overflows.
  CHECK(ghl_m1_time_integrator_evolve_source_ros2(
              &params, &nu, &metric, &rest, &packet, 1., 1., &initial, &out, &exchange,
              &diagnostics)
        == ghl_error_m1_invalid_state);
  CHECK(diagnostics.attempted_steps == 1 && diagnostics.rejected_steps == 1
        && diagnostics.accepted_steps == 0 && !diagnostics.closure_fallback_observed);
  CHECK(memcmp(&out, &saved, sizeof out) == 0);
  CHECK(memcmp(&exchange, &saved_exchange, sizeof exchange) == 0);
}

static void check_ros2_comoving_range(void) {
  ghl_metric_quantities metric;
  ghl_initialize_metric(1., 0., 0., 0., 1., 0., 0., 1., 0., 1., &metric);
  const ghl_m1_neutrino_parameters nu = { 0 };
  const ghl_m1_neutrino_rates packet
        = { .species = ghl_m1_neutrino_nux, .n_eq = 1., .J_eq = 1., .mean_energy = 1. };
  const double energy = .4 * DBL_MAX;
  const ghl_m1_neutrino_state initial = { .E = energy, .F = { .1 * energy }, .N = 1. };
  const ghl_m1_rad_state radiation = { .E = energy, .F = { .1 * energy } };
  const ghl_m1_neutrino_state saved = { .E = -1., .N = -2. };
  const ghl_m1_neutrino_exchange saved_exchange = { .dE_rad = -3., .dN_rad_total = -4. };
  const ghl_primitive_quantities fluid[]
        = { { .u0 = 1. / .6, .vU = { .8 } }, { .u0 = 1., .vU = { 2. } } };
  const ghl_error_codes_t expected[]
        = { ghl_error_m1_invalid_state, ghl_error_u0_singular };
  for(size_t i = 0; i < sizeof fluid / sizeof fluid[0]; ++i) {
    // The first case solves the closure, then overflows the comoving
    // energy. The second rejects the fluid velocity during closure.
    ghl_m1_closure closure;
    CHECK(ghl_m1_compute_closure_with_primitives(
                &p, &metric, &fluid[i], &radiation, &closure)
          == (i == 0 ? ghl_success : expected[i]));
    ghl_m1_neutrino_state out = saved;
    ghl_m1_neutrino_exchange exchange = saved_exchange;
    ghl_m1_time_integrator_diagnostics d;
    CHECK(ghl_m1_time_integrator_evolve_source_ros2(
                &p, &nu, &metric, &fluid[i], &packet, 1., 1., &initial, &out, &exchange,
                &d)
          == expected[i]);
    CHECK(d.attempted_steps == 0 && d.rejected_steps == 0 && d.accepted_steps == 0);
    CHECK(memcmp(&out, &saved, sizeof out) == 0);
    CHECK(memcmp(&exchange, &saved_exchange, sizeof exchange) == 0);
  }
}

static void check_source_tolerance_rollback(void) {
  ghl_metric_quantities metric;
  ghl_initialize_metric(1., 0., 0., 0., 1., 0., 0., 1., 0., 1., &metric);
  const ghl_primitive_quantities rest = { .u0 = 1. };
  const ghl_m1_neutrino_parameters nu = { 0 };
  const ghl_m1_neutrino_rates local_rates = { .species = ghl_m1_neutrino_nue,
                                              .lepton_weight = 1.,
                                              .n_eq = 1.,
                                              .J_eq = 1.,
                                              .mean_energy = 1.,
                                              .eta_E = 1.,
                                              .kappa_a_E = 1.,
                                              .kappa_tr = 1.,
                                              .eta_N = 1.,
                                              .eta_N_cc = 1.,
                                              .kappa_a_N = 1.,
                                              .kappa_a_N_cc = 1. };
  const ghl_m1_neutrino_state initial = { .E = 2., .N = 2. };
  const ghl_m1_neutrino_state sentinel = { .E = -1., .N = -2. };
  const ghl_m1_neutrino_exchange saved_exchange = { .dE_rad = -3., .dN_rad_total = -4. };
  ghl_m1_neutrino_state out = sentinel;
  ghl_m1_neutrino_exchange exchange = saved_exchange;
  ghl_m1_time_integrator_diagnostics diagnostics;
  const ghl_m1_source_integrator_controls controls
        = { .time = { ghl_m1_time_integrator_backward_euler, 1.e-6, 0., 1., 2 } };
  // For N(0)=2, BE at h=1 gives N=1.5. Two h=.5 stages give
  // N=1+4/9. Both converge, but the difference exceeds the tolerance
  // and the minimum fraction forbids a retry.
  CHECK(ghl_m1_time_integrator_evolve_source(
              &p, &nu, &metric, &rest, &local_rates, 1., 1., &initial, &out, &exchange,
              &controls, &diagnostics)
        == ghl_error_m1_implicit_solve_failure);
  CHECK(diagnostics.attempted_steps == 1 && diagnostics.rejected_steps == 1
        && diagnostics.accepted_steps == 0);
  CHECK(memcmp(&out, &sentinel, sizeof out) == 0);
  CHECK(memcmp(&exchange, &saved_exchange, sizeof exchange) == 0);
}

static void check_sdirk_number_base_rollback(void) {
  ghl_metric_quantities metric;
  ghl_initialize_metric(1., 0., 0., 0., 1., 0., 0., 1., 0., 1., &metric);
  const ghl_primitive_quantities rest = { .u0 = 1. };
  const ghl_m1_neutrino_parameters nu = { .N_floor = .1 };
  const ghl_m1_neutrino_state initial = { .E = 1., .N = 1. };
  const ghl_m1_neutrino_state saved = { .E = -1., .N = -2. };
  const ghl_m1_neutrino_exchange saved_exchange = { .dE_rad = -3. };
  const ghl_m1_source_integrator_controls controls
        = { .time = { ghl_m1_time_integrator_sdirk2, .1, 0., 1., 2 } };
  // At the first stage this system moves halfway to LTE. The second
  // stage's shifted base extrapolates that change by 1+sqrt(2), so it
  // is negative for zero LTE number and overflows for the large target.
  const double dt = 1. / (1. - 1. / sqrt(2.));
  const double equilibrium[] = { 0., .95 * DBL_MAX };
  for(size_t i = 0; i < sizeof equilibrium / sizeof equilibrium[0]; ++i) {
    const double target = equilibrium[i];
    const ghl_m1_neutrino_rates packet = { .species = ghl_m1_neutrino_nue,
                                           .lepton_weight = 1.,
                                           .n_eq = target,
                                           .J_eq = target,
                                           .mean_energy = 1.,
                                           .eta_N = target,
                                           .eta_N_cc = target,
                                           .kappa_a_N = 1.,
                                           .kappa_a_N_cc = 1. };
    ghl_m1_neutrino_state out = saved;
    ghl_m1_neutrino_exchange exchange = saved_exchange;
    ghl_m1_time_integrator_diagnostics d;
    CHECK(ghl_m1_time_integrator_evolve_source(
                &p, &nu, &metric, &rest, &packet, dt, 1., &initial, &out, &exchange,
                &controls, &d)
          == ghl_error_m1_implicit_admissibility);
    CHECK(d.attempted_steps == 1 && d.rejected_steps == 1 && d.accepted_steps == 0);
    CHECK(memcmp(&out, &saved, sizeof out) == 0);
    CHECK(memcmp(&exchange, &saved_exchange, sizeof exchange) == 0);
  }
}

static void check_number_stage_range(void) {
  ghl_metric_quantities metric;
  ghl_initialize_metric(1., 0., 0., 0., 1., 0., 0., 1., 0., 1., &metric);
  const ghl_primitive_quantities rest = { .u0 = 1. };
  ghl_m1_neutrino_parameters nu = { 0 };
  ghl_m1_neutrino_rates packet = { .species = ghl_m1_neutrino_nue,
                                   .lepton_weight = 1.,
                                   .n_eq = 1.,
                                   .J_eq = 1.,
                                   .mean_energy = 1.,
                                   .eta_N = 10.,
                                   .eta_N_cc = 10.,
                                   .kappa_a_N = 10.,
                                   .kappa_a_N_cc = 10. };
  const ghl_m1_source_integrator_controls controls
        = { .time = { ghl_m1_time_integrator_backward_euler, 1., 0., 1., 2 } };
  ghl_m1_neutrino_state initial = { .E = 2., .N = DBL_MAX / 2. };
  ghl_m1_neutrino_state out;
  ghl_m1_neutrino_exchange exchange;
  ghl_m1_time_integrator_diagnostics d;
  // The direct imbalance overflows even though the BE quotient and
  // the sum of the two clipped decrements fit.
  ghl_abort_if_error(ghl_m1_time_integrator_evolve_source(
        &p, &nu, &metric, &rest, &packet, 1., DBL_MAX, &initial, &out, &exchange,
        &controls, &d));
  CHECK(d.accepted_steps == 1 && out.E == initial.E);
  CHECK(fabs(out.N / (initial.N / 36.) - 1.) <= 32. * DBL_EPSILON);
  CHECK(fabs(exchange.dL_rad_cc / (out.N - initial.N) - 1.) <= 32. * DBL_EPSILON);

  const ghl_m1_neutrino_state saved = { .E = -1., .N = -2. };
  const ghl_m1_neutrino_exchange saved_exchange = { .dE_rad = -3. };
  for(int test_case = 0; test_case < 3; ++test_case) {
    double dt = 1.;
    if(test_case == 0) {
      // E=2 cools to J=1.5 in the first stage. The initial current
      // is valid, but the stage current falls below its energy floor.
      packet.kappa_a_E = packet.kappa_tr = packet.eta_E = 1.;
      nu.J_floor = 1.75;
      initial.N = 1.;
    }
    else {
      /*
       * The initial zero-density current can use W in place of Gamma_N,
       * but an emitted population cannot carry a singular current. With
       * dt=1 the scaled BE update rejects it. With dt=.05 the direct BE
       * update succeeds and rebuilding the endpoint current rejects it.
       */
      packet.kappa_a_E = packet.kappa_tr = packet.eta_E = 0.;
      nu.J_floor = 0.;
      nu.Gamma_N_floor = 2.;
      initial.N = 0.;
      if(test_case == 2) {
        dt = .05;
      }
    }
    out = saved;
    exchange = saved_exchange;
    CHECK(ghl_m1_time_integrator_evolve_source(
                &p, &nu, &metric, &rest, &packet, dt, 1., &initial, &out, &exchange,
                &controls, &d)
          == ghl_error_m1_implicit_admissibility);
    CHECK(d.attempted_steps == 1 && d.rejected_steps == 1 && d.accepted_steps == 0);
    CHECK(memcmp(&out, &saved, sizeof out) == 0);
    CHECK(memcmp(&exchange, &saved_exchange, sizeof exchange) == 0);
  }
}

static void check_number_endpoint_overflow(void) {
  ghl_metric_quantities metric;
  ghl_initialize_metric(1., 0., 0., 0., 1., 0., 0., 1., 0., 1., &metric);
  const ghl_primitive_quantities fluid = { .u0 = 1.25, .vU = { .6 } };
  const ghl_m1_neutrino_parameters nu = { 0 };
  const ghl_m1_neutrino_rates packet = { .species = ghl_m1_neutrino_nue,
                                         .lepton_weight = 1.,
                                         .n_eq = DBL_MAX,
                                         .J_eq = DBL_MAX,
                                         .mean_energy = 1.,
                                         .eta_N = DBL_MAX,
                                         .eta_N_cc = DBL_MAX,
                                         .kappa_a_N = 1.,
                                         .kappa_a_N_cc = 1. };
  const ghl_m1_neutrino_state initial = { .E = 2., .F = { 1.8 }, .N = DBL_MAX };
  const ghl_m1_source_integrator_controls controls
        = { .time = { ghl_m1_time_integrator_backward_euler, .1, 0., 1., 1 } };
  const ghl_m1_neutrino_state saved = { .E = -1., .N = -2. };
  const ghl_m1_neutrino_exchange saved_exchange = { .dE_rad = -3. };
  ghl_m1_neutrino_state out = saved;
  ghl_m1_neutrino_exchange exchange = saved_exchange;
  ghl_m1_time_integrator_diagnostics diagnostics;
  // The comoving LTE number fits, but the forward flux in the moving fluid
  // makes Gamma_N > 1. The finite positive stage increment takes N past
  // DBL_MAX. Reject the step and preserve the caller's state and exchange.
  CHECK(ghl_m1_time_integrator_evolve_source(
              &p, &nu, &metric, &fluid, &packet, 1., 1., &initial, &out, &exchange,
              &controls, &diagnostics)
        == ghl_error_m1_implicit_admissibility);
  CHECK(diagnostics.attempted_steps == 1 && diagnostics.rejected_steps == 1
        && diagnostics.accepted_steps == 0);
  CHECK(memcmp(&out, &saved, sizeof out) == 0);
  CHECK(memcmp(&exchange, &saved_exchange, sizeof exchange) == 0);
}

static void check_source_undensitization_at_energy_floor(void) {
#if FLT_RADIX == 2 && DBL_MANT_DIG == 53 && FLT_EVAL_METHOD == 0
  const double volume = 0x1.c703afb7e9100p+0;
  ghl_metric_quantities metric;
  ghl_initialize_metric(1., 0., 0., 0., volume * volume, 0., 0., 1., 0., 1., &metric);
  ghl_m1_parameters params = p;
  params.E_floor = 0x1.203af9ee75616p-50;
  const ghl_primitive_quantities rest = { .u0 = 1. };
  const ghl_m1_neutrino_parameters nu = { 0 };
  const ghl_m1_neutrino_rates packet
        = { .species = ghl_m1_neutrino_nux, .n_eq = 1., .J_eq = 1., .mean_energy = 1. };
  const ghl_m1_source_integrator_controls controls
        = { .time = { ghl_m1_time_integrator_backward_euler, .1, 0., 1., 1 } };
  const ghl_m1_neutrino_state initial = { .E = params.E_floor, .N = 1. };
  const double U[4] = { metric.sqrt_detgamma * initial.E, 0., 0., 0. };
  double U_out[4];
  ghl_m1_time_integrator_diagnostics diagnostics;
  // Multiplying by the reciprocal (E/F residual) lands on the floor.
  // Dividing by the volume (complete source current) lands one ulp below.
  CHECK(ghl_m1_time_integrator_evolve_EF(
              &params, &metric, &rest, &packet, 0., U, U_out, &controls.time,
              &diagnostics)
        == ghl_success);
  const ghl_m1_neutrino_state saved = { .E = -1., .N = -2. };
  const ghl_m1_neutrino_exchange saved_exchange = { .dE_rad = -3. };
  ghl_m1_neutrino_state out = saved;
  ghl_m1_neutrino_exchange exchange = saved_exchange;
  CHECK(ghl_m1_time_integrator_evolve_source(
              &params, &nu, &metric, &rest, &packet, 0., 1., &initial, &out, &exchange,
              &controls, &diagnostics)
        == ghl_error_m1_invalid_state);
  CHECK(diagnostics.attempted_steps == 0);
  CHECK(memcmp(&out, &saved, sizeof out) == 0);
  CHECK(memcmp(&exchange, &saved_exchange, sizeof exchange) == 0);
#endif
}

#ifdef __linux__
static void check_newton_counter_overflow(void) {
  ghl_metric_quantities metric;
  ghl_initialize_metric(1., 0., 0., 0., 1., 0., 0., 1., 0., 1., &metric);
  const ghl_primitive_quantities rest = { .u0 = 1. };
  const ghl_m1_neutrino_rates packet
        = { .species = ghl_m1_neutrino_nux, .n_eq = 1., .J_eq = 1., .mean_energy = 1. };
  const ghl_m1_time_integrator_controls controls
        = { ghl_m1_time_integrator_backward_euler, .1, 0., 1., 1 };
  const double initial[4] = { 2., 0., 0., 0. };
  const double saved[4] = { -1., -2., -3., -4. };
  double result[4];
  memcpy(result, saved, sizeof result);
  ghl_m1_time_integrator_diagnostics diagnostics;
  // Model one more Newton iteration after the accumulated count reached
  // its range limit. The controller must reject the step without wrapping.
  newton_counter_override = &diagnostics;
  const ghl_error_codes_t error = ghl_m1_time_integrator_evolve_EF(
        &p, &metric, &rest, &packet, .3, initial, result, &controls, &diagnostics);
  newton_counter_override = NULL;
  CHECK(error == ghl_error_m1_implicit_solve_failure);
  CHECK(diagnostics.newton_iterations == ULLONG_MAX);
  CHECK(diagnostics.attempted_steps == 1 && diagnostics.rejected_steps == 1
        && diagnostics.accepted_steps == 0);
  CHECK(memcmp(result, saved, sizeof result) == 0);
}

static void check_zero_relative_scale(void) {
  ghl_metric_quantities metric;
  ghl_initialize_metric(1., 0., 0., 0., 1., 0., 0., 1., 0., 1., &metric);
  const ghl_primitive_quantities rest = { .u0 = 1. };
  const ghl_m1_neutrino_parameters nu = { 0 };
  const ghl_m1_neutrino_rates packet = { .species = ghl_m1_neutrino_nux,
                                         .kappa_s = .25,
                                         .kappa_tr = .25,
                                         .n_eq = 1.,
                                         .J_eq = 2.,
                                         .mean_energy = 2. };
  const ghl_m1_neutrino_state initial = { .E = 2., .N = 1. };
  const ghl_m1_neutrino_state saved = { .E = -1., .N = -2. };
  const ghl_m1_neutrino_exchange saved_exchange = { .dE_rad = -3. };
  const ghl_m1_source_integrator_controls controls
        = { .time = { ghl_m1_time_integrator_backward_euler, .1, 0., 1., 1 } };
  ghl_m1_time_integrator_diagnostics diagnostics;

  // The two half steps and the initial state have exactly zero flux.
  // Supply an admissible nonzero flux on the full step to check rejection
  // when its error is nonzero and the relative error scale is zero.
  coarse_flux_override = .125;
  stage_calls = 0;
  const double initial_ef[4] = { initial.E, 0., 0., 0. };
  const double saved_ef[4] = { -1., -2., -3., -4. };
  double ef[4];
  memcpy(ef, saved_ef, sizeof ef);
  CHECK(ghl_m1_time_integrator_evolve_EF(
              &p, &metric, &rest, &packet, .3, initial_ef, ef, &controls.time,
              &diagnostics)
        == ghl_error_m1_implicit_solve_failure);
  CHECK(stage_calls == 3 && diagnostics.attempted_steps == 1
        && diagnostics.rejected_steps == 1 && diagnostics.accepted_steps == 0);
  CHECK(memcmp(ef, saved_ef, sizeof ef) == 0);

  stage_calls = 0;
  ghl_m1_neutrino_state out = saved;
  ghl_m1_neutrino_exchange exchange = saved_exchange;
  CHECK(ghl_m1_time_integrator_evolve_source(
              &p, &nu, &metric, &rest, &packet, .3, 1., &initial, &out, &exchange,
              &controls, &diagnostics)
        == ghl_error_m1_implicit_solve_failure);
  coarse_flux_override = 0.0;
  CHECK(stage_calls == 3 && diagnostics.attempted_steps == 1
        && diagnostics.rejected_steps == 1 && diagnostics.accepted_steps == 0);
  CHECK(memcmp(&out, &saved, sizeof out) == 0);
  CHECK(memcmp(&exchange, &saved_exchange, sizeof exchange) == 0);
}

static void adaptive_stage_rollback(void) {
  ghl_metric_quantities metric;
  ghl_initialize_metric(1., 0., 0., 0., 1., 0., 0., 1., 0., 1., &metric);
  const ghl_m1_neutrino_parameters nu = { 0 };
  const ghl_primitive_quantities rest = { .u0 = 1. };
  const ghl_m1_neutrino_rates packet = { .species = ghl_m1_neutrino_nux,
                                         .kappa_s = .25,
                                         .kappa_tr = .25,
                                         .n_eq = 1.,
                                         .J_eq = 2.,
                                         .mean_energy = 2. };
  const ghl_m1_neutrino_state initial = { .E = 2., .F = { .2 }, .N = 1. };
  const double initial_ef[4] = { 2., .2, 0., 0. };
  const double saved_ef[4] = { -1., -2., -3., -4. };
  const ghl_m1_neutrino_state saved = { .E = -1., .N = -2. };
  const ghl_m1_neutrino_exchange saved_exchange = { .dE_rad = -3. };
  const struct {
    unsigned residual, stage;
    bool fallback;
    ghl_m1_time_integrator_method_t method;
  } faults[] = {
    { 1, 0, false, ghl_m1_time_integrator_sdirk2 },
    { 2, 0, false, ghl_m1_time_integrator_sdirk2 },
    { 2, 0, true, ghl_m1_time_integrator_sdirk2 },
    { 0, 1, false, ghl_m1_time_integrator_sdirk2 },
    { 0, 1, true, ghl_m1_time_integrator_backward_euler },
    { 0, 3, false, ghl_m1_time_integrator_backward_euler },
  };
  for(size_t i = 0; i < sizeof faults / sizeof faults[0]; ++i) {
    const ghl_m1_source_integrator_controls controls
          = { .time = { faults[i].method, .1, 0., .25, 8 } };
    const ghl_error_codes_t expected = faults[i].fallback
                                             ? ghl_error_m1_implicit_admissibility
                                             : ghl_error_m1_invalid_metric;
    const unsigned attempts = faults[i].residual == 1 ? 0 : 1;
    reject_residual = faults[i].residual;
    reject_stage = faults[i].stage;
    report_closure_fallback = faults[i].fallback;
    stage_error = ghl_error_m1_invalid_metric;
    ghl_m1_time_integrator_diagnostics d;
    residual_calls = stage_calls = 0;
    double ef[4];
    memcpy(ef, saved_ef, sizeof ef);
    CHECK(ghl_m1_time_integrator_evolve_EF(
                &p, &metric, &rest, &packet, .3, initial_ef, ef, &controls.time, &d)
          == expected);
    CHECK(d.attempted_steps == attempts && d.rejected_steps == attempts
          && !d.accepted_steps && d.closure_fallback_observed == faults[i].fallback);
    CHECK(residual_calls == reject_residual && stage_calls == reject_stage);
    CHECK(memcmp(ef, saved_ef, sizeof ef) == 0);

    residual_calls = stage_calls = 0;
    ghl_m1_neutrino_state out = saved;
    ghl_m1_neutrino_exchange exchange = saved_exchange;
    CHECK(ghl_m1_time_integrator_evolve_source(
                &p, &nu, &metric, &rest, &packet, .3, 1., &initial, &out, &exchange,
                &controls, &d)
          == expected);
    CHECK(d.attempted_steps == attempts && d.rejected_steps == attempts
          && !d.accepted_steps && d.closure_fallback_observed == faults[i].fallback);
    CHECK(residual_calls == reject_residual && stage_calls == reject_stage);
    CHECK(memcmp(&out, &saved, sizeof out) == 0);
    CHECK(memcmp(&exchange, &saved_exchange, sizeof exchange) == 0);
    reject_residual = reject_stage = 0;
  }

#if FLT_RADIX == 2 && FLT_EVAL_METHOD == 0
  // Accept the first half-step, then model repeated convergence failures.
  // The scheduler must stop when adding the next fraction to one half
  // rounds back to one half. Neither output may contain the accepted step.
  const double time_resolution = DBL_EPSILON / 4.;
  const unsigned attempts = DBL_MANT_DIG + 2;
  const ghl_m1_source_integrator_controls resolution_controls
        = { .time = { ghl_m1_time_integrator_backward_euler, .1, 0.,
                      time_resolution / 2., attempts + 1 } };
  reject_at_time_resolution = true;
  stage_calls = 0;
  double ef[4];
  memcpy(ef, saved_ef, sizeof ef);
  ghl_m1_time_integrator_diagnostics d;
  CHECK(ghl_m1_time_integrator_evolve_EF(
              &p, &metric, &rest, &packet, .3, initial_ef, ef, &resolution_controls.time,
              &d)
        == ghl_error_m1_implicit_solve_failure);
  CHECK(d.attempted_steps == attempts && d.accepted_steps == 1
        && d.rejected_steps == attempts - 1);
  CHECK(memcmp(ef, saved_ef, sizeof ef) == 0);

  stage_calls = 0;
  ghl_m1_neutrino_state out = saved;
  ghl_m1_neutrino_exchange exchange = saved_exchange;
  CHECK(ghl_m1_time_integrator_evolve_source(
              &p, &nu, &metric, &rest, &packet, .3, 1., &initial, &out, &exchange,
              &resolution_controls, &d)
        == ghl_error_m1_implicit_solve_failure);
  reject_at_time_resolution = false;
  CHECK(d.attempted_steps == attempts && d.accepted_steps == 1
        && d.rejected_steps == attempts - 1);
  CHECK(memcmp(&out, &saved, sizeof out) == 0);
  CHECK(memcmp(&exchange, &saved_exchange, sizeof exchange) == 0);
#endif
}

static void ros2_dense_solver_rollback(void) {
  ghl_metric_quantities metric;
  ghl_initialize_metric(1., 0., 0., 0., 1., 0., 0., 1., 0., 1., &metric);
  const ghl_m1_neutrino_parameters nu = { 0 };
  const ghl_primitive_quantities rest = { .u0 = 1. };
  const ghl_m1_neutrino_state initial = { .E = 2., .F = { .2 }, .N = 2. };
  const ghl_m1_neutrino_rates local_rates = { .species = ghl_m1_neutrino_nue,
                                              .lepton_weight = 1.,
                                              .n_eq = 1.,
                                              .J_eq = 1.,
                                              .mean_energy = 1.,
                                              .eta_E = 1.,
                                              .kappa_a_E = 1.,
                                              .kappa_tr = 1.,
                                              .eta_N = 1.,
                                              .eta_N_cc = 1.,
                                              .kappa_a_N = 1.,
                                              .kappa_a_N_cc = 1. };
  const ghl_m1_neutrino_state sentinel = { .E = -1., .N = -2. };
  const ghl_m1_neutrino_exchange saved_exchange = { .dE_rad = -3., .dN_rad_total = -4. };

  // A failed quadrature must discard the just-computed endpoint, including
  // any earlier accepted ROS2 half-step.
  for(int ros = 0; ros <= 1; ++ros) {
    const ghl_m1_source_integrator_controls controls
          = { .time = { ghl_m1_time_integrator_backward_euler, 1., 0., 1., 2 } };
    ghl_m1_neutrino_state out = sentinel;
    ghl_m1_neutrino_exchange exchange = saved_exchange;
    ghl_m1_time_integrator_diagnostics diagnostics;
    reject_quadrature = 1 + ros;
    const ghl_error_codes_t error
          = ros ? ghl_m1_time_integrator_evolve_source_ros2(
                        &p, &nu, &metric, &rest, &local_rates, .3, 1., &initial, &out,
                        &exchange, &diagnostics)
                : ghl_m1_time_integrator_evolve_source(
                        &p, &nu, &metric, &rest, &local_rates, .3, 1., &initial, &out,
                        &exchange, &controls, &diagnostics);
    CHECK(error == ghl_error_m1_invalid_state && reject_quadrature == 0);
    CHECK(diagnostics.accepted_steps == (unsigned)ros);
    CHECK(memcmp(&out, &sentinel, sizeof out) == 0);
    CHECK(memcmp(&exchange, &saved_exchange, sizeof exchange) == 0);
    reject_quadrature = 0;
  }

  // Fail the first factorization or the final solve after one accepted
  // half-step. The latter must also discard the accepted exchange.
  for(unsigned accepted = 0; accepted < 2; ++accepted) {
    reject_ros2_factor = accepted ? 0 : 1;
    reject_ros2_solve = accepted ? 4 : 0;
    ros2_factor_calls = ros2_solve_calls = 0;
    ghl_m1_neutrino_state out = sentinel;
    ghl_m1_neutrino_exchange exchange = saved_exchange;
    ghl_m1_time_integrator_diagnostics diagnostics;
    CHECK(ghl_m1_time_integrator_evolve_source_ros2(
                &p, &nu, &metric, &rest, &local_rates, .3, 1., &initial, &out, &exchange,
                &diagnostics)
          == ghl_error_m1_implicit_solve_failure);
    CHECK(ros2_factor_calls == reject_ros2_factor
          && ros2_solve_calls == reject_ros2_solve);
    reject_ros2_factor = reject_ros2_solve = 0;
    CHECK(diagnostics.accepted_steps == accepted && diagnostics.rejected_steps == 1);
    CHECK(diagnostics.attempted_steps == accepted + 1);
    CHECK(memcmp(&out, &sentinel, sizeof out) == 0);
    CHECK(memcmp(&exchange, &saved_exchange, sizeof exchange) == 0);
  }
}
#endif

static void check_densitized_timestep_overflow(void) {
  // With densitized flux 1 and scattering opacity 2, the first stage
  // requires a flux increment of -2 DBL_MAX, beyond binary64 range.
  ghl_initialize_metric(1., 0., 0., 0., 4., 0., 0., 4., 0., 4., &g);
  prim = (ghl_primitive_quantities){ .u0 = 1. };
  rates = (ghl_m1_neutrino_rates){ .species = ghl_m1_neutrino_nux,
                                   .n_eq = 1.,
                                   .J_eq = 1.,
                                   .mean_energy = 1.,
                                   .kappa_s = 2.,
                                   .kappa_tr = 2. };
  const ghl_m1_source_integrator_controls c
        = { { ghl_m1_time_integrator_backward_euler, .5, 0., 1., 1 }, 0., 0. };
  ghl_m1_time_integrator_diagnostics d;
  const double U[4] = { 8., 1., 0., 0. }, sentinel[4] = { -1., -2., -3., -4. };
  double V[4];
  memcpy(V, sentinel, sizeof V);
  CHECK(ghl_m1_time_integrator_evolve_EF(
              &p, &g, &prim, &rates, DBL_MAX, U, V, &c.time, &d)
        == ghl_error_m1_invalid_state);
  CHECK(d.attempted_steps == 1 && d.rejected_steps == 1 && !d.closure_fallback_observed);
  CHECK(!memcmp(V, sentinel, sizeof V));

  const ghl_m1_neutrino_parameters nu = { 0 };
  const ghl_m1_neutrino_state in = { .E = 1., .F = { .125, 0., 0. }, .N = 1. };
  const ghl_m1_neutrino_state saved = { .E = -1., .N = -2. };
  ghl_m1_neutrino_state out = saved;
  ghl_m1_neutrino_exchange exchange = { .dE_rad = -3., .dN_rad_total = -4. };
  CHECK(ghl_m1_time_integrator_evolve_source(
              &p, &nu, &g, &prim, &rates, DBL_MAX, 1., &in, &out, &exchange, &c, &d)
        == ghl_error_m1_invalid_state);
  CHECK(d.attempted_steps == 1 && d.rejected_steps == 1 && !d.closure_fallback_observed);
  CHECK(!memcmp(&out, &saved, sizeof out));
  CHECK(exchange.dE_rad == -3. && exchange.dN_rad_total == -4.);

  // A finite coordinate timestep can overflow after multiplication by the
  // lapse. Both complete source integrators reject it before any attempt.
  ghl_metric_quantities large_lapse;
  ghl_initialize_metric(2., 0., 0., 0., 1., 0., 0., 1., 0., 1., &large_lapse);
  const ghl_primitive_quantities rest = { .u0 = .5 };
  CHECK(ghl_m1_time_integrator_evolve_source(
              &p, &nu, &large_lapse, &rest, &rates, DBL_MAX, 1., &in, &out, &exchange,
              &c, &d)
        == ghl_error_m1_invalid_state);
  CHECK(d.attempted_steps == 0 && !memcmp(&out, &saved, sizeof out));
  CHECK(exchange.dE_rad == -3. && exchange.dN_rad_total == -4.);
  CHECK(ghl_m1_time_integrator_evolve_source_ros2(
              &p, &nu, &large_lapse, &rest, &rates, DBL_MAX, 1., &in, &out, &exchange,
              &d)
        == ghl_error_m1_invalid_state);
  CHECK(d.attempted_steps == 0 && !memcmp(&out, &saved, sizeof out));
  CHECK(exchange.dE_rad == -3. && exchange.dN_rad_total == -4.);
}

/*
 * Refused baryon densities and leftover pair-emission rates are rejected at
 * the checked boundary of every evolution entry point, before any step is
 * attempted. The state and exchange retain their initial test values.
 */
static void boundary_baryon_and_pair_rates(void) {
  const ghl_m1_neutrino_parameters nu = { 0 };
  const ghl_m1_neutrino_state initial = { .E = 3., .F = { .2 }, .N = 1. };
  const ghl_m1_neutrino_state sentinel = { .E = -9., .F = { -7., -6., -5. }, .N = -8. };
  ghl_m1_neutrino_exchange ex_sentinel;
  memset(&ex_sentinel, 0x5a, sizeof ex_sentinel);
  const ghl_m1_source_integrator_controls c
        = { { ghl_m1_time_integrator_backward_euler, .5, 0., 1., 1 }, 0., 0. };
  const double refused[] = { NAN, 0., -1. };
  for(size_t i = 0; i < sizeof refused / sizeof refused[0]; ++i) {
    ghl_m1_neutrino_state out = sentinel;
    ghl_m1_neutrino_exchange ex = ex_sentinel;
    ghl_m1_time_integrator_diagnostics d;
    CHECK(ghl_m1_time_integrator_evolve_source(
                &p, &nu, &g, &prim, &rates, .3, refused[i], &initial, &out, &ex, &c, &d)
          == ghl_error_m1_invalid_state);
    CHECK(d.attempted_steps == 0);
    CHECK(!memcmp(&out, &sentinel, sizeof out) && !memcmp(&ex, &ex_sentinel, sizeof ex));
    out = sentinel;
    ex = ex_sentinel;
    CHECK(ghl_m1_time_integrator_evolve_source_ros2(
                &p, &nu, &g, &prim, &rates, .3, refused[i], &initial, &out, &ex, &d)
          == ghl_error_m1_invalid_state);
    CHECK(d.attempted_steps == 0);
    CHECK(!memcmp(&out, &sentinel, sizeof out) && !memcmp(&ex, &ex_sentinel, sizeof ex));
  }
  // The number-channel leftover is refused even when the energy channel is
  // clean, and conversely, before the residual boundary is evaluated.
  const double in[4] = { 3., .2, 0., 0. }, ef_sentinel[4] = { -1., -2., -3., -4. };
  double ef[4];
  memcpy(ef, ef_sentinel, sizeof ef);
  ghl_m1_neutrino_rates paired = rates;
  paired.eta_N_pair[0] = .1;
  ghl_m1_time_integrator_diagnostics d;
  CHECK(ghl_m1_time_integrator_evolve_EF(&p, &g, &prim, &paired, .3, in, ef, &c.time, &d)
        == ghl_error_m1_microphysics_failure);
  CHECK(d.attempted_steps == 0 && !memcmp(ef, ef_sentinel, sizeof ef));
  ghl_m1_neutrino_state out = sentinel;
  ghl_m1_neutrino_exchange ex = ex_sentinel;
  paired = rates;
  paired.eta_E_pair[0] = .1;
  CHECK(ghl_m1_time_integrator_evolve_source_ros2(
              &p, &nu, &g, &prim, &paired, .3, 2., &initial, &out, &ex, &d)
        == ghl_error_m1_microphysics_failure);
  CHECK(!memcmp(&out, &sentinel, sizeof out) && !memcmp(&ex, &ex_sentinel, sizeof ex));

  // Non-CC absorption needs a partner even when the equilibrium number
  // and both emissivities vanish. Bremsstrahlung also needs its partner.
  const ghl_m1_neutrino_rates needs_partner[]
        = { { .species = ghl_m1_neutrino_nue,
              .lepton_weight = 1.,
              .mean_energy = 1.,
              .kappa_a_N = 1.,
              .kappa_a_N_cc = .5 },
            { .species = ghl_m1_neutrino_nue,
              .lepton_weight = 1.,
              .mean_energy = 1.,
              .n_eq = 1.,
              .J_eq = 1.,
              .eta_N_pair = { [ghl_m1_neutrino_pair_process_bremsstrahlung] = .1 } } };
  for(size_t i = 0; i < sizeof needs_partner / sizeof needs_partner[0]; ++i) {
    CHECK(ghl_m1_validate_neutrino_rates(&needs_partner[i], NULL) == ghl_success);
    CHECK(ghl_m1_time_integrator_evolve_source(
                &p, &nu, &g, &prim, &needs_partner[i], .3, 2., &initial, &out, &ex, &c,
                &d)
          == ghl_error_m1_microphysics_failure);
    CHECK(d.attempted_steps == 0);
    CHECK(memcmp(&out, &sentinel, sizeof out) == 0);
    CHECK(memcmp(&ex, &ex_sentinel, sizeof ex) == 0);
  }
}

static void check_source_quadrature(void) {
  double sum = DBL_MAX, tail = 0.;
  CHECK(ghl_m1_accumulate_lepton(DBL_MAX, &sum, &tail) == ghl_error_m1_invalid_state);
  CHECK(sum == DBL_MAX && tail == 0.);
  // At an even power of two a half-ulp increment goes entirely to
  // compensation. The same increment overflows a saturated tail.
  sum = 0x1p1023;
  tail = DBL_MAX;
  CHECK(ghl_m1_accumulate_lepton(0x1p970, &sum, &tail) == ghl_error_m1_invalid_state);
  CHECK(sum == 0x1p1023 && tail == DBL_MAX);
  tail = 0.;
  ghl_abort_if_error(ghl_m1_accumulate_lepton(1., &sum, &tail));
  ghl_abort_if_error(ghl_m1_accumulate_lepton(-0x1p1023, &sum, &tail));
  CHECK(sum == 0. && tail == 1.);
  CHECK(ghl_m1_source_error_ratio(INFINITY, 1., 1., 1., 1., 1., 0.) == INFINITY);
  CHECK(ghl_m1_source_error_ratio(1., 1., 1., 0., .25, 1., -.125L) == .5L);
}

int main(void) {
  ghl_abort_if_error(ghl_m1_initialize(1e-5, 1e-15, 1, 1e-6, 1e-10, 100, 8e-14, &p));
  ghl_initialize_metric(.8, 0, 0, 0, 1, 0, 0, 1, 0, 1, &g);
  prim = (ghl_primitive_quantities){ .u0 = 1 / .8 };
  rates = (ghl_m1_neutrino_rates){ .species = ghl_m1_neutrino_nue,
                                   .lepton_weight = 1,
                                   .eta_E = 2,
                                   .kappa_a_E = 1.5,
                                   .kappa_s = .5,
                                   .kappa_tr = 2,
                                   .n_eq = 1,
                                   .J_eq = 4.0 / 3,
                                   .mean_energy = 4.0 / 3 };
  check_source_quadrature();
  exact_rest();
  check_invalid_time_controls();
  check_missing_arguments();
  check_half_step_underflow();
  check_number_absorption_scaling();
  check_error_scale_range();
  adaptive_and_failure();
  complete_rest_and_rollback();
  moving_reference();
  complete_moving();
  ros2_fixed_source();
  ros2_jacobian_overflow_state();
  ros2_arithmetic_failures();
  check_ros2_flux_norm_overflow();
  check_ros2_comoving_range();
  check_source_tolerance_rollback();
  check_sdirk_number_base_rollback();
  check_number_stage_range();
  check_number_endpoint_overflow();
  check_source_undensitization_at_energy_floor();
#ifdef __linux__
  check_newton_counter_overflow();
  check_zero_relative_scale();
  adaptive_stage_rollback();
  ros2_dense_solver_rollback();
#endif
  check_densitized_timestep_overflow();
  boundary_baryon_and_pair_rates();
  return failures ? 1 : 0;
}
