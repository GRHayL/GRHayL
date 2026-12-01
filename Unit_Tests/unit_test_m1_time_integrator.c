#include "ghl_m1_time_integrator.h"
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

static int failures;
#define CHECK(x)                                      \
  do {                                                \
    if(!(x)) {                                        \
      fprintf(stderr, "line %d: %s\n", __LINE__, #x); \
      ++failures;                                     \
    }                                                 \
  } while(0)
static ghl_m1_parameters p;
static ghl_metric_quantities g;
static ghl_primitive_quantities prim;
static ghl_m1_neutrino_rates rates;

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
  /* Four accepted SDIRK stages; 1+(1-gamma)/gamma bounds propagation of a
   * stage perturbation through the shifted base for this dissipative case.
   * Add arithmetic roundoff to the configured nonlinear residual budget. */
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
        CHECK(ghl_m1_time_integrator_evolve_EF(
                    &p, &g, &prim, &rates, dt / n, u, u, &c, &d)
              == ghl_success);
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

static void check_half_step_underflow(void) {
  const ghl_m1_time_integrator_controls time
        = { ghl_m1_time_integrator_backward_euler, 1., 0., 1., 1 };
  const ghl_m1_source_integrator_controls controls = { .time = time };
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
  /* The full interval is positive, but its two required half steps round to zero. */
  const double dt = nextafter(0., 1.);
  CHECK(ghl_m1_time_integrator_evolve_EF(
              &p, &g, &prim, &transparent, dt, in, ef, &time, &diagnostics)
        == ghl_error_m1_implicit_solve_failure);
  CHECK(diagnostics.rejected_steps == 1 && diagnostics.accepted_steps == 0);
  CHECK(!memcmp(ef, saved_ef, sizeof ef));
  CHECK(ghl_m1_time_integrator_evolve_source(
              &p, &nu, &g, &prim, &transparent, dt, 1., &initial, &out, &exchange,
              &controls, &diagnostics)
        == ghl_error_m1_implicit_solve_failure);
  CHECK(diagnostics.rejected_steps == 1 && diagnostics.accepted_steps == 0);
  CHECK(out.E == -1. && out.N == -2. && exchange.dE_rad == -3.);
  CHECK(ghl_m1_time_integrator_evolve_source_ros2(
              &p, &nu, &g, &prim, &transparent, dt, 1., &initial, &out, &exchange,
              &diagnostics)
        == ghl_error_m1_implicit_solve_failure);
  CHECK(diagnostics.attempted_steps == 0 && diagnostics.accepted_steps == 0);
  CHECK(out.E == -1. && out.N == -2. && exchange.dE_rad == -3.);
}

static void adaptive_and_failure(void) {
  const double in[4] = { 3, .2, 0, 0 }, sentinel[4] = { -1, -2, -3, -4 };
  double out[4];
  memcpy(out, sentinel, sizeof out);
  ghl_m1_time_integrator_controls c
        = { ghl_m1_time_integrator_sdirk2, 1e-8, 0, 1.0 / 1024, 1034 };
  ghl_m1_time_integrator_diagnostics d;
  CHECK(ghl_m1_time_integrator_evolve_EF(&p, &g, &prim, &rates, .3, in, out, &c, &d)
        == ghl_success);
  CHECK(d.rejected_steps > 0 && d.accepted_steps > 1 && d.largest_accepted_error <= 1);
  const double exact
        = rates.J_eq + (in[0] - rates.J_eq) * exp(-g.lapse * rates.kappa_a_E * .3);
  const double error = fabs(out[0] - exact);
  printf(
        "adaptive accepted=%u rejected=%u continuum_error=%.9g\n", d.accepted_steps,
        d.rejected_steps, error);
  c.relative_tolerance = 1e-5;
  CHECK(ghl_m1_time_integrator_evolve_EF(&p, &g, &prim, &rates, .3, in, out, &c, &d)
        == ghl_success);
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
  paired.inverse_annihilation = (ghl_pair_inverse_material){
    .unblocked_number = 1., .temperature = 1., .mu_e = 10., .degenerate_fraction = 1.
  };
  CHECK(ghl_m1_time_integrator_evolve_EF(&p, &g, &prim, &paired, .3, in, out, &c, &d)
        == ghl_error_m1_microphysics_failure);
  CHECK(memcmp(out, sentinel, sizeof out) == 0);
  CHECK(ghl_m1_time_integrator_evolve_EF(&p, &g, &prim, &rates, 0, in, out, &c, &d)
        == ghl_success);
  CHECK(memcmp(out, in, sizeof out) == 0 && d.accepted_steps == 0);
  /* Caller controls here are test inputs, not recommended production defaults.
   * 1034 attempts covers 1024 dyadic accepted intervals plus ten halvings. */
  c.min_substep_fraction = 1.0 / 1024;
  c.relative_tolerance = 1e-3;
  CHECK(ghl_m1_time_integrator_evolve_EF(&p, &g, &prim, &rates, 10, in, out, &c, &d)
        == ghl_success);
  CHECK(out[0] > 0 && d.rejected_steps > 0 && !d.closure_fallback_observed);
}

/* Independent RK4 applied to the analytically contracted absorption source.
 * The production closure supplies Pxx, so this is a SAME-MODEL ODE reference,
 * not an independent angular truth and not the production source routine. */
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
  CHECK(ghl_m1_time_integrator_evolve_EF(&p, &g, &prim, &rates, .1, initial, be, &c, &d)
        == ghl_success);
  c = (ghl_m1_time_integrator_controls){ ghl_m1_time_integrator_sdirk2, 1e-8, 0,
                                         1.0 / 1024, 1034 };
  const int status = ghl_m1_time_integrator_evolve_EF(
        &p, &g, &prim, &rates, .1, initial, sd, &c, &d);
  printf(
        "moving status=%d attempts=%u accepted=%u rejected=%u fallback=%d smallest=%g\n",
        status, d.attempted_steps, d.accepted_steps, d.rejected_steps,
        d.closure_fallback_observed, d.smallest_accepted_step);
  CHECK(status == ghl_success);
  const double be_error = fmax(fabs(be[0] - fine[0]), fabs(be[1] - fine[1]));
  const double sd_error = fmax(fabs(sd[0] - fine[0]), fabs(sd[1] - fine[1]));
  printf(
        "moving same-model ODE reference_spread=%.9g BE_error=%.9g SDIRK2_error=%.9g\n",
        spread, be_error, sd_error);
  CHECK(sd_error + 2 * spread < be_error);
  /* Zero-flux moving state invokes the documented Eulerian closure fallback;
   * the accuracy-only path must refuse it without publishing an endpoint. */
  const double fallback_state[4] = { 1, 0, 0, 0 }, sentinel[4] = { -1, -2, -3, -4 };
  memcpy(sd, sentinel, sizeof sd);
  CHECK(ghl_m1_time_integrator_evolve_EF(
              &p, &g, &prim, &rates, .1, fallback_state, sd, &c, &d)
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
          CHECK(ghl_m1_time_integrator_evolve_source(
                      &p, &nu, &g, &prim, &rates, .3 / n, 2, &s, &s, &ex, &c, &d)
                == ghl_success);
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
        /* The independent amplification identity above fixes the method's
         * order without introducing a fitted empirical convergence cutoff. */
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
  CHECK(ghl_m1_time_integrator_evolve_source(
              &p, &nu, &g, &prim, &rates, .3, 2, &initial, &out, &ex, &c, &d)
        == ghl_success);
  const double tight_error = fabs(out.N - (1 + exp(-.8 * .7 * .3)));
  const unsigned successful_attempts = d.attempted_steps;
  c.time.relative_tolerance = 1e-4;
  CHECK(ghl_m1_time_integrator_evolve_source(
              &p, &nu, &g, &prim, &rates, .3, 2, &initial, &out, &ex, &c, &d)
        == ghl_success);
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
  CHECK(ghl_m1_time_integrator_evolve_source(
              &p, &nu, &g, &prim, &rates, 0, 2, &initial, &out, &ex, &c, &d)
        == ghl_success);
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
  /* The first energy stage cools below the comoving J floor while the
   * initial state satisfies it. Reject the stage before updating number. */
  const ghl_m1_source_integrator_controls adaptive = c;
  c.time.method = ghl_m1_time_integrator_backward_euler;
  c.time.min_substep_fraction = 1.0;
  nu.J_floor = 2.9;
  REJECT_COMPLETE(ghl_error_m1_implicit_admissibility);
  CHECK(d.attempted_steps == 1 && d.rejected_steps == 1 && !d.closure_fallback_observed);
  nu.J_floor = 0.0;
  c = adaptive;
  c.number_absolute_tolerance = -1;
  REJECT_COMPLETE(ghl_error_m1_invalid_state);
  c.number_absolute_tolerance = 1e-10;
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
  /* A converged step must still roll back if the matter lepton increment
   * cannot be expressed at the supplied positive baryon density. */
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
  /* Strong damping at fluid rest has a finite BE endpoint even when
   * multiplying the initial number density by its opacity overflows. */
  const ghl_m1_source_integrator_controls stiff_be
        = { { ghl_m1_time_integrator_backward_euler, .5, 0., 1., 1 }, 0., 0. };
  ghl_m1_neutrino_rates stiff_rates = rates;
  stiff_rates.eta_N = stiff_rates.eta_N_cc = stiff_rates.kappa_a_N
        = stiff_rates.kappa_a_N_cc = 1.e307;
  const ghl_m1_neutrino_state excess = { .E = rates.J_eq, .N = 64. };
  CHECK(ghl_m1_time_integrator_evolve_source(
              &p, &nu, &g, &prim, &stiff_rates, .5, 2., &excess, &out, &ex, &stiff_be,
              &d)
        == ghl_success);
  CHECK(out.N == rates.n_eq && ex.dL_rad_cc == out.N - excess.N);
  /* The rounded endpoint can remain unchanged while physical exchange is
   * nonzero. The independent amplification formula must still hold for L. */
  ghl_m1_neutrino_state near = { .E = 4.0 / 3, .N = nextafter(1.0, 2.0) };
  const long double amp = amplification(1, -.8L * .7L * .3L / 2);
  const long double tiny_lepton = ((long double)near.N - 1) * (amp * amp - 1);
  ghl_m1_source_integrator_controls near_controls
        = { { ghl_m1_time_integrator_sdirk2, .5, 0, 1, 1 }, 0, 0 };
  CHECK(ghl_m1_time_integrator_evolve_source(
              &p, &nu, &g, &prim, &rates, .3, 2, &near, &out, &ex, &near_controls, &d)
        == ghl_success);
  CHECK(fabsl(ex.dL_rad_cc - tiny_lepton) <= 128 * DBL_EPSILON * fabsl(tiny_lepton));
  CHECK(ghl_m1_time_integrator_evolve_source(
              NULL, &nu, &g, &prim, &rates, .3, 2, &initial, &out, &ex, &c, &d)
        == ghl_error_m1_null_pointer);
  /* Strong number damping exercises the quotient rather than cancellation
   * of base.N with an almost equal decrement. */
  rates.eta_N = rates.kappa_a_N = rates.eta_N_cc = rates.kappa_a_N_cc = 1e16;
  c.time.method = ghl_m1_time_integrator_backward_euler;
  c.time.relative_tolerance = 1;
  CHECK(ghl_m1_time_integrator_evolve_source(
              &p, &nu, &g, &prim, &rates, .3, 2, &initial, &out, &ex, &c, &d)
        == ghl_success);
  CHECK(out.N == 1 && fabs(ex.dL_rad_cc + 1) < 16 * DBL_EPSILON);
#undef REJECT_COMPLETE
}

/* Independent number ODE contraction; only angular closure is shared.
 * Gamma_N = W(E-vF)/J and J=W^2(E-2vF+v^2 Pxx) in this flat 1D case. */
static void complete_rhs(const double y[3], double f[3]) {
  rhs(y, f);
  const double v = prim.vU[0], W = prim.u0;
  const ghl_m1_rad_state s = { .E = y[0], .F = { y[1], 0, 0 } };
  ghl_m1_closure cl;
  CHECK(ghl_m1_compute_closure_with_primitives(&p, &g, &prim, &s, &cl) == ghl_success);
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
  /* moving_reference has prepared a flat, pure absorption background. */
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
  CHECK(ghl_m1_time_integrator_evolve_source(
              &p, &nu, &g, &prim, &rates, .1, 2, &in, &out, &ex, &c, &d)
        == ghl_success);
  const double be_error = fabs(out.N - ref[2]);
  c.time = (ghl_m1_time_integrator_controls){ ghl_m1_time_integrator_sdirk2, 1e-8, 1e-12,
                                              1.0 / 65536, 65552 };
  c.number_absolute_tolerance = c.lepton_absolute_tolerance = 1e-12;
  CHECK(ghl_m1_time_integrator_evolve_source(
              &p, &nu, &g, &prim, &rates, .1, 2, &in, &out, &ex, &c, &d)
        == ghl_success);
  const double sd_error = fabs(out.N - ref[2]);
  CHECK(sd_error + 2 * uncertainty < be_error);
  CHECK(fabs(ex.dL_rad_cc - (ref[2] - in.N)) <= sd_error + 2 * uncertainty);
  printf(
        "complete moving N: BE_error=%.9g SDIRK_error=%.9g uncertainty=%.9g\n", be_error,
        sd_error, uncertainty);
  in.F[0] = 0; /* known inadmissible-primary closure fallback */
  const ghl_m1_neutrino_state saved = out;
  const ghl_m1_neutrino_exchange saved_ex = ex;
  CHECK(ghl_m1_time_integrator_evolve_source(
              &p, &nu, &g, &prim, &rates, .1, 2, &in, &out, &ex, &c, &d)
        == ghl_error_m1_implicit_admissibility);
  CHECK(d.closure_fallback_observed && memcmp(&out, &saved, sizeof out) == 0);
  CHECK(memcmp(&ex, &saved_ex, sizeof ex) == 0);
  CHECK(ghl_m1_time_integrator_evolve_source_ros2(
              &p, &nu, &g, &prim, &rates, .1, 2, &in, &out, &ex, &d)
        == ghl_error_m1_implicit_admissibility);
  CHECK(d.closure_fallback_observed && memcmp(&out, &saved, sizeof out) == 0);
  CHECK(memcmp(&ex, &saved_ex, sizeof ex) == 0);
  in.F[0] = .25;
  CHECK(ghl_m1_time_integrator_evolve_source_ros2(
              &p, &nu, &g, &prim, &rates, .1, 2, &in, &out, &ex, &d)
        == ghl_success);
  const double ros2_error[3]
        = { fabs(out.E - ref[0]), fabs(out.F[0] - ref[1]), fabs(out.N - ref[2]) };
  CHECK(ros2_error[2] + 2 * uncertainty < be_error);
  ghl_m1_neutrino_state refined = in;
  for(int k = 0; k < 2; ++k) {
    CHECK(ghl_m1_time_integrator_evolve_source_ros2(
                &p, &nu, &g, &prim, &rates, .05, 2, &refined, &refined, &ex, &d)
          == ghl_success);
  }
  CHECK(fabs(refined.E - ref[0]) + 2 * fabs(ref[0] - coarse[0]) < ros2_error[0]);
  CHECK(fabs(refined.F[0] - ref[1]) + 2 * fabs(ref[1] - coarse[1]) < ros2_error[1]);
  CHECK(fabs(refined.N - ref[2]) + 2 * uncertainty < ros2_error[2]);
  printf(
        "ros2 moving E_error=%.9g F_error=%.9g N_error=%.9g\n", ros2_error[0],
        ros2_error[1], ros2_error[2]);
  /* Pure scattering keeps N and E-v.F fixed, even while E and F evolve. */
  in.F[0] = .25;
  rates.kappa_a_E = rates.eta_E = 0;
  rates.kappa_s = rates.kappa_tr = 2;
  rates.kappa_a_N = rates.eta_N = rates.kappa_a_N_cc = rates.eta_N_cc = 0;
  CHECK(ghl_m1_time_integrator_evolve_source(
              &p, &nu, &g, &prim, &rates, .1, 2, &in, &out, &ex, &c, &d)
        == ghl_success);
  CHECK(out.N == in.N && ex.dL_rad_cc == 0 && ex.dYe_matter == 0);
  CHECK(fabs((out.E - prim.vU[0] * out.F[0]) - (in.E - prim.vU[0] * in.F[0]))
        < 128 * p.newton_tolerance * in.E);
  CHECK(out.F[0] != in.F[0]);
  CHECK(ghl_m1_time_integrator_evolve_source_ros2(
              &p, &nu, &g, &prim, &rates, .1, 2, &in, &out, &ex, &d)
        == ghl_success);
  CHECK(out.N == in.N && ex.dL_rad_cc == 0 && ex.dYe_matter == 0);
  CHECK(fabs((out.E - prim.vU[0] * out.F[0]) - (in.E - prim.vU[0] * in.F[0]))
        < 128 * DBL_EPSILON * in.E);
}

static long double ros2_amplification(long double z) {
  const long double c = 1 + 1 / sqrtl(2);
  return (1 + (1 - 2 * c) * z) / ((1 - c * z) * (1 - c * z));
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
        CHECK(ghl_m1_time_integrator_evolve_source_ros2(
                    &p, &nu, &g, &prim, &rates, .3 / n, 2, &out, &out, &ex, &d)
              == ghl_success);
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
  CHECK(ghl_m1_time_integrator_evolve_source_ros2(
              &p, &nu, &g, &prim, &rates, 0, 2, &initial, &out, &ex, &d)
        == ghl_success);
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
  /* Choose a bound between the analytic first and final endpoints. The
   * first accepted half-step must not leak through the failed publication. */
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
  CHECK(ghl_m1_time_integrator_evolve_source_ros2(
              &p, &nu, &g, &prim, &rates, .3, 2, &near, &out, &ex, &d)
        == ghl_success);
  const long double tiny = ((long double)near.N - 1) * (rn * rn - 1);
  CHECK(fabsl(ex.dL_rad_cc - tiny) <= 128 * DBL_EPSILON * fabsl(tiny));
  rates.eta_N = rates.eta_N_cc = rates.kappa_a_N = rates.kappa_a_N_cc = 1e8;
  near.N = 2;
  CHECK(ghl_m1_time_integrator_evolve_source_ros2(
              &p, &nu, &g, &prim, &rates, .3, 2, &near, &out, &ex, &d)
        == ghl_success);
  const long double stiff = ros2_amplification(-g.lapse * rates.kappa_a_N * .15L);
  CHECK(fabsl(out.N - (1 + stiff * stiff)) < 128 * DBL_EPSILON);

  /* At number equilibrium the source is zero, but the ROS2 stage
   * denominator must still be representable before updating the state. */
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

/* Opacities at DBL_MAX overflow the ROS2 Jacobian columns while the small
 * moments keep the stage right-hand sides representable; the checked
 * Jacobian must reject the step without publishing the state or exchange. */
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

static void check_densitized_timestep_overflow(void) {
  /* The lapse-scaled duration fits, but multiplying it by the cell volume
   * overflows once the first implicit stage is attempted. */
  ghl_initialize_metric(1., 0., 0., 0., 4., 0., 0., 4., 0., 4., &g);
  prim = (ghl_primitive_quantities){ .u0 = 1. };
  rates = (ghl_m1_neutrino_rates){ .species = ghl_m1_neutrino_nux,
                                   .n_eq = 1.,
                                   .J_eq = 1.,
                                   .mean_energy = 1.,
                                   .kappa_s = 1.,
                                   .kappa_tr = 1. };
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
}

int main(void) {
  CHECK(ghl_m1_initialize(1e-5, 1e-15, 1, 1e-6, 1e-10, 100, 8e-14, &p) == ghl_success);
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
  exact_rest();
  check_invalid_time_controls();
  check_half_step_underflow();
  adaptive_and_failure();
  complete_rest_and_rollback();
  moving_reference();
  complete_moving();
  ros2_fixed_source();
  ros2_jacobian_overflow_state();
  check_densitized_timestep_overflow();
  return failures ? 1 : 0;
}
