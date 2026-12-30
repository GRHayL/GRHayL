#if defined(__linux__)
#define _GNU_SOURCE
#include "m1_source_checks.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

#include "ghl_m1_time_integrator.h"
#include <dlfcn.h>
#include <stdlib.h>

// Use ELF interposition to force failures after validation. Each failed
// update must leave the input state intact and return zero exchange.

typedef enum {
  fault_none,
  fault_late_closure,
  fault_second_repair,
  fault_changed_endpoint,
  fault_repair_delegate,
  fault_predictor_closure,
  fault_predictor_moments,
  fault_predictor_repair,
  fault_thin_exchange,
  fault_thick_exchange,
  fault_thick_current,
  fault_thick_lepton,
  fault_velocity,
  fault_pair_repair,
  fault_jacobian_velocity,
  fault_pair_exchange_first,
  fault_pair_exchange_second,
  fault_implicit_endpoint_closure,
  fault_time_integrator_closure
} fault_stage;

static fault_stage stage;
static bool route_thick;
static int endpoint_repair_call, endpoint_component, closures_before_repair;
static int time_integrator_closure_call;
static int closure_calls, moments_calls, repair_calls, realizability_calls;
static int jacobian_velocity_call;
static int assemble_calls, current_calls, velocity_calls;

static void fail_case(const char *reason, const fault_stage selected, const bool thick) {
  fprintf(stderr, "source-update fault %d (thick=%d): %s\n", selected, thick, reason);
  exit(EXIT_FAILURE);
}

ghl_error_codes_t ghl_m1_compute_closure_with_primitives(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_rad_state *restrict rad_state,
      ghl_m1_closure *restrict closure) {
  ++closure_calls;
  if(stage == fault_predictor_closure && closure_calls == 1) {
    return ghl_error_m1_invalid_state;
  }
  if(stage == fault_late_closure && closure_calls == (route_thick ? 2 : 3)) {
    return ghl_error_m1_invalid_state;
  }
  if(stage == fault_implicit_endpoint_closure
     && closure_calls == closures_before_repair) {
    return ghl_error_m1_invalid_state;
  }
  typedef ghl_error_codes_t (*real_fn)(
        const ghl_m1_parameters *, const ghl_metric_quantities *,
        const ghl_primitive_quantities *, const ghl_m1_rad_state *, ghl_m1_closure *);
  real_fn real = (real_fn)dlsym(RTLD_NEXT, "ghl_m1_compute_closure_with_primitives");
  if(real == NULL) {
    abort();
  }
  const ghl_error_codes_t error = real(m1_params, metric, prims, rad_state, closure);
  if(error == ghl_success && stage == fault_time_integrator_closure
     && closure_calls == time_integrator_closure_call) {
    closure->solve_status = closure_calls == 1
                                  ? ghl_m1_closure_solve_endpoint_fallback
                                  : ghl_m1_closure_solve_iteration_exhausted;
  }
  return error;
}

ghl_error_codes_t ghl_m1_compute_comoving_moments_with_velocity(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_closure *restrict closure,
      ghl_m1_comoving *restrict comoving,
      double V_con[3],
      double V_cov[3],
      double *restrict W_out) {
  ++moments_calls;
  if(stage == fault_predictor_moments && moments_calls == 1) {
    return ghl_error_m1_invalid_state;
  }
  typedef ghl_error_codes_t (*real_fn)(
        const ghl_m1_parameters *, const ghl_metric_quantities *,
        const ghl_primitive_quantities *, const ghl_m1_rad_state *,
        const ghl_m1_closure *, ghl_m1_comoving *, double[3], double[3], double *);
  real_fn real
        = (real_fn)dlsym(RTLD_NEXT, "ghl_m1_compute_comoving_moments_with_velocity");
  if(real == NULL) {
    abort();
  }
  return real(
        m1_params, metric, prims, rad_state, closure, comoving, V_con, V_cov, W_out);
}

ghl_error_codes_t ghl_m1_repair_neutrino_state(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      ghl_m1_neutrino_state *restrict state,
      ghl_m1_neutrino_diagnostics *restrict diagnostics) {
  ++repair_calls;
  // The first two exchanges belong to the independent updates.
  if(stage == fault_pair_repair && assemble_calls == 2) {
    return ghl_error_m1_invalid_state;
  }
  if((stage == fault_predictor_repair && repair_calls == 1)
     || (stage == fault_second_repair && repair_calls == 2)) {
    return ghl_error_m1_invalid_state;
  }
  typedef ghl_error_codes_t (*real_fn)(
        const ghl_m1_parameters *, const ghl_m1_neutrino_parameters *,
        const ghl_metric_quantities *, ghl_m1_neutrino_state *,
        ghl_m1_neutrino_diagnostics *);
  real_fn real = (real_fn)dlsym(RTLD_NEXT, "ghl_m1_repair_neutrino_state");
  if(real == NULL) {
    abort();
  }
  const ghl_error_codes_t status
        = real(m1_params, nu_params, metric, state, diagnostics);
  if(status == ghl_success && stage == fault_changed_endpoint
     && repair_calls == endpoint_repair_call) {
    // A successful repair can invalidate a previously computed pressure.
    // Change exactly one E/F component so each cache-key comparison matters.
    closures_before_repair = closure_calls;
    if(endpoint_component == 0) {
      state->E += 0.25;
    }
    else {
      state->F[endpoint_component - 1] += 0.125;
    }
  }
  return status;
}

ghl_error_codes_t ghl_m1_realizability_repair(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      ghl_m1_rad_state *restrict rad_state) {
  ++realizability_calls;
  if(stage == fault_repair_delegate) {
    // A failed delegate may have changed its private candidate already.
    rad_state->E = 3.0;
    rad_state->F[0] = 2.0;
    return ghl_error_m1_invalid_state;
  }
  typedef ghl_error_codes_t (*real_fn)(
        const ghl_m1_parameters *, const ghl_metric_quantities *, ghl_m1_rad_state *);
  real_fn real = (real_fn)dlsym(RTLD_NEXT, "ghl_m1_realizability_repair");
  if(real == NULL) {
    abort();
  }
  return real(m1_params, metric, rad_state);
}

/*
 * Selected-call counters keep the forced failures inside the source-update and
 * pair final assembly windows. An untargeted call count trips fail_case so the
 * guards below are proven at the intended stages rather than anywhere the
 * shared helper is invoked.
 */
ghl_error_codes_t ghl_m1_neutrino_assemble_exchange(
      const ghl_m1_neutrino_state *restrict state_in,
      const ghl_m1_neutrino_state *restrict state_out,
      const ghl_m1_neutrino_rates *restrict rates,
      const double dL_rad_cc,
      const double sqrt_detgamma,
      const double baryon_density_conserved,
      ghl_m1_neutrino_exchange *restrict exchange) {
  ++assemble_calls;
  if(stage == fault_thin_exchange || stage == fault_thick_exchange
     || (stage == fault_pair_exchange_first && assemble_calls == 3)
     || (stage == fault_pair_exchange_second && assemble_calls == 4)) {
    // Densitized exchange need not be representable after endpoint validation;
    // this forced failure must roll the update or species packet back.
    return ghl_error_m1_invalid_state;
  }
  typedef ghl_error_codes_t (*real_fn)(
        const ghl_m1_neutrino_state *, const ghl_m1_neutrino_state *,
        const ghl_m1_neutrino_rates *, const double, const double, const double,
        ghl_m1_neutrino_exchange *);
  real_fn real = (real_fn)dlsym(RTLD_NEXT, "ghl_m1_neutrino_assemble_exchange");
  if(real == NULL) {
    abort();
  }
  return real(
        state_in, state_out, rates, dL_rad_cc, sqrt_detgamma, baryon_density_conserved,
        exchange);
}

ghl_error_codes_t ghl_m1_neutrino_derive_current_from_closure(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_m1_neutrino_parameters *restrict nu_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_neutrino_state *restrict state,
      const ghl_m1_closure *restrict closure,
      ghl_m1_neutrino_current *restrict current) {
  ++current_calls;

  /*
   * The thick branch derives the endpoint current once before the number
   * policy and once inside the lepton delta. Both readings are defensive: the
   * stiff predictor and independent per-species stage already passed validated
   * finite endpoints.
   */
  if((stage == fault_thick_current && current_calls == 1)
     || (stage == fault_thick_lepton && current_calls == 2)) {
    return ghl_error_m1_invalid_state;
  }
  typedef ghl_error_codes_t (*real_fn)(
        const ghl_m1_parameters *, const ghl_m1_neutrino_parameters *,
        const ghl_metric_quantities *, const ghl_primitive_quantities *,
        const ghl_m1_neutrino_state *, const ghl_m1_closure *,
        ghl_m1_neutrino_current *);
  real_fn real
        = (real_fn)dlsym(RTLD_NEXT, "ghl_m1_neutrino_derive_current_from_closure");
  if(real == NULL) {
    abort();
  }
  return real(m1_params, nu_params, metric, prims, state, closure, current);
}

static ghl_error_codes_t (*ghl_m1_real_finish_scaled_norm_ratio)(
      const double,
      const double,
      const double,
      const double,
      double *) = NULL;

ghl_error_codes_t ghl_m1_finish_scaled_norm_ratio(
      const double x_scale,
      const double A_scale,
      const double denom,
      const double scaled_norm,
      double *restrict ratio) {
  if(ghl_m1_real_finish_scaled_norm_ratio == NULL) {
    typedef ghl_error_codes_t (*real_fn)(
          const double, const double, const double, const double, double *);
    ghl_m1_real_finish_scaled_norm_ratio
          = (real_fn)dlsym(RTLD_NEXT, "ghl_m1_finish_scaled_norm_ratio");
    if(ghl_m1_real_finish_scaled_norm_ratio == NULL) {
      abort();
    }
  }
  /*
   * ghl_m1_compute_eulerian_velocity is inlined, so the scaled-vector norm is
   * its only interposable error conduit. The stiff predictor reads the same
   * velocity through the moments path, so the first norm failure under this
   * stage can only be the thick/scattering dispatch recheck.
   */
  ++velocity_calls;
  if((stage == fault_velocity && velocity_calls == 1)
     || (stage == fault_jacobian_velocity && velocity_calls == jacobian_velocity_call)) {
    // ghl_m1_compute_eulerian_velocity maps any scaled-norm failure to
    // ghl_error_u0_singular unconditionally.
    return ghl_error_m1_invalid_state;
  }
  return ghl_m1_real_finish_scaled_norm_ratio(
        x_scale, A_scale, denom, scaled_norm, ratio);
}

static void run_case(
      const ghl_m1_parameters *restrict m1_params,
      const fault_stage selected_stage,
      const bool thick) {
  stage = selected_stage;
  route_thick = thick;
  closure_calls = moments_calls = repair_calls = 0;
  assemble_calls = current_calls = velocity_calls = 0;
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_primitive_quantities prims = { 0 };
  if(stage == fault_velocity) {
    // A subluminal velocity keeps the physics valid; the interposed scaled-norm
    // failure below is the only forced condition at this selected call.
    prims.vU[0] = 0.25;
    prims.u0 = 1.0;
  }
  ghl_m1_neutrino_parameters params
        = { .N_floor = 1.0e-12, .J_floor = 1.0e-14, .Gamma_N_floor = 1.0e-12 };
  ghl_m1_neutrino_rates rates = { .species = ghl_m1_neutrino_nux,
                                  .mean_energy = 1.0,
                                  .n_eq = 1.0,
                                  .J_eq = 1.0,
                                  .kappa_a_E = thick ? 1.0 : 0.0,
                                  .kappa_s = thick ? 1.0 : 0.0,
                                  .kappa_tr = thick ? 2.0 : 0.0,
                                  .eta_E = thick ? 1.0 : 0.0 };
  ghl_m1_neutrino_source_options options
        = { .policy = ghl_m1_neutrino_source_branched_compatibility,
            .thick_equilibrium_threshold = 0.5,
            .scattering_threshold = 0.5,
            .thermalized_number_threshold = -1.0,
            .allow_closure_fallback = true,
            .ye_policy = ghl_m1_neutrino_ye_from_charged_current };
  const ghl_m1_neutrino_state input = { .E = 1.0, .N = 1.0 };
  ghl_m1_neutrino_state output = { 0 };
  ghl_m1_neutrino_exchange exchange;
  ghl_m1_neutrino_source_diagnostics diagnostics;
  ghl_m1_neutrino_diagnostics nd = { 0 };
  const ghl_error_codes_t error = ghl_m1_solve_neutrino_source_update(
        &options, m1_params, &params, &metric, &prims, &rates, &input, &input, 2.0, 1.0,
        &output, &exchange, &diagnostics, &nd);
  const ghl_error_codes_t expected_error
        = stage == fault_velocity ? ghl_error_u0_singular : ghl_error_m1_invalid_state;
  if(error != expected_error
     || diagnostics.path != ghl_m1_neutrino_source_path_hard_failure
     || diagnostics.terminal_no_update || nd.source_failures != 1) {
    fail_case("error or diagnostic contract failed", stage, thick);
  }
  if(output.E != input.E || output.N != input.N) {
    fail_case("partial state was published", stage, thick);
  }
  for(int i = 0; i < 3; ++i) {
    if(output.F[i] != input.F[i] || exchange.dF_rad[i] != 0.0
       || exchange.dS_matter[i] != 0.0) {
      fail_case("partial flux or momentum exchange was published", stage, thick);
    }
  }
  if(exchange.dN_rad_total != 0.0 || exchange.dL_rad_cc != 0.0 || exchange.dE_rad != 0.0
     || exchange.dTau_matter != 0.0 || exchange.dYe_matter != 0.0) {
    fail_case("partial exchange was published", stage, thick);
  }
  if((stage == fault_late_closure && closure_calls != (thick ? 2 : 3))
     || (stage == fault_second_repair && repair_calls != 2)
     || (stage == fault_predictor_closure
         && (closure_calls != 1 || moments_calls != 0 || repair_calls != 0))
     || (stage == fault_predictor_moments
         && (closure_calls != 1 || moments_calls != 1 || repair_calls != 0))
     || (stage == fault_predictor_repair
         && (closure_calls != 1 || moments_calls != 1 || repair_calls != 1))
     || (stage == fault_thin_exchange && assemble_calls != 1)
     || ((stage == fault_thick_current || stage == fault_thick_lepton)
         && current_calls != (stage == fault_thick_current ? 1 : 2))
     || (stage == fault_thick_exchange && (assemble_calls != 1 || current_calls != 2))
     || (stage == fault_velocity
         && (velocity_calls != 1 || closure_calls != 0 || moments_calls != 0
             || repair_calls != 0))) {
    fail_case("injection did not reach its intended stage", stage, thick);
  }
}

static void
test_source_update_fault_injections(const ghl_m1_parameters *restrict m1_params) {
  run_case(m1_params, fault_late_closure, false);
  run_case(m1_params, fault_late_closure, true);
  run_case(m1_params, fault_second_repair, false);
  run_case(m1_params, fault_second_repair, true);
  run_case(m1_params, fault_predictor_closure, true);
  run_case(m1_params, fault_predictor_moments, true);
  run_case(m1_params, fault_predictor_repair, true);
  run_case(m1_params, fault_thin_exchange, false);
  run_case(m1_params, fault_thick_current, true);
  run_case(m1_params, fault_thick_lepton, true);
  run_case(m1_params, fault_thick_exchange, true);
  run_case(m1_params, fault_velocity, true);
  stage = fault_none;
}

/*
 * The four counts below are the two independent per-species exchanges plus the
 * two final pair exchanges. The injection fires only on the final pair reads,
 * after both independent updates and the pair schedule all completed, so the
 * forced failure can only exercise the pair final rollback.
 */
static void run_pair_case(
      const ghl_m1_parameters *restrict m1_params,
      const fault_stage selected_stage,
      const int expected_error_calls) {
  stage = selected_stage;
  assemble_calls = 0;
  ghl_metric_quantities metric;
  ghl_initialize_metric(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 1.0, &metric);
  ghl_primitive_quantities prims = { 0 };
  ghl_m1_neutrino_parameters nu_params[2]
        = { { .N_floor = 1.0e-12, .J_floor = 1.0e-14, .Gamma_N_floor = 1.0e-12 },
            { .N_floor = 1.0e-12, .J_floor = 1.0e-14, .Gamma_N_floor = 1.0e-12 } };
  ghl_m1_neutrino_rates rates[2];
  make_rates(ghl_m1_neutrino_nue, 0.0, 0.0, 0.0, 1.0, 2.0, 0.0, 0.0, &rates[0]);
  make_rates(ghl_m1_neutrino_anue, 0.0, 0.0, 0.0, 1.0, 2.0, 0.0, 0.0, &rates[1]);
  for(int process = 0; process < 3; ++process) {
    rates[0].eta_N_pair[process] = 0.1;
    rates[1].eta_N_pair[process] = 0.1;
    rates[0].eta_E_pair[process] = 0.2;
    rates[1].eta_E_pair[process] = 0.2;
  }
  const ghl_m1_neutrino_state state_transport[2]
        = { { .N = 0.5, .E = 1.0 }, { .N = 1.5, .E = 3.0 } };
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
        m1_params, nu_params, &metric, &prims, rates, state_input, state_transport, 0.25,
        3.0, state_out, exchange, diagnostics, neutrino_diagnostics);
  if(error != ghl_error_m1_invalid_state) {
    fail_case("pair stage failure did not propagate", stage, false);
  }
  for(int species = 0; species < 2; ++species) {
    if(diagnostics[species].path != ghl_m1_neutrino_source_path_hard_failure
       || diagnostics[species].terminal_no_update
       || neutrino_diagnostics[species].source_failures != 1) {
      fail_case("pair rollback diagnostics contract failed", stage, false);
    }
    if(state_out[species].N != state_transport[species].N
       || state_out[species].E != state_transport[species].E) {
      fail_case("pair failure lifted a partial state", stage, false);
    }
    for(int direction = 0; direction < 3; ++direction) {
      if(state_out[species].F[direction] != state_transport[species].F[direction]
         || exchange[species].dF_rad[direction] != 0.0
         || exchange[species].dS_matter[direction] != 0.0) {
        fail_case(
              "pair failure published a partial flux or momentum exchange", stage,
              false);
      }
    }
    if(exchange[species].dN_rad_total != 0.0 || exchange[species].dL_rad_cc != 0.0
       || exchange[species].dE_rad != 0.0 || exchange[species].dTau_matter != 0.0
       || exchange[species].dYe_matter != 0.0) {
      fail_case("pair failure published a partial exchange", stage, false);
    }
  }
  if(assemble_calls != expected_error_calls) {
    fail_case("unexpected number of exchanges before pair rollback", stage, false);
  }
  stage = fault_none;
}

static void test_jacobian_velocity_failure(const ghl_m1_parameters *params) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  const ghl_primitive_quantities prims = { .vU = { 0.6 }, .u0 = 1.25 };
  ghl_m1_neutrino_rates rates;
  make_rates(ghl_m1_neutrino_nux, 0., 1., 0., 1., 1., 0., 0., &rates);
  const ghl_m1_neutrino_implicit_context context = {
    .m1_params = params, .metric = &metric, .prims_frozen = &prims, .rates = &rates
  };
  const double U[4] = { 1., 0.25, 0., 0. };
  double matrix[4][4];
  // The final norm in the analytic assembly recovers the fluid velocity
  // after differentiating the pressure. Locate it with a successful solve.
  velocity_calls = 0;
  M1_TEST_REQUIRE(
        ghl_m1_neutrino_compute_implicit_jacobian_analytic_with_closure(
              &context, 0.1, U, NULL, matrix)
              && velocity_calls > 0,
        "moving analytic Jacobian control", 4911);
  jacobian_velocity_call = velocity_calls;
  velocity_calls = 0;
  const double sentinel[4][4] = { { -1. } };
  memcpy(matrix, sentinel, sizeof matrix);
  stage = fault_jacobian_velocity;
  M1_TEST_REQUIRE(
        !ghl_m1_neutrino_compute_implicit_jacobian_analytic_with_closure(
              &context, 0.1, U, NULL, matrix)
              && velocity_calls == jacobian_velocity_call
              && !memcmp(matrix, sentinel, sizeof matrix),
        "failed velocity recovery published an analytic Jacobian", 4911);
  stage = fault_none;
}

static void test_repaired_endpoint_closure(const ghl_m1_parameters *params) {
  ghl_metric_quantities metric;
  ghl_initialize_metric(1., 0., 0., 0., 1., 0., 0., 1., 0., 1., &metric);
  const ghl_primitive_quantities prims = { .u0 = 1. };
  const ghl_m1_neutrino_parameters nu = { .Gamma_N_floor = 1.e-12 };
  const ghl_m1_neutrino_rates rates
        = { .species = ghl_m1_neutrino_nux, .n_eq = 1., .J_eq = 1., .mean_energy = 1. };
  const ghl_m1_neutrino_state input = { .E = 1., .N = 1., .F = { 0.1, 0., 0. } };
  // Fail the number repair after the energy and flux repair succeeded.
  {
    ghl_m1_neutrino_state out;
    ghl_m1_neutrino_exchange exchange;
    int admitted = 0;
    stage = fault_second_repair;
    repair_calls = 0;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_try_neutrino_explicit_thin_update(
                params, &nu, &metric, &prims, &rates, 0.1, 1., &input, &admitted, &out,
                &exchange),
          ghl_error_m1_invalid_state, "thin endpoint number repair", 4910);
    M1_TEST_REQUIRE(
          admitted && repair_calls == 2 && !memcmp(&input, &out, sizeof input),
          "failed number repair published a thin endpoint", 4910);
    require_zero_exchange(&exchange, "failed thin number repair", 4910);
    stage = fault_none;
  }
  for(int implicit = 0; implicit <= 1; ++implicit) {
    for(endpoint_component = 0; endpoint_component < 4; ++endpoint_component) {
      repair_calls = closure_calls = 0;
      closures_before_repair = -1;
      endpoint_repair_call = implicit ? 1 : 2;
      stage = fault_changed_endpoint;
      ghl_m1_neutrino_state out;
      ghl_m1_neutrino_exchange ex;
      if(implicit) {
        ghl_m1_neutrino_diagnostics diagnostics = { 0 };
        ghl_m1_implicit_solve_diagnostics solve;
        ghl_abort_if_error(
              ghl_m1_solve_neutrino_implicit_homogeneous_update_with_number_policy(
                    params, &nu, &metric, &prims, &rates, 0.1, 1., -1., &input, &out,
                    &ex, &solve, &diagnostics));
      }
      else {
        int admitted = 0;
        ghl_abort_if_error(ghl_m1_try_neutrino_explicit_thin_update(
              params, &nu, &metric, &prims, &rates, 0.1, 1., &input, &admitted, &out,
              &ex));
        if(!admitted) {
          fail_case("thin test missed the explicit path", stage, false);
        }
      }
      if(closures_before_repair < 0 || closure_calls <= closures_before_repair
         || out.E != input.E + (endpoint_component == 0 ? 0.25 : 0.)
         || ex.dE_rad != out.E - input.E || out.N != input.N) {
        fail_case(
              "changed endpoint reused its pre-repair closure or exchange", stage,
              implicit);
      }
      for(int k = 0; k < 3; ++k) {
        if(out.F[k] != input.F[k] + (endpoint_component == k + 1 ? 0.125 : 0.)
           || ex.dF_rad[k] != out.F[k] - input.F[k]) {
          fail_case("endpoint momentum exchange missed the repair", stage, implicit);
        }
      }
      if(implicit && endpoint_component == 0) {
        // The control recorded the last pressure evaluation before repair.
        // Fail that same call after the ordinary Newton solve converges.
        stage = fault_implicit_endpoint_closure;
        closure_calls = repair_calls = 0;
        ghl_m1_neutrino_diagnostics diagnostics = { 0 };
        ghl_m1_implicit_solve_diagnostics solve;
        M1_TEST_REQUIRE_ERROR(
              ghl_m1_solve_neutrino_implicit_homogeneous_update(
                    params, &nu, &metric, &prims, &rates, .1, 1., &input, &out, &ex,
                    &solve, &diagnostics),
              ghl_error_m1_invalid_state, "implicit endpoint closure failure", 4909);
        M1_TEST_REQUIRE(
              closure_calls == closures_before_repair && repair_calls == 0
                    && diagnostics.source_failures == 1
                    && !memcmp(&input, &out, sizeof out),
              "implicit closure failure changed the endpoint or reached repair", 4909);
        require_zero_exchange(&ex, "implicit endpoint closure exchange", 4909);
      }
      stage = fault_none;
    }
  }
}

static void
test_pair_final_exchange_failures(const ghl_m1_parameters *restrict m1_params) {
  run_pair_case(m1_params, fault_pair_repair, 2);
  run_pair_case(m1_params, fault_pair_exchange_first, 3);
  run_pair_case(m1_params, fault_pair_exchange_second, 4);
}

static void test_time_integrator_closure_failure(const ghl_m1_parameters *params) {
  ghl_metric_quantities metric;
  ghl_initialize_metric(1., 0., 0., 0., 1., 0., 0., 1., 0., 1., &metric);
  const ghl_primitive_quantities prims = { .u0 = 1. };
  const ghl_m1_neutrino_parameters nu = { 0 };
  const ghl_m1_neutrino_rates rates
        = { .species = ghl_m1_neutrino_nux, .n_eq = 1., .J_eq = 1., .mean_energy = 1. };
  const ghl_m1_neutrino_state input = { .E = 1., .N = 1., .F = { 0.1, 0., 0. } };
  const ghl_m1_neutrino_state saved = { .E = -1., .N = -2. };
  const ghl_m1_source_integrator_controls controls
        = { .time = { ghl_m1_time_integrator_backward_euler, .5, 0., .25, 4 } };
  stage = fault_time_integrator_closure;
  // The checked closure is requested for the initial current and again for
  // the first energy stage. Both failures must leave outputs untouched.
  for(time_integrator_closure_call = 1; time_integrator_closure_call <= 2;
      ++time_integrator_closure_call) {
    closure_calls = 0;
    ghl_m1_neutrino_state out = saved;
    ghl_m1_neutrino_exchange exchange = { .dE_rad = -3. };
    ghl_m1_time_integrator_diagnostics diagnostics;
    M1_TEST_REQUIRE_ERROR(
          ghl_m1_time_integrator_evolve_source(
                params, &nu, &metric, &prims, &rates, .1, 1., &input, &out, &exchange,
                &controls, &diagnostics),
          ghl_error_m1_implicit_admissibility, "local integrator closure fallback",
          4910);
    M1_TEST_REQUIRE(
          diagnostics.closure_fallback_observed
                && diagnostics.rejected_steps
                         == (unsigned)(time_integrator_closure_call - 1)
                && !memcmp(&out, &saved, sizeof out) && exchange.dE_rad == -3.,
          "local integrator published output or miscounted the rejected stage", 4910);
  }
  stage = fault_none;
}

static void
test_neutrino_repair_delegate_failure(const ghl_m1_parameters *restrict m1_params) {
  ghl_metric_quantities metric;
  ghl_initialize_metric(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 1.0, &metric);
  const ghl_m1_neutrino_parameters nu_params = { .N_floor = 2.0 };
  ghl_m1_neutrino_state state = { .N = 1.0, .E = 1.0 };
  ghl_m1_neutrino_diagnostics diagnostics = { .N_floor_repairs = 7, .repair_dN = 3.0 };
  unsigned char state_before[sizeof(state)], diagnostics_before[sizeof(diagnostics)];
  memcpy(state_before, &state, sizeof(state));
  memcpy(diagnostics_before, &diagnostics, sizeof(diagnostics));

  stage = fault_repair_delegate;
  realizability_calls = 0;
  const ghl_error_codes_t error = ghl_m1_repair_neutrino_state(
        m1_params, &nu_params, &metric, &state, &diagnostics);
  if(error != ghl_error_m1_invalid_state || realizability_calls != 1) {
    fail_case("repair delegate failure was not propagated", stage, false);
  }
  if(memcmp(&state, state_before, sizeof(state)) != 0
     || memcmp(&diagnostics, diagnostics_before, sizeof(diagnostics)) != 0) {
    fail_case("failed repair published state or diagnostics", stage, false);
  }
  stage = fault_none;
}

static bool reject_pair_stage_current;

ghl_error_codes_t ghl_m1_neutrino_derive_current_with_velocity(
      const ghl_m1_parameters *m1_params,
      const ghl_m1_neutrino_parameters *nu,
      const ghl_metric_quantities *metric,
      const ghl_primitive_quantities *prims,
      const ghl_m1_neutrino_state *state,
      const ghl_m1_closure *closure_in,
      ghl_m1_neutrino_current *current,
      ghl_m1_closure *closure_out,
      double V[3],
      double VD[3],
      double *W) {
  if(reject_pair_stage_current && closure_out != NULL) {
    return ghl_error_m1_invalid_state;
  }
  typedef ghl_error_codes_t (*derive_fn)(
        const ghl_m1_parameters *, const ghl_m1_neutrino_parameters *,
        const ghl_metric_quantities *, const ghl_primitive_quantities *,
        const ghl_m1_neutrino_state *, const ghl_m1_closure *, ghl_m1_neutrino_current *,
        ghl_m1_closure *, double[3], double[3], double *);
  derive_fn derive
        = (derive_fn)dlsym(RTLD_NEXT, "ghl_m1_neutrino_derive_current_with_velocity");
  if(derive == NULL) {
    abort();
  }
  return derive(
        m1_params, nu, metric, prims, state, closure_in, current, closure_out, V, VD, W);
}

static void test_pair_stage_current_failure(const ghl_m1_parameters *m1_params) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  const ghl_primitive_quantities fluid = { .u0 = 1.25, .vU = { 0.6 } };
  const ghl_m1_neutrino_parameters nu[2] = { { 0 }, { 0 } };
  const ghl_m1_neutrino_state input[2] = { { .E = 1.75, .F = { 1.25 }, .N = 1.0 },
                                           { .E = 1.75, .F = { 1.25 }, .N = 0.8 } };
  const double lte[2] = { 1.0, 1.0 };
  const double eta_N[3] = { 0.1, 0.0, 0.0 }, eta_E[2][3] = { { 0 } };
  ghl_m1_neutrino_rates rates[2];
  make_pair_oracle_rates(rates, lte, lte, eta_N, eta_E);
  ghl_m1_neutrino_state out[2];
  ghl_m1_neutrino_exchange exchange[2];
  ghl_m1_neutrino_source_diagnostics diagnostics[2];
  ghl_m1_neutrino_diagnostics nd[2] = { { 0 }, { 0 } };
  // Only the moving pair stage requests the closure alongside the current.
  // A failure there must roll back both independent source updates.
  reject_pair_stage_current = true;
  const ghl_error_codes_t error = ghl_m1_solve_neutrino_pair_source_update(
        m1_params, nu, &metric, &fluid, rates, input, input, 0.1, 1.0, out, exchange,
        diagnostics, nd);
  reject_pair_stage_current = false;
  M1_TEST_REQUIRE_ERROR(
        error, ghl_error_m1_invalid_state, "pair stage current failure", 4851);
  for(int s = 0; s < 2; ++s) {
    M1_TEST_REQUIRE(
          diagnostics[s].path == ghl_m1_neutrino_source_path_hard_failure
                && memcmp(&out[s], &input[s], sizeof out[s]) == 0,
          "pair current failure changed a radiation state", 4851);
    require_zero_exchange(&exchange[s], "pair current failure exchange", 4851);
  }
}

void check_source_faults(const ghl_m1_parameters *m1_params) {
  test_pair_final_exchange_failures(m1_params);
  test_pair_stage_current_failure(m1_params);
  test_source_update_fault_injections(m1_params);
  test_time_integrator_closure_failure(m1_params);
  test_neutrino_repair_delegate_failure(m1_params);
  test_jacobian_velocity_failure(m1_params);
  test_repaired_endpoint_closure(m1_params);
}
#endif
