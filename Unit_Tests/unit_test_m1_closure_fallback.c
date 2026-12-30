#define _POSIX_C_SOURCE 200809L
#include "../GRHayL/Radiation/ghl_m1_closure_private.h"
#include "../GRHayL/Radiation/ghl_m1_minerbo_root.h"
#include "../GRHayL/Radiation/ghl_m1_utils.h"
#include "ghl_m1.h"
#include "m1_helpers/m1_pressure_helpers.h"
#include "m1_test_utils.h"

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/*
 * Check the Eulerian Minerbo fallback in
 * GRHayL/Radiation/ghl_m1_closure.c.
 *
 * Two cases give four_point_compatibility == false: an exact-zero
 * Eulerian flux whose covariant thin dyad vanishes identically, and a
 * finite-flux candidate rejected by the physical PSD check. Check
 * three properties:
 *
 *   1. Every returned pressure tensor is exactly symmetric, on the fallback
 *      path as well as the primary path. The fallback builds its tensor from a
 *      direction dyad and the inverse metric; without explicit symmetrization
 *      those terms differ in their last bit under an index swap, and the shared
 *      tensor validator then rejects the tensor whenever an off-diagonal
 *      component is small compared with E.
 *   2. The fallback succeeds. A directional sweep through
 *      the PSD regime returns ghl_success for every state.
 *   3. Aligned flux retains the primary construction in the sampled states.
 *      Transverse flux gives realizable moments, using the flagged fallback
 *      when pressure or covariance positivity rejects the primary candidate.
 *      The fallback has no universal fluid-speed cutoff.
 */

static int failures = 0;

static void fail(const char *const what) {
  fprintf(stderr, "unit_test_m1_closure_fallback: %s\n", what);
  failures++;
}

static void setup_parameters(ghl_m1_parameters *restrict params) {
  if(ghl_m1_initialize(1.0e-8, 1.0e-12, 1.0e-12, 1.0e-6, 1.0e-8, 20, 1.0e-5, params)
     != ghl_success) {
    fail("initializer rejected the campaign control values");
    exit(1);
  }
  // The fallback and Brent tests exercise the original interpolation.
  params->comoving_minerbo = false;
}

typedef struct {
  int calls;
  int fail_call;
  ghl_error_codes_t failure;
  enum {
    root_script_default,
    root_script_same_sign,
    root_script_short_interpolation,
    root_script_right_guard_false,
    root_script_subtol_interpolation
  } mode;
  double xi[16];
  double same_sign_normalized_residual[2];
} scripted_root_context;

static ghl_error_codes_t scripted_root_evaluate(
      void *const opaque,
      const double xi,
      ghl_m1_closure_evaluation *const evaluation) {
  scripted_root_context *const context = opaque;
  const int call = context->calls++;
  context->xi[call] = xi;
  if(call == context->fail_call) {
    return context->failure;
  }
  memset(evaluation, 0, sizeof(*evaluation));
  evaluation->chi = 10.0 + call;
  evaluation->physical_xi = 20.0 + call;
  evaluation->P[0][0] = 30.0 + call;
  evaluation->normalized_residual = 0.5;
  evaluation->residual = call == 0 ? -1.0 : 1.0;
  if(context->mode == root_script_same_sign) {
    evaluation->residual = 2.0 - call;
    evaluation->normalized_residual = context->same_sign_normalized_residual[call];
  }
  else if(context->mode == root_script_short_interpolation) {
    if(call == 0) {
      evaluation->residual = -1.0;
      evaluation->normalized_residual = 1.0;
    }
    else if(call == 1) {
      evaluation->residual = 1.0e-7;
      evaluation->normalized_residual = 1.0e-7;
    }
    else if(call == 2) {
      evaluation->residual = 0.5e-7;
      evaluation->normalized_residual = 0.5e-7;
    }
    else if(call == 3) {
      evaluation->residual = 0.25e-7;
      evaluation->normalized_residual = 0.25e-7;
    }
    else {
      evaluation->residual = -0.5;
      evaluation->normalized_residual = 0.5;
    }
  }
  else if(context->mode == root_script_right_guard_false) {
    if(call == 0) {
      evaluation->residual = -1.0;
      evaluation->normalized_residual = 1.0;
    }
    else if(call == 1) {
      evaluation->residual = 0.1;
      evaluation->normalized_residual = 0.1;
    }
    else if(call == 2) {
      evaluation->residual = 0.5;
      evaluation->normalized_residual = 0.5;
    }
    else {
      evaluation->residual = -0.2;
      evaluation->normalized_residual = 0.2;
    }
  }
  else if(context->mode == root_script_subtol_interpolation) {
    if(call == 0) {
      evaluation->residual = -1.0;
      evaluation->normalized_residual = 1.0;
    }
    else {
      // A tiny positive residual at xi=1 makes the accepted secant step
      // smaller than the interval tolerance, so the bracket advance must
      // take its copysign floor instead of the raw step.
      evaluation->residual = 2.0e-6;
      evaluation->normalized_residual = 2.0e-6;
    }
  }
  return ghl_success;
}

static int root_result_is_sentinel(const ghl_m1_closure_root_result *const root) {
  return root->xi == -7.0 && root->iterations == -8
         && root->status == ghl_m1_closure_solve_iteration_exhausted
         && root->evaluation.P[0][0] == -9.0 && root->evaluation.chi == -10.0
         && root->evaluation.normalized_residual == -11.0;
}

static ghl_m1_closure_root_result root_result_sentinel(void) {
  ghl_m1_closure_root_result root = { 0 };
  root.xi = -7.0;
  root.iterations = -8;
  root.status = ghl_m1_closure_solve_iteration_exhausted;
  root.evaluation.P[0][0] = -9.0;
  root.evaluation.chi = -10.0;
  root.evaluation.normalized_residual = -11.0;
  return root;
}

static void check_private_root_driver(void) {
  ghl_m1_parameters params;
  setup_parameters(&params);
  const int fail_calls[] = { 0, 1, 2 };
  const int expected_calls[] = { 1, 2, 3 };
  for(size_t i = 0; i < sizeof(fail_calls) / sizeof(fail_calls[0]); ++i) {
    scripted_root_context context
          = { .fail_call = fail_calls[i], .failure = ghl_error_m1_invalid_state };
    ghl_m1_closure_root_result root = root_result_sentinel();
    const ghl_error_codes_t error = ghl_m1_closure_private_solve_root(
          &params, scripted_root_evaluate, &context, &root);
    if(error != ghl_error_m1_invalid_state || context.calls != expected_calls[i]
       || !root_result_is_sentinel(&root)) {
      fail("private root driver did not propagate an endpoint/interior error "
           "atomically");
    }
  }

  scripted_root_context same_sign = { .fail_call = -1,
                                      .mode = root_script_same_sign,
                                      .same_sign_normalized_residual = { 0.2, 0.1 } };
  ghl_m1_closure_root_result root = { 0 };
  if(ghl_m1_closure_private_solve_root(
           &params, scripted_root_evaluate, &same_sign, &root)
           != ghl_success
     || same_sign.calls != 2 || root.status != ghl_m1_closure_solve_endpoint_fallback
     || root.xi != 1.0 || root.evaluation.P[0][0] != 31.0 || root.evaluation.chi != 11.0
     || root.evaluation.normalized_residual != 0.1) {
    fail("same-sign root endpoints did not select the lower-residual endpoint payload");
    return;
  }
  if(ghl_m1_closure_private_check_residual_gate(root.evaluation.normalized_residual, 0.1)
           != ghl_success
     || ghl_m1_closure_private_check_residual_gate(
              root.evaluation.normalized_residual, 0.05)
              != ghl_error_m1_closure_residual_too_large) {
    fail("selected endpoint did not retain the existing residual publication gate");
  }

  scripted_root_context same_sign_first
        = { .fail_call = -1,
            .mode = root_script_same_sign,
            .same_sign_normalized_residual = { 0.1, 0.2 } };
  root = root_result_sentinel();
  if(ghl_m1_closure_private_solve_root(
           &params, scripted_root_evaluate, &same_sign_first, &root)
           != ghl_success
     || same_sign_first.calls != 2
     || root.status != ghl_m1_closure_solve_endpoint_fallback || root.xi != 0.0
     || root.iterations != 0 || root.evaluation.P[0][0] != 30.0
     || root.evaluation.chi != 10.0 || root.evaluation.residual != 2.0
     || root.evaluation.normalized_residual != 0.1) {
    fail("same-sign root endpoints did not select the first endpoint payload");
    return;
  }

  params.closure_root_tolerance = 1.0e-5;
  params.closure_root_max_iterations = 3;
  scripted_root_context short_step
        = { .fail_call = -1, .mode = root_script_short_interpolation };
  if(ghl_m1_closure_private_solve_root(
           &params, scripted_root_evaluate, &short_step, &root)
           != ghl_success
     || short_step.calls != 5 || root.status != ghl_m1_closure_solve_iteration_exhausted
     || root.iterations != 3 || root.xi != short_step.xi[4]) {
    fail("short interpolation case did not finish the scripted root schedule");
    return;
  }
  const double first_tolerance = 2.0 * DBL_EPSILON + 0.5 * params.closure_root_tolerance;
  const double raw_secant_step = 1.0e-7 / (1.0 + 1.0e-7);
  if(!(raw_secant_step < 0.5 * params.closure_root_tolerance)
     || fabs((1.0 - short_step.xi[2]) - first_tolerance) > 8.0 * DBL_EPSILON
     || fabs((short_step.xi[2] - short_step.xi[3]) - first_tolerance) > 8.0 * DBL_EPSILON
     || fabs(short_step.xi[4] - 0.5 * short_step.xi[3]) > DBL_EPSILON) {
    fail("sub-tolerance interpolation did not fall back to bracket bisection");
  }

  params.closure_root_max_iterations = 2;
  scripted_root_context right_guard
        = { .fail_call = -1, .mode = root_script_right_guard_false };
  if(ghl_m1_closure_private_solve_root(
           &params, scripted_root_evaluate, &right_guard, &root)
           != ghl_success
     || right_guard.calls != 4
     || fabs(right_guard.xi[3] - 0.5 * right_guard.xi[2]) > DBL_EPSILON) {
    fail("Brent interpolation did not bisect when the residual ordering rejected it");
  }

  /*
   * A secant step within the interval tolerance must advance the bracket by
   * the copysign floor instead of the raw step. Run enough iterations that
   * the schedule contains a below-tolerance accepted step and record every
   * bracket point; the copysign arm advances by exactly tol.
   */
  params.closure_root_tolerance = 1.0e-5;
  params.closure_root_max_iterations = 6;
  scripted_root_context subtol
        = { .fail_call = -1, .mode = root_script_subtol_interpolation };
  if(ghl_m1_closure_private_solve_root(&params, scripted_root_evaluate, &subtol, &root)
           != ghl_success
     || subtol.calls < 3) {
    fail("sub-tolerance secant case did not run its bracket advance");
    return;
  }
  const double subtol_tol = 2.0 * DBL_EPSILON + 0.5 * params.closure_root_tolerance;
  bool saw_tol_advance = false;
  for(int i = 2; i < subtol.calls; ++i) {
    const double advance = subtol.xi[i] - subtol.xi[i - 1];
    if(fabs(fabs(advance) - subtol_tol) <= 32.0 * DBL_EPSILON) {
      saw_tol_advance = true;
    }
  }
  if(!saw_tol_advance) {
    fail("bracket advance did not take the copysign floor arm");
  }
}

static void check_private_comoving_invariant(void) {
  double H2_clipped = -4.0, residual = -5.0, normalized_residual = -6.0;
  double physical_xi = -7.0;
  if(ghl_m1_closure_private_evaluate_invariant(
           2.0, 1.0, 4.0, 0.5, &H2_clipped, &residual, &normalized_residual,
           &physical_xi)
           != ghl_success
     || H2_clipped != 1.0 || residual != 0.0 || normalized_residual != 0.0
     || physical_xi != 0.5) {
    fail("private invariant evaluation changed the normalized comoving quantities");
  }

  if(ghl_m1_closure_private_evaluate_invariant(
           NAN, 0.0, 1.0, 0.0, &H2_clipped, &residual, &normalized_residual,
           &physical_xi)
     != ghl_error_m1_invalid_state) {
    fail("private invariant accepted a nonfinite comoving energy");
  }
  if(ghl_m1_closure_private_evaluate_invariant(
           0.0, 0.0, 1.0, 0.0, &H2_clipped, &residual, &normalized_residual,
           &physical_xi)
     != ghl_error_m1_invalid_state) {
    fail("private invariant accepted zero comoving energy");
  }

  const double tolerance = 1024.0 * DBL_EPSILON;
  if(ghl_m1_closure_private_evaluate_invariant(
           1.0, -tolerance, 1.0, 0.0, &H2_clipped, &residual, &normalized_residual,
           &physical_xi)
           != ghl_success
     || H2_clipped != 0.0 || physical_xi != 0.0) {
    fail("the exact tolerated negative comoving contraction was not clipped to zero");
  }
  if(ghl_m1_closure_private_evaluate_invariant(
           1.0, nextafter(-tolerance, -INFINITY), 1.0, 0.0, &H2_clipped, &residual,
           &normalized_residual, &physical_xi)
     != ghl_error_m1_invalid_state) {
    fail("private invariant accepted a contraction below its tolerance");
  }
  if(ghl_m1_closure_private_evaluate_invariant(
           1.0, NAN, 1.0, 0.0, &H2_clipped, &residual, &normalized_residual,
           &physical_xi)
     != ghl_error_m1_invalid_state) {
    fail("private invariant accepted a nonfinite comoving contraction");
  }

  if(ghl_m1_closure_private_evaluate_invariant(
           1.0, 0.0, 0.0, 0.0, &H2_clipped, &residual, &normalized_residual,
           &physical_xi)
           != ghl_error_m1_invalid_state
     || ghl_m1_closure_private_evaluate_invariant(
              1.0, 0.0, INFINITY, 0.0, &H2_clipped, &residual, &normalized_residual,
              &physical_xi)
              != ghl_error_m1_invalid_state) {
    fail("underflowed or overflowed residual scale was accepted");
  }
  const double smallest_positive = nextafter(0.0, 1.0);
  H2_clipped = 11.0;
  residual = 12.0;
  normalized_residual = 13.0;
  physical_xi = 14.0;
  if(ghl_m1_closure_private_evaluate_invariant(
           smallest_positive, 1.0, 1.0, 0.0, &H2_clipped, &residual,
           &normalized_residual, &physical_xi)
           != ghl_error_m1_invalid_state
     || H2_clipped != 11.0 || residual != 12.0 || normalized_residual != 13.0
     || physical_xi != 14.0) {
    fail("tiny-J division did not reject atomically after finite normalization");
  }

  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  const double Pdd[4][4] = { { 0.0 }, { 0.0, 2.0, 0.0, 0.0 }, { 0.0 }, { 0.0 } };
  ghl_m1_closure_evaluation evaluation = { 0 };
  if(m1_test_closure_finish_evaluation(
           &metric, Pdd, 2.0, 1.0, 2.0, 1.0, 4.0, 0.5, 0.5, &evaluation)
           != ghl_success
     || evaluation.P[0][0] != 2.0 || evaluation.P[1][1] != 0.0
     || evaluation.P[2][2] != 0.0 || evaluation.chi != 0.5 || evaluation.residual != 0.0
     || evaluation.normalized_residual != 0.0 || evaluation.physical_xi != 0.5) {
    fail("production evaluation finalizer did not preserve its invariant payload");
  }
  evaluation = (ghl_m1_closure_evaluation){
    .P = { { 17.0, 18.0, 19.0 }, { 20.0, 21.0, 22.0 }, { 23.0, 24.0, 25.0 } },
    .chi = 26.0,
    .residual = 27.0,
    .normalized_residual = 28.0,
    .physical_xi = 29.0
  };
  if(m1_test_closure_finish_evaluation(
           &metric, Pdd, 2.0, 1.0, 2.0, 1.0, 0.0, 0.5, 0.5, &evaluation)
           != ghl_error_m1_invalid_state
     || evaluation.P[0][0] != 17.0 || evaluation.P[1][1] != 21.0
     || evaluation.chi != 26.0 || evaluation.residual != 27.0
     || evaluation.normalized_residual != 28.0 || evaluation.physical_xi != 29.0) {
    fail("failed production evaluation finalizer changed its output payload");
  }
}

static void check_fallback_covariance_rejection(void) {
  ghl_m1_parameters params;
  if(ghl_m1_initialize(1e-12, 1e-12, 1e-8, 1e-6, 1e-12, 20, 1e-10, &params)
     != ghl_success) {
    fail("fallback covariance parameters rejected");
  }
  params.comoving_minerbo = false;
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  const ghl_primitive_quantities prims = { .u0 = 1.0 };
  const ghl_m1_rad_state rad = { .E = 1.0, .F = { 0.8, 0.0, 0.0 } };
  // Positive pressure alone is insufficient: C_xx = 1/3 - 0.8^2 < 0.
  // Check that the closure rejects this pressure tensor.
  ghl_m1_closure candidate = {
    .P = { { 1.0 / 3.0, 0.0, 0.0 }, { 0.0, 1.0 / 3.0, 0.0 }, { 0.0, 0.0, 1.0 / 3.0 } }
  };
  const ghl_m1_closure candidate_before = candidate;
  const ghl_m1_closure sentinel = { .chi = -7.0, .root_iterations = -11 };
  ghl_m1_closure closure = sentinel;
  if(ghl_m1_closure_private_publish_fallback(
           &params, &metric, &prims, &rad, &candidate, &closure)
     != ghl_error_m1_invalid_state) {
    fail("fallback published a candidate with negative covariance");
  }
  if(memcmp(&closure, &sentinel, sizeof(closure)) != 0
     || memcmp(&candidate, &candidate_before, sizeof(candidate)) != 0) {
    fail("rejected fallback covariance changed a candidate or output");
  }
}

static void check_private_fallback_invariants(void) {
  ghl_m1_closure candidate
        = { .P = { { 1.0, 2.0, 3.0 }, { 4.0, 5.0, 6.0 }, { 7.0, 8.0, 9.0 } },
            .chi = 0.25,
            .xi = 0.75,
            .root_residual = 0.125,
            .root_iterations = 4,
            .solve_status = ghl_m1_closure_solve_endpoint_fallback,
            .four_point_compatibility = false };
  const ghl_m1_closure sentinel = { .xi = -17.0, .chi = -18.0, .root_iterations = -19 };
  ghl_m1_closure closure = sentinel;
  ghl_m1_comoving comoving
        = { .J = 2.0, .HD = { 1.0, 0.0, 0.0 }, .HU = { 1.0, 0.0, 0.0 } };
  if(ghl_m1_closure_private_finalize_fallback(
           ghl_error_m1_invalid_state, NULL, NULL, &closure)
           != ghl_error_m1_invalid_state
     || !m1_closure_identical(&closure, &sentinel)) {
    fail("failed comoving conversion changed the fallback output");
  }
  comoving.J = 0.0;
  if(ghl_m1_closure_private_finalize_fallback(
           ghl_success, &comoving, &candidate, &closure)
           != ghl_error_m1_invalid_state
     || !m1_closure_identical(&closure, &sentinel)) {
    fail("fallback finalizer accepted nonpositive comoving energy");
  }
  comoving.J = -1.0;
  if(ghl_m1_closure_private_finalize_fallback(
           ghl_success, &comoving, &candidate, &closure)
           != ghl_error_m1_invalid_state
     || !m1_closure_identical(&closure, &sentinel)) {
    fail("fallback finalizer accepted negative comoving energy");
  }

  comoving = (ghl_m1_comoving){ .J = 2.0,
                                .HD = { 1.0, 0.0, 0.0 },
                                .HU = { 1.0, 0.0, 0.0 } };
  if(ghl_m1_closure_private_finalize_fallback(
           ghl_success, &comoving, &candidate, &closure)
           != ghl_success
     || closure.xi != 0.5 || closure.P[0][0] != candidate.P[0][0]
     || closure.chi != candidate.chi
     || closure.root_iterations != candidate.root_iterations) {
    fail("ordinary fallback finalizer did not publish its validated flux factor");
  }

  closure = sentinel;
  comoving = (ghl_m1_comoving){ .J = 1.0 };
  if(ghl_m1_closure_private_finalize_fallback(
           ghl_success, &comoving, &candidate, &closure)
           != ghl_success
     || closure.xi != 0.0) {
    fail("ordinary fallback did not preserve a zero comoving contraction");
  }
  closure = sentinel;
  const double tolerated_xi = 1.0 + 1024.0 * DBL_EPSILON;
  comoving = (ghl_m1_comoving){ .J = 1.0,
                                .HD = { tolerated_xi * tolerated_xi, 0.0, 0.0 },
                                .HU = { 1.0, 0.0, 0.0 } };
  if(ghl_m1_closure_private_finalize_fallback(
           ghl_success, &comoving, &candidate, &closure)
           != ghl_success
     || closure.xi != 1.0) {
    fail("ordinary fallback did not clip the exact tolerated streaming overshoot");
  }

  closure = sentinel;
  comoving = (ghl_m1_comoving){ .J = 1.0,
                                .HD = { 1.21, 0.0, 0.0 },
                                .HU = { 1.0, 0.0, 0.0 } };
  if(ghl_m1_closure_private_finalize_fallback(
           ghl_success, &comoving, &candidate, &closure)
           != ghl_error_m1_invalid_state
     || !m1_closure_identical(&closure, &sentinel)) {
    fail("ordinary fallback accepted a flux contraction above J squared");
  }
  closure = sentinel;
  comoving = (ghl_m1_comoving){ .J = 1.0, .Hn = 1.0e-8 };
  if(ghl_m1_closure_private_finalize_fallback(
           ghl_success, &comoving, &candidate, &closure)
           != ghl_success
     || closure.xi != 0.0) {
    fail("ordinary fallback failed to clip a tolerated negative contraction");
  }
  closure = sentinel;
  comoving.Hn = 1.0e-6;
  if(ghl_m1_closure_private_finalize_fallback(
           ghl_success, &comoving, &candidate, &closure)
           != ghl_error_m1_invalid_state
     || !m1_closure_identical(&closure, &sentinel)) {
    fail("ordinary fallback accepted a negative contraction beyond its tolerance");
  }
  closure = sentinel;
  comoving = (ghl_m1_comoving){ .J = 1.0, .HD = { INFINITY, 0.0, 0.0 }, .HU = { 1.0 } };
  if(ghl_m1_closure_private_finalize_fallback(
           ghl_success, &comoving, &candidate, &closure)
           != ghl_error_m1_invalid_state
     || !m1_closure_identical(&closure, &sentinel)) {
    fail("ordinary fallback accepted a nonfinite contraction");
  }

  const double scaled_J = DBL_MIN * 0.5;
  closure = sentinel;
  comoving = (ghl_m1_comoving){ .J = scaled_J,
                                .HD = { scaled_J * 0.5, 0.0, 0.0 },
                                .HU = { scaled_J * 0.5, 0.0, 0.0 } };
  if(ghl_m1_closure_private_finalize_fallback(
           ghl_success, &comoving, &candidate, &closure)
           != ghl_success
     || closure.xi != 0.5) {
    fail("scaled fallback finalizer did not preserve the normalized flux factor");
  }
  closure = sentinel;
  comoving = (ghl_m1_comoving){ .J = scaled_J, .Hn = scaled_J * 1.0e-8 };
  if(ghl_m1_closure_private_finalize_fallback(
           ghl_success, &comoving, &candidate, &closure)
           != ghl_success
     || closure.xi != 0.0) {
    fail("scaled fallback failed to clip a tolerated negative contraction");
  }
  closure = sentinel;
  comoving = (ghl_m1_comoving){ .J = scaled_J, .Hn = scaled_J * 2.0 };
  if(ghl_m1_closure_private_finalize_fallback(
           ghl_success, &comoving, &candidate, &closure)
           != ghl_error_m1_invalid_state
     || !m1_closure_identical(&closure, &sentinel)) {
    fail("scaled fallback accepted a negative contraction beyond its tolerance");
  }
  closure = sentinel;
  comoving = (ghl_m1_comoving){ .J = scaled_J,
                                .HD = { scaled_J * 1.1, 0.0, 0.0 },
                                .HU = { scaled_J * 1.1, 0.0, 0.0 } };
  if(ghl_m1_closure_private_finalize_fallback(
           ghl_success, &comoving, &candidate, &closure)
           != ghl_error_m1_invalid_state
     || !m1_closure_identical(&closure, &sentinel)) {
    fail("scaled fallback accepted a flux contraction outside the tolerated cone");
  }
  closure = sentinel;
  comoving = (ghl_m1_comoving){ .J = scaled_J, .Hn = INFINITY };
  if(ghl_m1_closure_private_finalize_fallback(
           ghl_success, &comoving, &candidate, &closure)
           != ghl_error_m1_invalid_state
     || !m1_closure_identical(&closure, &sentinel)) {
    fail("scaled fallback accepted a nonfinite normalized contraction");
  }
  closure = sentinel;
  comoving = (ghl_m1_comoving){ .J = scaled_J,
                                .HD = { INFINITY, 0.0, 0.0 },
                                .HU = { 1.0, 0.0, 0.0 } };
  if(ghl_m1_closure_private_finalize_fallback(
           ghl_success, &comoving, &candidate, &closure)
           != ghl_error_m1_invalid_state
     || !m1_closure_identical(&closure, &sentinel)) {
    fail("scaled fallback accepted a nonfinite normalized contraction norm");
  }
}

static void check_private_eulerian_pressure_construction(void) {
  const double gammaUU[3][3]
        = { { 1.0, 0.0, 0.0 }, { 0.0, 1.0, 0.0 }, { 0.0, 0.0, 1.0 } };
  const double direction[3] = { 1.0, 0.0, 0.0 };
  const double factors[] = { 1.0, 1.0 + 64.0 * DBL_EPSILON };
  for(size_t k = 0; k < sizeof(factors) / sizeof(factors[0]); ++k) {
    double P[3][3], chi;
    if(ghl_m1_closure_private_construct_eulerian_pressure(
             2.0, gammaUU, factors[k], direction, P, &chi)
             != ghl_success
       || chi != 1.0 || P[0][0] != 2.0 || P[1][1] != 0.0 || P[2][2] != 0.0) {
      fail("Eulerian pressure did not clip exact or tolerated streaming to chi=1");
      return;
    }
  }
  const double overflowing_metric[3][3]
        = { { DBL_MAX, 0.0, 0.0 }, { 0.0, 1.0, 0.0 }, { 0.0, 0.0, 1.0 } };
  const double zero_direction[3] = { 0.0, 0.0, 0.0 };
  double P[3][3], chi;
  if(ghl_m1_closure_private_construct_eulerian_pressure(
           8.0, overflowing_metric, 0.0, zero_direction, P, &chi)
     != ghl_error_m1_invalid_state) {
    fail("Eulerian pressure constructor accepted an overflowing component");
  }
}

/*
 * A boost of diag(J0,J0/3,J0/3,J0/3) must retain the thick endpoint.
 * The scalar equation can also have a genuine large-xi root: checking only
 * its residual or pressure invariants does not establish endpoint recovery.
 */
static void check_boosted_isotropic_endpoint(void) {
  ghl_m1_parameters params;
  setup_parameters(&params);
  params.E_floor = DBL_MIN;
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  const double J0 = 0.75;
  // The last boost distinguishes direct endpoint evaluation from a partial
  // fix that stabilizes P but still boosts its rounded entries back.
  const double speeds[] = { 0.99, 0.999, 0.9995, 0.9998, 0.9999, 0.99995, 0.999999 };
  const double directions[][3]
        = { { 1.0, 0.0, 0.0 }, { 0.0, 1.0, 0.0 }, { 0.0, 0.0, 1.0 }, { 0.6, 0.8, 0.0 } };
  const double scales[] = { 1.0, 0x1p520, 0x1p-520 };
  for(size_t s = 0; s < sizeof(speeds) / sizeof(speeds[0]); ++s) {
    const double v = speeds[s];
    const double W2 = 1.0 / (1.0 - v * v);
    const double E0 = J0 * (4.0 * W2 - 1.0) / 3.0;
    // Tensor rounding followed by a boost amplifies absolute errors by W^2;
    // allow that conditioning, not a fraction of the wrong branch. The
    // factor covers the contractions and the existing trace correction.
    const double rounding = 128.0 * DBL_EPSILON * W2 * E0;
    for(size_t d = 0; d < sizeof(directions) / sizeof(directions[0]); ++d) {
      for(size_t e = 0; e < sizeof(scales) / sizeof(scales[0]); ++e) {
        ghl_primitive_quantities prims = { 0 };
        ghl_m1_rad_state state = { .E = scales[e] * E0 };
        for(int i = 0; i < 3; ++i) {
          prims.vU[i] = v * directions[d][i];
          state.F[i] = scales[e] * (4.0 * J0 * W2 * prims.vU[i] / 3.0);
        }
        ghl_m1_closure closure;
        if(ghl_m1_compute_closure_with_primitives(
                 &params, &metric, &prims, &state, &closure)
           != ghl_success) {
          fail("boosted isotropic closure failed to publish");
          return;
        }
        if(closure.chi != 1.0 / 3.0 || closure.root_iterations != 0
           || closure.solve_status != ghl_m1_closure_solve_converged
           || !closure.four_point_compatibility
           || closure.root_residual > 1024.0 * DBL_EPSILON) {
          fail("boosted isotropic state missed the thick endpoint");
        }
        for(int i = 0; i < 3; ++i) {
          for(int j = 0; j < 3; ++j) {
            const double expected
                  = J0 * (4.0 * W2 * prims.vU[i] * prims.vU[j] + (i == j)) / 3.0;
            if(!isfinite(closure.P[i][j])
               || fabs(closure.P[i][j] / scales[e] - expected) > rounding) {
              fail("boosted isotropic state published the wrong pressure");
            }
          }
        }
        ghl_m1_comoving moments;
        if(ghl_m1_compute_comoving_moments(
                 &params, &metric, &prims, &state, &closure, &moments)
                 != ghl_success
           || !isfinite(moments.J) || fabs(moments.J / scales[e] - J0) > rounding) {
          fail("boosted isotropic state did not recover its comoving energy");
        }
        // For the first x boost, a shear stress adds H^y = -W v P^xy.
        if(s == 0 && d == 0 && e == 0) {
          closure.P[0][1] = closure.P[1][0] = .001;
          ghl_abort_if_error(ghl_m1_compute_comoving_moments(
                &params, &metric, &prims, &state, &closure, &moments));
          if(!(fabs(moments.HU[1] + sqrt(W2) * v * closure.P[0][1]) <= DBL_EPSILON)) {
            fail("boosted closure discarded the shear stress");
          }
        }
      }
    }
  }
}

static void check_near_isotropic_endpoint_gate(void) {
  ghl_m1_parameters params;
  setup_parameters(&params);
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  const double v = 0.9998, J0 = 0.75;
  const double W2 = 1.0 / (1.0 - v * v);
  const ghl_primitive_quantities prims = { .vU = { v, 0.0, 0.0 } };
  // High-precision evaluation of the original pressure/contraction equations
  // on these binary64 inputs gives endpoint residuals about 4e-16 and 4e-8,
  // respectively, on opposite sides of the 1024-epsilon threshold.
  const double flux_offsets[] = { 1.0e-8, 1.0e-4 };
  for(size_t k = 0; k < sizeof(flux_offsets) / sizeof(flux_offsets[0]); ++k) {
    const ghl_m1_rad_state state
          = { .E = J0 * (4.0 * W2 - 1.0) / 3.0,
              .F = { 4.0 * J0 * W2 * v / 3.0 + J0 * flux_offsets[k], 0.0, 0.0 } };
    ghl_m1_closure closure;
    if(ghl_m1_compute_closure_with_primitives(&params, &metric, &prims, &state, &closure)
             != ghl_success
       || closure.solve_status != ghl_m1_closure_solve_converged
       || !closure.four_point_compatibility) {
      fail("near-isotropic closure did not converge on the primary path");
      return;
    }
    if((k == 0 && (closure.chi != 1.0 / 3.0 || closure.root_iterations != 0))
       || (k == 1 && (closure.chi <= 1.0 / 3.0 || closure.root_iterations == 0))) {
      fail("near-isotropic closure did not respect the endpoint residual gate");
    }
  }
}

static void check_both_closure_endpoints(void) {
  ghl_m1_parameters params;
  if(ghl_m1_initialize(DBL_MIN, DBL_MIN, 1.0e-8, 1.0e-6, 1.0e-12, 20, 1.0e-10, &params)
     != ghl_success) {
    fail("endpoint closure parameters were rejected");
    return;
  }
  params.comoving_minerbo = false;
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  const ghl_primitive_quantities prims = { .u0 = 1.0 };
  const ghl_m1_rad_state endpoint_states[]
        = { { .E = 1.0, .F = { 0.0, 0.0, 0.0 } }, { .E = 1.0, .F = { 1.0, 0.0, 0.0 } } };
  for(size_t i = 0; i < sizeof(endpoint_states) / sizeof(endpoint_states[0]); ++i) {
    ghl_m1_closure closure = { 0 };
    if(ghl_m1_compute_closure_with_primitives(
             &params, &metric, &prims, &endpoint_states[i], &closure)
             != ghl_success
       || closure.solve_status != ghl_m1_closure_solve_converged
       || closure.root_iterations != 0) {
      fail("exact Minerbo endpoint did not converge without root iterations");
      return;
    }
    const double expected_xi = i == 0 ? 0.0 : 1.0;
    if(fabs(closure.xi - expected_xi) > 8.0 * DBL_EPSILON) {
      fail("exact Minerbo endpoint published the wrong flux factor");
      return;
    }
  }
}

/*
 * Flat metric with zero shift and unit lapse, so prims->vU is the Eulerian
 * three-velocity and the reduced flux factor is the Euclidean |F|/E.
 */
static void setup_velocity(ghl_primitive_quantities *restrict prims, const double V[3]) {
  memset(prims, 0, sizeof(*prims));
  prims->vU[0] = V[0];
  prims->vU[1] = V[1];
  prims->vU[2] = V[2];
}

static int
published_tensor_is_exactly_symmetric(const ghl_m1_closure *restrict closure) {
  for(int i = 0; i < 3; ++i) {
    for(int j = i + 1; j < 3; ++j) {
      if(closure->P[i][j] != closure->P[j][i]) {
        return 0;
      }
    }
  }
  return 1;
}

/*
 * Sweep transverse flux directions at a speed inside the PSD regime. Every
 * state is admissible, so every call must succeed and each returned tensor
 * must be exactly symmetric.
 */
static void check_psd_fallback_publishes_symmetric_tensors(void) {
  ghl_m1_parameters params;
  setup_parameters(&params);
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);

  const double V[3] = { 0.8, 0.0, 0.0 };
  ghl_primitive_quantities prims;
  setup_velocity(&prims, V);

  int sampled = 0;
  int fallbacks = 0;
  for(int step = 0; step < 720; ++step) {
    const double phi = 2.0 * M_PI * (double)step / 720.0;
    for(int k = 1; k <= 9; ++k) {
      const double flux_factor = 0.1 * (double)k;
      ghl_m1_rad_state rad_state;
      rad_state.E = 1.0;
      // Transverse to V: no x component.
      rad_state.F[0] = 0.0;
      rad_state.F[1] = flux_factor * cos(phi);
      rad_state.F[2] = flux_factor * sin(phi);

      ghl_m1_closure closure;
      memset(&closure, 0, sizeof(closure));
      const ghl_error_codes_t error = ghl_m1_compute_closure_with_primitives(
            &params, &metric, &prims, &rad_state, &closure);
      if(error != ghl_success) {
        fail("admissible transverse-flux state failed to publish a closure");
        return;
      }
      if(!published_tensor_is_exactly_symmetric(&closure)) {
        fail("published pressure tensor is not exactly symmetric");
        return;
      }
      sampled++;
      if(!closure.four_point_compatibility) {
        fallbacks++;
      }
    }
  }

  if(sampled == 0) {
    fail("transverse sweep produced no samples");
    return;
  }
  if(fallbacks == 0) {
    fail("transverse sweep never reached the PSD admissibility fallback; this "
         "test no longer covers the path it owns");
    return;
  }
}

/*
 * An exact-zero Eulerian flux with a moving fluid takes the same fallback for a
 * different, documented reason.
 */
static void check_zero_flux_fallback(const double energy) {
  ghl_m1_parameters params;
  setup_parameters(&params);
  params.E_floor = fmin(params.E_floor, energy);
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);

  const double V[3] = { 0.3, 0.1, -0.2 };
  ghl_primitive_quantities prims;
  setup_velocity(&prims, V);

  ghl_m1_rad_state rad_state;
  rad_state.E = energy;
  rad_state.F[0] = 0.0;
  rad_state.F[1] = 0.0;
  rad_state.F[2] = 0.0;

  ghl_m1_closure closure;
  memset(&closure, 0, sizeof(closure));
  if(ghl_m1_compute_closure_with_primitives(
           &params, &metric, &prims, &rad_state, &closure)
     != ghl_success) {
    fail("exact-zero-flux state failed to publish a closure");
    return;
  }
  if(!published_tensor_is_exactly_symmetric(&closure)) {
    fail("zero-flux published pressure tensor is not exactly symmetric");
  }
  if(closure.four_point_compatibility) {
    fail("exact-zero-flux state with a moving fluid did not take the fallback; "
         "this test no longer covers the path it owns");
    return;
  }
}

/*
 * In this flat, unit-energy sweep, PSD is equivalent to nonnegative principal
 * minors of C = P - F F^T. This check is independent of the
 * metric-congruence and Jacobi validation machinery.
 */
static int flat_unit_energy_covariance_is_psd(
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_closure *restrict closure) {
  double C[3][3];
  double scale = 1.0;
  for(int i = 0; i < 3; ++i) {
    for(int j = 0; j < 3; ++j) {
      C[i][j] = closure->P[i][j] - rad_state->F[i] * rad_state->F[j];
      if(!isfinite(C[i][j])) {
        return 0;
      }
      scale = fmax(scale, fabs(C[i][j]));
    }
  }
  const double tolerance = 4096.0 * DBL_EPSILON;
  for(int i = 0; i < 3; ++i) {
    for(int j = 0; j < 3; ++j) {
      C[i][j] /= scale;
    }
    if(C[i][i] < -tolerance) {
      return 0;
    }
  }
  for(int i = 0; i < 3; ++i) {
    for(int j = i + 1; j < 3; ++j) {
      if(C[i][i] * C[j][j] - C[i][j] * C[j][i] < -tolerance) {
        return 0;
      }
    }
  }
  const double determinant = C[0][0] * (C[1][1] * C[2][2] - C[1][2] * C[2][1])
                             - C[0][1] * (C[1][0] * C[2][2] - C[1][2] * C[2][0])
                             + C[0][2] * (C[1][0] * C[2][1] - C[1][1] * C[2][0]);
  return determinant >= -tolerance;
}

/* Check the sampled aligned path and transverse moment realizability. */
static void check_psd_regime_boundary(void) {
  ghl_m1_parameters params;
  setup_parameters(&params);
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);

  const double flux_factors[] = { 0.05, 0.2, 0.4, 0.6, 0.8, 0.95 };
  const int flux_count = (int)(sizeof(flux_factors) / sizeof(flux_factors[0]));

  for(int speed_step = 1; speed_step <= 9; ++speed_step) {
    const double speed = 0.1 * (double)speed_step;
    const double V[3] = { speed, 0.0, 0.0 };
    ghl_primitive_quantities prims;
    setup_velocity(&prims, V);

    for(int k = 0; k < flux_count; ++k) {
      const double flux_factor = flux_factors[k];

      // Flux aligned with and opposed to the flow must stay on the primary
      // construction at every speed tested.
      for(int sign = -1; sign <= 1; sign += 2) {
        ghl_m1_rad_state rad_state;
        rad_state.E = 1.0;
        rad_state.F[0] = (double)sign * flux_factor;
        rad_state.F[1] = 0.0;
        rad_state.F[2] = 0.0;
        ghl_m1_closure closure;
        memset(&closure, 0, sizeof(closure));
        if(ghl_m1_compute_closure_with_primitives(
                 &params, &metric, &prims, &rad_state, &closure)
           != ghl_success) {
          fail("aligned-flux state failed to publish a closure");
          return;
        }
        if(!published_tensor_is_exactly_symmetric(&closure)) {
          fail("aligned-flux published pressure tensor is not exactly symmetric");
          return;
        }
        if(!closure.four_point_compatibility) {
          fail("flux aligned with the fluid velocity reached the PSD fallback; "
               "the documented regime has widened");
          return;
        }
      }

      // Moderate transverse flow can require the covariance fallback even
      // when the primary pressure tensor alone is positive definite.
      if(speed <= 0.4) {
        ghl_m1_rad_state rad_state;
        rad_state.E = 1.0;
        rad_state.F[0] = 0.0;
        rad_state.F[1] = flux_factor;
        rad_state.F[2] = 0.0;
        ghl_m1_closure closure;
        memset(&closure, 0, sizeof(closure));
        if(ghl_m1_compute_closure_with_primitives(
                 &params, &metric, &prims, &rad_state, &closure)
           != ghl_success) {
          fail("moderate transverse-flux state failed to publish a closure");
          return;
        }
        if(!published_tensor_is_exactly_symmetric(&closure)
           || !flat_unit_energy_covariance_is_psd(&rad_state, &closure)) {
          fail("transverse-flux closure published nonrealizable moments");
          return;
        }
        if(!closure.four_point_compatibility
           && (closure.solve_status != ghl_m1_closure_solve_endpoint_fallback
               || closure.root_iterations != 0 || closure.root_residual != 0.0)) {
          fail("transverse-flux fallback published inconsistent diagnostics");
          return;
        }
        if(speed_step == 4 && flux_factor == 0.8 && closure.four_point_compatibility) {
          fail("known nonrealizable primary covariance did not select the fallback");
          return;
        }
      }
    }
  }
}

/*
 * Crossing the E^2 overflow boundary must not change the dimensionless
 * closure. A nonidentity metric distinguishes F_i V^i from F^i V^i.
 */
static void check_large_energy_scaling(void) {
  ghl_m1_parameters params;
  setup_parameters(&params);
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  metric.gammaDD[0][0] = 4.0;
  metric.gammaUU[0][0] = 0.25;
  metric.detgamma = 4.0;
  metric.sqrt_detgamma = 2.0;
  const double V[3] = { 0.1, 0.0, 0.0 };
  ghl_primitive_quantities prims;
  setup_velocity(&prims, V);

  // 2^520 has a finite pressure tensor but its square exceeds DBL_MAX.
  const double energies[] = { 1.0, 0x1p520 };
  ghl_m1_closure closures[2];
  for(int k = 0; k < 2; ++k) {
    const ghl_m1_rad_state state
          = { .E = energies[k], .F = { 0.8 * energies[k], 0.0, 0.0 } };
    if(ghl_m1_compute_closure_with_primitives(
             &params, &metric, &prims, &state, &closures[k])
       != ghl_success) {
      fail("energy-scaled closure failed to publish");
      return;
    }
  }
  const double tolerance = params.closure_root_residual_tolerance;
  if(fabs(closures[0].xi - closures[1].xi) > tolerance
     || fabs(closures[0].chi - closures[1].chi) > tolerance) {
    fail("dimensionless closure changed across the E^2 overflow boundary");
  }
  for(int i = 0; i < 3; ++i) {
    for(int j = 0; j < 3; ++j) {
      if(fabs(closures[0].P[i][j] - closures[1].P[i][j] / energies[1]) > tolerance) {
        fail("normalized pressure changed across the E^2 overflow boundary");
      }
    }
  }
}

/*
 * An accepted interval tolerance below the double spacing near the root must
 * still converge rather than exhaust the iteration budget.
 */
static void check_sub_ulp_root_tolerance_converges(void) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  const double V[3] = { 0.45, 0.05, 0.0 };
  ghl_primitive_quantities prims;
  setup_velocity(&prims, V);
  const ghl_m1_rad_state state = { .E = 1.0, .F = { 0.3, 0.4, 0.0 } };

  ghl_m1_parameters params;
  setup_parameters(&params);
  if(ghl_m1_set_closure_solver_controls(1.0e-12, 100, &params) != ghl_success) {
    fail("closure solver rejected the reference tolerance");
    return;
  }
  ghl_m1_closure reference;
  if(ghl_m1_compute_closure_with_primitives(&params, &metric, &prims, &state, &reference)
           != ghl_success
     || reference.solve_status != ghl_m1_closure_solve_converged) {
    fail("reference closure root did not converge");
    return;
  }

  const double tolerances[] = { 1.0e-16, 1.0e-17 };
  for(int k = 0; k < 2; ++k) {
    setup_parameters(&params);
    if(ghl_m1_set_closure_solver_controls(tolerances[k], 100, &params) != ghl_success) {
      fail("closure solver rejected a sub-ulp tolerance");
      return;
    }
    ghl_m1_closure closure;
    if(ghl_m1_compute_closure_with_primitives(&params, &metric, &prims, &state, &closure)
       != ghl_success) {
      fail("sub-ulp tolerance closure failed to publish");
      return;
    }
    if(closure.solve_status != ghl_m1_closure_solve_converged
       || closure.root_iterations >= 100) {
      fail("sub-ulp tolerance closure root exhausted its iterations");
    }
    if(fabs(closure.xi - reference.xi) > 1.0e-12) {
      fail("sub-ulp tolerance closure root moved");
    }
  }
}

/*
 * Coordinate permutations of the same sheared metric must reject an
 * inaccurate finite-flux trace on every axis, leaving the output unchanged.
 */
static void check_trace_failure_on_each_axis(void) {
  ghl_m1_parameters params;
  setup_parameters(&params);
  const double shear = 1.0 - 0x1p-10;
  const double determinant = 1.0 - shear * shear;
  const ghl_primitive_quantities prims = { .u0 = 1.0 };
  for(int axis = 0; axis < 3; ++axis) {
    const int other = (axis + 1) % 3;
    ghl_metric_quantities metric;
    m1_setup_flat_metric(&metric);
    metric.gammaDD[axis][other] = metric.gammaDD[other][axis] = shear;
    metric.gammaUU[axis][axis] = metric.gammaUU[other][other] = 1.0 / determinant;
    metric.gammaUU[axis][other] = metric.gammaUU[other][axis] = -shear / determinant;
    metric.detgamma = determinant;
    metric.sqrt_detgamma = sqrt(determinant);
    ghl_m1_rad_state state = { .E = 1.0 };
    state.F[axis] = 0.3 * sqrt(determinant);
    const ghl_m1_closure sentinel = { .xi = -1.0 };
    ghl_m1_closure closure = sentinel;
    const ghl_error_codes_t error = ghl_m1_compute_closure_with_primitives(
          &params, &metric, &prims, &state, &closure);
    if(error != ghl_error_m1_invalid_state
       || !m1_closure_identical(&closure, &sentinel)) {
      fail("axis-permuted trace failure changed its error or published output");
    }
  }
}

static void check_large_energy_failure_paths(void) {
  ghl_m1_parameters params;
  setup_parameters(&params);
  const struct {
    double energy, metric_scale, speed, flux_factor;
    ghl_error_codes_t error;
  } cases[] = {
    // The thin dyad is zero; only the covariant thick pressure overflows.
    { 0x1p520, 1.0e200, 0.0, 0.0, ghl_error_m1_invalid_state },
    // Homogeneous normalization must retain the endpoint residual rejection
    // already required for a unit-energy, nearly luminal flow.
    { 0x1p520, 1.0, 0x1.fffffffffffffp-1, 0.3, ghl_error_m1_closure_residual_too_large },
    // The zero-flux fallback pressure is finite, but its comoving energy
    // exceeds DBL_MAX. Reject it without changing the output.
    { DBL_MAX, 1.0, 0.3, 0.0, ghl_error_m1_invalid_state }
  };
  for(size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i) {
    ghl_metric_quantities metric;
    m1_setup_flat_metric(&metric);
    metric.gammaDD[0][0] = cases[i].metric_scale;
    metric.gammaUU[0][0] = 1.0 / cases[i].metric_scale;
    metric.detgamma = cases[i].metric_scale;
    metric.sqrt_detgamma = sqrt(cases[i].metric_scale);
    const ghl_primitive_quantities prims = { .vU = { cases[i].speed, 0.0, 0.0 } };
    const ghl_m1_rad_state state
          = { .E = cases[i].energy,
              .F = { cases[i].energy * cases[i].flux_factor, 0.0, 0.0 } };
    const ghl_m1_closure sentinel = { .xi = -1.0 };
    ghl_m1_closure closure = sentinel;
    const ghl_error_codes_t error = ghl_m1_compute_closure_with_primitives(
          &params, &metric, &prims, &state, &closure);
    if(error != cases[i].error || !m1_closure_identical(&closure, &sentinel)) {
      fail("large-energy closure failure changed its error or published output");
    }
  }

#if FLT_RADIX == 2 && DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024
  // The two quadratic forms admit the coordinate velocity and flux
  // separately. Their inconsistent inverse metrics let the cross term
  // grow enough to overflow the comoving energy during closure.
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  metric.gammaDD[0][0] = metric.gammaUU[0][0] = 1.e-308;
  metric.detgamma = 1.e-308;
  metric.sqrt_detgamma = 1.e-154;
  const ghl_primitive_quantities moving = { .vU = { 0.99e154 } };
  const ghl_m1_rad_state state = { .E = 1.0, .F = { -0.8e154 } };
  const ghl_m1_closure saved = { .xi = -1.0 };
  ghl_m1_closure closure = saved;
  if(ghl_m1_compute_closure_with_primitives(&params, &metric, &moving, &state, &closure)
           != ghl_error_m1_invalid_state
     || !m1_closure_identical(&closure, &saved)) {
    fail("overflowing comoving energy published a closure");
  }
#endif
}

static void check_workspace_failure_paths(void) {
  ghl_m1_parameters params;
  setup_parameters(&params);
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  const ghl_m1_rad_state zero_flux = { .E = 1.0 };
  const ghl_primitive_quantities nonfinite_velocity = { .vU = { NAN, 0.0, 0.0 } };
  const ghl_m1_closure sentinel = { .xi = -1.0 };
  ghl_m1_closure closure = sentinel;
  if(ghl_m1_compute_closure_with_primitives(
           &params, &metric, &nonfinite_velocity, &zero_flux, &closure)
           != ghl_error_m1_invalid_state
     || !m1_closure_identical(&closure, &sentinel)) {
    fail("workspace propagated a nonfinite primitive velocity incorrectly");
  }

  const double large_shift = DBL_MAX * 0.5;
  metric.betaU[0] = large_shift;
  const ghl_primitive_quantities cancelling_velocity
        = { .vU = { -large_shift, 0.0, 0.0 } };
  const ghl_m1_rad_state overflowing_time_flux = { .E = 8.0, .F = { 4.0, 0.0, 0.0 } };
  closure = sentinel;
  if(ghl_m1_compute_closure_with_primitives(
           &params, &metric, &cancelling_velocity, &overflowing_time_flux, &closure)
           != ghl_error_m1_invalid_state
     || !m1_closure_identical(&closure, &sentinel)) {
    fail("workspace accepted an overflowing time component of the flux covector");
  }

  metric.betaU[0] = 1.0e200;
  const ghl_primitive_quantities cancelling_large_shift
        = { .vU = { -1.0e200, 0.0, 0.0 } };
  closure = sentinel;
  if(ghl_m1_compute_closure_with_primitives(
           &params, &metric, &cancelling_large_shift, &zero_flux, &closure)
           != ghl_error_m1_invalid_state
     || !m1_closure_identical(&closure, &sentinel)) {
    fail("workspace accepted an overflowing ordinary-range thick pressure");
  }

  const ghl_m1_rad_state large_energy_zero_flux = { .E = 0x1p520 };
  closure = sentinel;
  if(ghl_m1_compute_closure_with_primitives(
           &params, &metric, &cancelling_large_shift, &large_energy_zero_flux, &closure)
           != ghl_error_m1_invalid_state
     || !m1_closure_identical(&closure, &sentinel)) {
    fail("workspace accepted an overflowing scaled thick pressure");
  }

  m1_setup_flat_metric(&metric);
  metric.gammaDD[0][0] = 1.0e308;
  metric.gammaUU[0][0] = 1.0e-308;
  metric.detgamma = 1.0e308;
  metric.sqrt_detgamma = sqrt(metric.detgamma);
  const ghl_m1_rad_state ordinary_thin_overflow
        = { .E = 2.0, .F = { 1.0e154, 0.0, 0.0 } };
  const ghl_primitive_quantities rest = { .vU = { 0.0, 0.0, 0.0 } };
  closure = sentinel;
  if(ghl_m1_compute_closure_with_primitives(
           &params, &metric, &rest, &ordinary_thin_overflow, &closure)
           != ghl_error_m1_invalid_state
     || !m1_closure_identical(&closure, &sentinel)) {
    fail("workspace accepted an overflowing ordinary-range thin pressure");
  }

  const ghl_m1_rad_state scaled_thin_overflow
        = { .E = 0x1p520, .F = { DBL_MAX, 0.0, 0.0 } };
  closure = sentinel;
  if(ghl_m1_compute_closure_with_primitives(
           &params, &metric, &rest, &scaled_thin_overflow, &closure)
           != ghl_error_m1_invalid_state
     || !m1_closure_identical(&closure, &sentinel)) {
    fail("workspace accepted an overflowing scaled thin pressure");
  }

  m1_setup_flat_metric(&metric);
  metric.lapse = 2.0;
  const ghl_m1_rad_state large_energy = { .E = DBL_MAX * 0.5 };
  closure = sentinel;
  if(ghl_m1_compute_closure_with_primitives(
           &params, &metric, &rest, &large_energy, &closure)
           != ghl_error_m1_invalid_state
     || !m1_closure_identical(&closure, &sentinel)) {
    fail("closure evaluation accepted an overflowing stress-energy trace term");
  }
}

static void check_decomposition_trace_overflow(void) {
  ghl_m1_parameters params;
  setup_parameters(&params);
  params.epsilon_c = 0.0;
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  const ghl_primitive_quantities rest = { .u0 = 1.0 };
  const double energy = 0.75 * DBL_MAX;
  const ghl_m1_rad_state streaming = { .E = energy, .F = { 0.0, energy } };
  const ghl_m1_closure_decomposition_diagnostic saved = { .Pthick_trace_over_3 = -1.0 };
  ghl_m1_closure_decomposition_diagnostic diagnostic = saved;
  // An inconsistent inverse metric transverse to the beam leaves the
  // streaming closure valid. The separately reported thick trace uses that
  // inverse component and cannot be represented even after dividing by 3.
  metric.gammaUU[0][0] = 16.0;
  ghl_m1_closure closure;
  if(ghl_m1_compute_closure_with_primitives(
           &params, &metric, &rest, &streaming, &closure)
           != ghl_success
     || !closure.four_point_compatibility || closure.xi != 1.0) {
    fail("thick trace overflow did not retain the streaming closure");
  }
  if(ghl_m1_compute_closure_decomposition_diagnostic(
           &params, &metric, &rest, &streaming, &diagnostic)
           != ghl_error_m1_invalid_state
     || memcmp(&diagnostic, &saved, sizeof diagnostic) != 0) {
    fail("overflowing thick trace published a closure diagnostic");
  }
}

static void check_derivative_fallbacks(void) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_m1_parameters params;
  setup_parameters(&params);
  const ghl_primitive_quantities rest = { .u0 = 1.0 };
  const ghl_m1_rad_state beam = { .E = 1.0, .F = { 0.5, 0.125 } };
  ghl_m1_collision_geometry geometry = { 0 };
  ghl_m1_collision_species_prepared species = { 0 };
  ghl_abort_if_error(ghl_m1_closure_private_prepare(
        &params, &metric, &rest, &beam, &geometry, &species));
  const double saved[4][3][3] = { { { -1.0 } } };
  double dP[4][3][3];
  memcpy(dP, saved, sizeof dP);

  for(int missing = 0; missing < 5; ++missing) {
    if(ghl_m1_closure_private_radiation_derivatives(
             missing == 0 ? NULL : &metric, missing == 1 ? NULL : &rest,
             missing == 2 ? NULL : &beam, missing == 3 ? NULL : &species.closure,
             missing == 4 ? NULL : dP)
       || memcmp(dP, saved, sizeof dP) != 0) {
      fail("incomplete closure derivative inputs published a pressure derivative");
    }
  }
  const ghl_m1_collision_geometry empty = { 0 };
  if(ghl_m1_closure_private_prepared_derivatives(
           &metric, &rest, &beam, NULL, &species, dP)
     || ghl_m1_closure_private_prepared_derivatives(
           &metric, &rest, &beam, &empty, &species, dP)
     || ghl_m1_closure_private_prepared_derivatives(
           &metric, &rest, &beam, &geometry, NULL, dP)
     || memcmp(dP, saved, sizeof dP) != 0) {
    fail("incomplete preparation published a pressure derivative");
  }
  // Check the derivative's contractions when a prepared
  // closure is presented with a damaged inverse metric.
  const double invalid_diagonal[] = { 0.0, DBL_MAX };
  for(size_t i = 0; i < sizeof invalid_diagonal / sizeof invalid_diagonal[0]; ++i) {
    ghl_metric_quantities damaged = metric;
    damaged.gammaUU[0][0] = invalid_diagonal[i];
    damaged.gammaUU[1][1] = invalid_diagonal[i];
    if(ghl_m1_closure_private_prepared_derivatives(
             &damaged, &rest, &beam, &geometry, &species, dP)
       || memcmp(dP, saved, sizeof dP) != 0) {
      fail("unusable flux norm published a pressure derivative");
    }
  }
  const double invalid_xi[] = { -0.5, 1.5, NAN };
  for(size_t i = 0; i < sizeof invalid_xi / sizeof invalid_xi[0]; ++i) {
    ghl_m1_closure invalid = species.closure;
    invalid.xi = invalid_xi[i];
    if(ghl_m1_closure_private_radiation_derivatives(&metric, &rest, &beam, &invalid, dP)
       || memcmp(dP, saved, sizeof dP) != 0) {
      fail("invalid Minerbo flux factor published a derivative");
    }
  }

  // Choose the stored pressure difference so the derivative of the
  // normalized closure residual with respect to xi^2 vanishes at xi=1.
  const ghl_m1_collision_geometry singular_geometry
        = { .valid = true, .W = 1.25, .VU = { 0.6 }, .VD = { 0.6 } };
  const ghl_m1_collision_species_prepared singular_species
        = { .closure = { .four_point_compatibility = true,
                         .solve_status = ghl_m1_closure_solve_converged,
                         .xi = 1.0 },
            .thickDD = { { 5.0 / 18.0 } } };
  const ghl_m1_rad_state singular_state = { .E = 1.0, .F = { 0.5 } };
  if(ghl_m1_closure_private_prepared_derivatives(
           &metric, &rest, &singular_state, &singular_geometry, &singular_species, dP)
     || memcmp(dP, saved, sizeof dP) != 0) {
    fail("singular closure residual published a pressure derivative");
  }

  const ghl_m1_rad_state vacuum = { 0 };
  ghl_m1_collision_species_prepared overflow = singular_species;
  overflow.thickDD[0][0] = DBL_MAX;
  if(ghl_m1_closure_private_radiation_derivatives(
           &metric, &rest, &vacuum, &species.closure, dP)
     || ghl_m1_closure_private_prepared_derivatives(
           &metric, &rest, &singular_state, &singular_geometry, &overflow, dP)
     || memcmp(dP, saved, sizeof dP) != 0) {
    fail("vacuum or overflowing residual derivative published a pressure derivative");
  }
  ghl_m1_closure unfinished = species.closure;
  unfinished.solve_status = ghl_m1_closure_solve_iteration_exhausted;
  const ghl_primitive_quantities invalid_velocity = { .vU = { NAN } };
  const ghl_m1_rad_state no_direction = { .E = 1.0 };
  if(ghl_m1_closure_private_radiation_derivatives(&metric, &rest, &beam, &unfinished, dP)
     || ghl_m1_closure_private_radiation_derivatives(
           &metric, &invalid_velocity, &beam, &species.closure, dP)
     || ghl_m1_closure_private_radiation_derivatives(
           &metric, &rest, &no_direction, &species.closure, dP)
     || memcmp(dP, saved, sizeof dP) != 0) {
    fail("undefined pressure derivative did not request finite differences");
  }

  // Without a prepared velocity, the moment transform derives it from the
  // primitives. At rest the comoving energy and flux equal the Eulerian ones.
  ghl_m1_comoving moments;
  ghl_abort_if_error(ghl_m1_compute_comoving_moments_prepared(
        &params, &metric, &rest, &beam, &species.closure, &empty, &moments));
  if(moments.J != beam.E || moments.HU[0] != beam.F[0] || moments.Hn != 0.0) {
    fail("empty velocity cache changed the rest-frame moments");
  }
}

static void check_subnormal_flux_derivative(void) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_m1_parameters params;
  ghl_abort_if_error(
        ghl_m1_initialize(1.e-10, 1.e-10, 1.e-6, 1.e-6, 1.e-10, 80, 1.e-9, &params));
  params.comoving_minerbo = false;
  const ghl_primitive_quantities rest = { .u0 = 1. };
  const ghl_m1_rad_state state = { .E = 1., .F = { DBL_MIN / 16. } };
  ghl_m1_closure closure;
  ghl_abort_if_error(ghl_m1_compute_closure_with_primitives(
        &params, &metric, &rest, &state, &closure));
  if(!closure.four_point_compatibility
     || closure.solve_status != ghl_m1_closure_solve_converged || closure.xi != 0.) {
    fail("subnormal flux did not recover the isotropic closure");
  }
  // E/|F| overflows in the analytic pressure derivative. The closure
  // itself remains valid and its derivative output carries no partial data.
  const double saved[4][3][3] = { { { -1. } } };
  double derivative[4][3][3];
  memcpy(derivative, saved, sizeof derivative);
  if(ghl_m1_closure_private_radiation_derivatives(
           &metric, &rest, &state, &closure, derivative)
     || memcmp(derivative, saved, sizeof derivative) != 0) {
    fail("analytic pressure derivative published an unrepresentable result");
  }
}

/*
 * The pressure is homogeneous in (E,F_i), so its derivative is independent
 * of the overall radiation scale. When the comoving energy or the Minerbo
 * root differential loses range, the solver can request finite differences.
 */
static void check_derivative_energy_range(void) {
  ghl_m1_parameters params;
  ghl_abort_if_error(
        ghl_m1_initialize(1.e-10, 0x1p-1074, 1.e-11, 1.e-6, 1.e-8, 70, 1.e-8, &params));
  params.comoving_minerbo = false;
  const struct {
    double energy, flux_factor, velocity, gamma_xx_inverse;
  } trials[] = { { 0x1p1023, -0.25, 0.75, 1.0 },
                 { 0x1p1021, -0.75, 0.75, 1.0 },
                 { 0x1p-1060, 1.0 - 0x1p-25, 1.0 - 0x1p-20, 2.0 } };
  for(size_t i = 0; i < sizeof trials / sizeof trials[0]; ++i) {
    const double g = trials[i].gamma_xx_inverse, v = trials[i].velocity;
    ghl_metric_quantities metric;
    m1_setup_flat_metric(&metric);
    metric.gammaUU[0][0] = metric.gammaDD[1][1] = g;
    metric.gammaDD[0][0] = metric.gammaUU[1][1] = 1.0 / g;
    const ghl_primitive_quantities prims
          = { .vU = { v * sqrt(g) }, .u0 = 1.0 / sqrt(1.0 - v * v) };
    const ghl_m1_rad_state state = {
      .E = trials[i].energy,
      .F = { trials[i].energy * (trials[i].flux_factor * sqrt(metric.gammaDD[0][0])) }
    };
    const ghl_m1_rad_state unit = { .E = 1.0, .F = { state.F[0] / state.E } };
    ghl_m1_closure closure;
    double reference[4][3][3];
    ghl_abort_if_error(ghl_m1_compute_closure_with_primitives(
          &params, &metric, &prims, &unit, &closure));
    if(!ghl_m1_closure_private_radiation_derivatives(
             &metric, &prims, &unit, &closure, reference)) {
      fail("unit-energy reference pressure derivative was unavailable");
      continue;
    }
    ghl_abort_if_error(ghl_m1_compute_closure_with_primitives(
          &params, &metric, &prims, &state, &closure));
    double derivative[4][3][3];
    const double sentinel[4][3][3] = { { { -1.0 } } };
    memcpy(derivative, sentinel, sizeof derivative);
    if(ghl_m1_closure_private_radiation_derivatives(
             &metric, &prims, &state, &closure, derivative)) {
      for(int q = 0; q < 4; ++q) {
        for(int j = 0; j < 3; ++j) {
          for(int k = 0; k < 3; ++k) {
            if(!m1_nearly_equal(
                     derivative[q][j][k], reference[q][j][k],
                     params.closure_root_residual_tolerance,
                     params.closure_root_residual_tolerance)) {
              fail("pressure derivative changed with the radiation energy scale");
            }
          }
        }
      }
    }
    else if(memcmp(derivative, sentinel, sizeof derivative) != 0) {
      fail("range failure published a partial pressure derivative");
    }
  }
}

static void check_comoving_root_step(void) {
  ghl_m1_parameters params;
  setup_parameters(&params);
  ghl_m1_comoving_bracket bracket = { .z = .25, .hi = 1. };
  ghl_m1_closure result = { 0 };
  // At x=.75 and |H|/J=.5 a flat slope gives the fixed-point proposal z=.5.
  ghl_m1_comoving_trial trial = { .norm = .5, .residual = .25, .derivative = .25 };
  for(int i = 0; i < 2; ++i) {
    trial.k = i;
    trial.u = 1 - i;
    if(ghl_m1_comoving_root_step(&params, &trial, &bracket, &result)
             != ghl_error_m1_invalid_state
       || bracket.z != .25 || result.root_iterations != 0) {
      fail("singular comoving trial advanced the bracket");
    }
  }
  trial.k = trial.u = 1.;
  ghl_abort_if_error(ghl_m1_comoving_root_step(&params, &trial, &bracket, &result));
  if(bracket.z != .5 || bracket.lo != .25 || bracket.hi != 1. || bracket.converged
     || result.root_iterations != 1) {
    fail("comoving fixed-point proposal");
  }
}

static void check_minerbo_proposals(void) {
  // Nonpositive thin energy, absent bracket, small derivative and
  // a poorly conditioned root beyond the Newton iteration budget.
  const ghl_m1_minerbo_polynomial rejected[] = { { 1, -1, .25, 0, 0 },
                                                 { 1, 0, .25, .75, 0 },
                                                 { 1, 0, .25, 2, -2 },
                                                 { 1, 5, .125, 3, 9 } };
  for(size_t i = 0; i < sizeof rejected / sizeof rejected[0]; i++) {
    double xi = -1;
    if(ghl_m1_minerbo_propose(rejected[i], &xi) || xi != -1) {
      fail("rejected Minerbo trial changed the initial estimate");
    }
  }
  // Newton overshoots both sides of the bracket in these two cases.
  const ghl_m1_minerbo_polynomial bounded[]
        = { { 1, 0, .25, 2, -3 }, { 1, 0, .5, -10, 8 } };
  for(int i = 0; i < 2; i++) {
    double xi = -1;
    const ghl_m1_minerbo_polynomial p = bounded[i];
    const int n = ghl_m1_minerbo_propose(p, &xi);
    const double z = xi * xi, w = z * (3 - xi + 3 * z) / 5;
    if(!n || !(xi > 0 && xi < 1) || fabs(z - p.h - w * (p.dh + w * p.hh)) > 1.e-13) {
      fail("safeguarded Newton step failed to recover the interior root");
    }
  }
}

static void compare_prepared_root(
      ghl_m1_parameters p,
      int axis,
      double speed,
      double energy,
      double flux_factor) {
  ghl_metric_quantities g;
  m1_setup_flat_metric(&g);
  ghl_primitive_quantities v = { 0 };
  v.vU[axis] = speed;
  ghl_m1_rad_state rad = { .E = energy };
  rad.F[axis] = energy * flux_factor;
  ghl_m1_collision_geometry geometry = { 0 };
  ghl_m1_collision_species_prepared species = { 0 };
  ghl_m1_closure reference;
  ghl_abort_if_error(
        ghl_m1_compute_closure_with_primitives(&p, &g, &v, &rad, &reference));
  ghl_abort_if_error(
        ghl_m1_closure_private_prepare(&p, &g, &v, &rad, &geometry, &species));
  if(!geometry.valid || !(fabs(species.closure.xi - reference.xi) < 1.e-10)
     || !(species.closure.root_residual <= p.closure_root_residual_tolerance)) {
    fail("prepared collision closure disagrees with Brent");
  }
}

static void check_prepared_roots(void) {
  ghl_m1_parameters p;
  setup_parameters(&p);
  p.epsilon_c = 1.e-18;
  p.state_admission = ghl_m1_state_admission_positive;
  for(int axis = 0; axis < 3; axis++) {
    compare_prepared_root(p, axis, .25, 1, 0);
    compare_prepared_root(p, axis, 0, 1, 1.e-8);
  }
  compare_prepared_root(p, 0, 0, 1, 0);
  compare_prepared_root(p, 0, 0, 1, 1 - 1.e-11);
  compare_prepared_root(p, 0, .5, sqrt(DBL_MIN), .75);
  compare_prepared_root(p, 0, .59, 1, .999999);
  compare_prepared_root(p, 0, .7, 1, .375);

  // Each nondefault root control must be respected independently.
  ghl_m1_parameters custom = p;
  custom.closure_root_max_iterations = 99;
  compare_prepared_root(custom, 0, 0, 1, .375);
  custom = p;
  custom.closure_root_tolerance = 1.e-13;
  compare_prepared_root(custom, 0, 0, 1, .375);
  custom = p;
  custom.closure_root_residual_tolerance = 1.e-11;
  compare_prepared_root(custom, 0, 0, 1, .375);
}

static void check_boosted_pressure_limits(void) {
  ghl_metric_quantities g;
  m1_setup_flat_metric(&g);
  ghl_m1_parameters p;
  setup_parameters(&p);
  p.epsilon_c = 1.e-18;
  p.state_admission = ghl_m1_state_admission_positive;
  ghl_primitive_quantities v = { .vU = { .95 } };
  ghl_m1_rad_state rad = { .E = 1, .F = { 1 + 48 * DBL_EPSILON } };
  ghl_m1_closure candidate = { .P = { { 1 } } }, out = { .xi = -1 };
  if(ghl_m1_closure_private_publish_fallback(&p, &g, &v, &rad, &candidate, &out)
           != ghl_error_m1_invalid_state
     || out.xi != -1) {
    fail("boosted fallback accepted a superluminal comoving flux");
  }
  if(ghl_m1_compute_closure_with_primitives(&p, &g, &v, &rad, &out)
           != ghl_error_m1_invalid_state
     || out.xi != -1) {
    fail("primary closure accepted a superluminal comoving flux");
  }

  // At the bottom of the subnormal range a redshifted beam can
  // round to J=0 even though the Eulerian pressure is nonzero.
  rad.E = rad.F[0] = candidate.P[0][0] = nextafter(0., 1.);
  if(ghl_m1_closure_private_publish_fallback(&p, &g, &v, &rad, &candidate, &out)
           != ghl_error_m1_invalid_state
     || out.xi != -1) {
    fail("fallback published a beam with zero comoving energy");
  }

  // A damaged inverse metric can leave the covariant pressure and
  // longitudinal contraction intact but overflow the transverse norm.
  rad = (ghl_m1_rad_state){ .E = 1, .F = { 0, 0, .5 } };
  candidate = (ghl_m1_closure){ .P = { { .25 }, { 0, .25 }, { 0, 0, .5 } } };
  g.gammaUU[1][2] = 0x1p600;
  if(ghl_m1_closure_private_publish_fallback(&p, &g, &v, &rad, &candidate, &out)
           != ghl_error_m1_invalid_state
     || out.xi != -1) {
    fail("fallback published an overflowing transverse flux norm");
  }
}

static void check_cached_boost(void) {
  ghl_metric_quantities g;
  m1_setup_flat_metric(&g);
  ghl_m1_parameters p;
  setup_parameters(&p);
  const ghl_primitive_quantities rest = { .u0 = 1 };
  ghl_m1_rad_state rad = { .E = 1, .F = { .5 } };
  ghl_m1_collision_geometry geometry = { 0 };
  ghl_m1_collision_species_prepared species = { 0 };
  ghl_abort_if_error(
        ghl_m1_closure_private_prepare(&p, &g, &rest, &rad, &geometry, &species));
  // A boost inconsistent with zero spatial velocity must still satisfy the
  // tensor residual before a proposed scalar root can be accepted.
  geometry.W = nextafter(1., 2.);
  geometry.VD[0] = .1;
  geometry.W2 = SQR(geometry.W);
  const ghl_error_codes_t err
        = ghl_m1_closure_private_prepare(&p, &g, &rest, &rad, &geometry, &species);
  // With V^i=0, J=W^2 E and H^i=W F^i in the trial tensor.
  // The supplied covariant velocity sets Hn=-0.1 H^x.
  const double expected = .5 * sqrt(.99) / geometry.W;
  if(err != ghl_success || !(fabs(species.closure.xi - expected) < 1.e-10)
     || !(species.closure.root_residual <= p.closure_root_residual_tolerance)) {
    fail("cached boost bypassed tensor residual check");
  }
  geometry.W = 1.e100;
  geometry.VD[0] = 0;
  geometry.W2 = SQR(geometry.W);
  rad = (ghl_m1_rad_state){ .E = 1.e140 };
  if(ghl_m1_closure_private_prepare(&p, &g, &rest, &rad, &geometry, &species)
     != ghl_error_m1_invalid_state) {
    fail("cached boost published an unrepresentable root");
  }
}

static void check_nearly_streaming_aligned_boost(void) {
  ghl_m1_parameters params;
  setup_parameters(&params);
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  const double W = 44.7;
  const ghl_primitive_quantities prims
        = { .vU = { sqrt(1.0 - 1.0 / (W * W)), 0.0, 0.0 } };
  const ghl_m1_rad_state rad = { .E = 1.0, .F = { 1.0 - 1.0e-8, 0.0, 0.0 } };
  ghl_m1_closure closure;
  /* The one-dimensional Lorentz transform in high precision gives this
   * root for the binary64 inputs above. */
  const double reference_xi = 0.9226121767558298;
  if(ghl_m1_compute_closure_with_primitives(&params, &metric, &prims, &rad, &closure)
           != ghl_success
     || !closure.four_point_compatibility
     || closure.root_residual > params.closure_root_residual_tolerance
     || fabs(closure.xi - reference_xi) > params.closure_root_residual_tolerance
     || closure.P[0][0] <= rad.F[0] * rad.F[0] || closure.P[1][1] <= 0.0
     || closure.P[2][2] <= 0.0) {
    fail("near-streaming aligned closure lost its physical root");
  }
}

static void check_comoving_minerbo_boosts(
      const ghl_m1_parameters *params,
      const ghl_metric_quantities *metric) {
  // Boost a unit-energy comoving state along its flux axis.
  const double velocities[] = { 0., .4, .95 };
  const double fluxes[] = { -.9, 0., .65, 1. };
  for(int i = 0; i < 3; ++i) {
    const double v = velocities[i], W2 = 1. / (1. - v * v);
    const ghl_primitive_quantities prims = { .u0 = sqrt(W2), .vU = { v } };
    for(int j = 0; j < 4; ++j) {
      const double f = fluxes[j],
                   chi = 1. / 3. + f * f * (6. - 2. * fabs(f) + 6. * f * f) / 15.;
      const ghl_m1_rad_state state
            = { .E = W2 * (1. + 2. * v * f + v * v * chi),
                .F = { W2 * ((1. + v * v) * f + v * (1. + chi)) } };
      ghl_m1_closure closure;
      ghl_abort_if_error(ghl_m1_compute_closure_with_primitives(
            params, metric, &prims, &state, &closure));
      const double pressure = W2 * (chi + 2. * v * f + v * v);
      if(!closure.comoving_minerbo
         || !(fabs(closure.P[0][0] - pressure) <= 2.e-12 * state.E)
         || !(fabs(closure.P[1][1] - .5 * (1. - chi)) <= 2.e-12 * state.E)) {
        fail("boosted comoving Minerbo pressure");
      }

      ghl_m1_closure_decomposition_diagnostic diag;
      ghl_abort_if_error(ghl_m1_compute_closure_decomposition_diagnostic(
            params, metric, &prims, &state, &diag));
      if(!(fabs(diag.dthin_scalar * diag.Pthin_DD[0][0]
                + diag.dthick_scalar * diag.Pthick_DD[0][0] - pressure)
           <= 2.e-12 * state.E)) {
        fail("comoving Minerbo pressure decomposition");
      }
      if(fabs(f) < 1.) {
        double dP[4][3][3];
        if(!ghl_m1_closure_private_radiation_derivatives(
                 metric, &prims, &state, &closure, dP)) {
          fail("missing comoving pressure derivative");
        }
        else if(!(fabs(state.E * dP[0][0][0] + state.F[0] * dP[1][0][0] - pressure)
                  <= 1.e-11 * state.E)) {
          fail("comoving pressure derivative violates homogeneity");
        }
      }
    }
  }
}

static void check_comoving_minerbo(void) {
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  ghl_m1_parameters params;
  ghl_abort_if_error(ghl_m1_initialize(
        1.0e-8, 1.0e-12, 1.0e-12, 1.0e-6, 1.0e-8, 20, 1.0e-5, &params));
  params.epsilon_c = 0.;
  params.state_admission = ghl_m1_state_admission_positive;
  params.closure_root_max_iterations = 100;

  check_comoving_minerbo_boosts(&params, &metric);
  const ghl_primitive_quantities rest = { .u0 = 1. };
  const ghl_m1_rad_state vacuum = { 0 };
  ghl_m1_closure_decomposition_diagnostic diag;
  ghl_abort_if_error(ghl_m1_compute_closure_decomposition_diagnostic(
        &params, &metric, &rest, &vacuum, &diag));
  if(diag.Pthick_trace_over_3 != 0. || diag.Pthin_DD[0][0] != 0.) {
    fail("comoving vacuum pressure");
  }
  ghl_m1_closure closure;
  ghl_abort_if_error(ghl_m1_compute_closure_with_primitives(
        &params, &metric, &rest, &vacuum, &closure));
  if(closure.P[0][0] != 0 || closure.xi != 0) {
    fail("nonzero pressure or flux factor in vacuum");
  }

  // Strong counterflow resolves a smaller distance to streaming than 1-xi.
  const double v = 63. / 64.;
  const ghl_primitive_quantities fast
        = { .u0 = 1. / sqrt((1. - v) * (1. + v)), .vU = { v } };
  const ghl_m1_rad_state counterflow = { .E = 1., .F = { -.5, .01, 0. } };
  double dP[4][3][3];
  ghl_abort_if_error(ghl_m1_compute_closure_with_primitives(
        &params, &metric, &fast, &counterflow, &closure));
  if(!ghl_m1_closure_private_radiation_derivatives(
           &metric, &fast, &counterflow, &closure, dP)
     || fabs(dP[0][0][0] - .5 * dP[1][0][0] + .01 * dP[2][0][0] - closure.P[0][0])
              > 1.e-10) {
    fail("counterflow pressure derivative violates homogeneity");
  }

  // For an oblique pencil beam, Pxx = Fx^2/E. At the streaming
  // boundary an unavailable derivative must leave the output untouched.
  const double speed = 1023. / 1024., fx = -.125;
  const ghl_primitive_quantities oblique
        = { .u0 = 1. / sqrt((1. - speed) * (1. + speed)),
            .vU = { speed / 32., sqrt(1. - 1. / 1024.) * speed } };
  const ghl_m1_rad_state pencil = { .E = 1., .F = { fx, sqrt(1. - fx * fx) } };
  ghl_m1_closure pencil_closure;
  ghl_abort_if_error(ghl_m1_compute_closure_with_primitives(
        &params, &metric, &oblique, &pencil, &pencil_closure));
  if(!(fabs(pencil_closure.P[0][0] - fx * fx) <= 64 * DBL_EPSILON)) {
    fail("oblique comoving beam pressure");
  }
  dP[0][0][0] = -17.;
  if(ghl_m1_closure_private_radiation_derivatives(
           &metric, &oblique, &pencil, &pencil_closure, dP)) {
    const double pressure = dP[0][0][0] + fx * dP[1][0][0] + pencil.F[1] * dP[2][0][0];
    if(!(fabs(pressure - fx * fx) <= 1.e-10)) {
      fail("oblique beam derivative violates homogeneity");
    }
  }
  else if(dP[0][0][0] != -17.) {
    fail("unavailable oblique beam derivative changed output");
  }

  // Near the boosted isotropic state the first Newton proposal leaves the
  // bracket. Check the converged root against the rest-frame closure law.
  const ghl_m1_rad_state nearly_thick = { .E = 1., .F = { 19. / 32. } };
  const ghl_primitive_quantities drifting = { .u0 = 2. / sqrt(3.), .vU = { .5 } };
  ghl_m1_closure thick;
  ghl_abort_if_error(ghl_m1_compute_closure_with_primitives(
        &params, &metric, &drifting, &nearly_thick, &thick));
  const double energy = 1. - nearly_thick.F[0] + .25 * thick.P[0][0];
  const double flux = 1.25 * nearly_thick.F[0] - .5 * (1. + thick.P[0][0]);
  const double pressure = thick.P[0][0] - nearly_thick.F[0] + .25;
  const double x = fabs(flux) / energy;
  const double chi = 1. / 3. + x * x * (6. - 2. * x + 6. * x * x) / 15.;
  if(fabs(thick.xi - x) > 2.e-14 || fabs(pressure / energy - chi) > 2.e-14) {
    fail("comoving root near boosted isotropy");
  }
  // A beam a few ulps above streaming is admitted at xi=1. Its residual
  // is nonzero, so a tighter residual tolerance must reject the same state.
  const ghl_m1_rad_state near_beam = { .E = 1., .F = { 1. + 8 * DBL_EPSILON } };
  const ghl_primitive_quantities moving = { .u0 = 1. / sqrt(.84), .vU = { .4 } };
  ghl_m1_closure endpoint;
  ghl_abort_if_error(ghl_m1_compute_closure_with_primitives(
        &params, &metric, &moving, &near_beam, &endpoint));
  if(endpoint.xi != 1. || !(endpoint.root_residual > 0.)
     || fabs(endpoint.P[0][0] - 1.) > 64 * DBL_EPSILON) {
    fail("comoving closure at the streaming endpoint");
  }
  ghl_m1_parameters strict = params;
  strict.closure_root_residual_tolerance = .5 * endpoint.root_residual;
  if(ghl_m1_compute_closure_with_primitives(
           &strict, &metric, &moving, &near_beam, &endpoint)
     != ghl_error_m1_closure_residual_too_large) {
    fail("comoving closure ignored the residual tolerance");
  }
  // At sub-ulp tolerance the counterstreaming beam root may stall. The
  // accepted pressure is E; a failed solve must preserve the caller's output.
  const ghl_m1_rad_state beam = { .E = 1., .F = { -1. } };
  strict = params;
  strict.closure_root_tolerance = DBL_EPSILON / 4.;
  endpoint.P[0][0] = -1.;
  const ghl_error_codes_t beam_error = ghl_m1_compute_closure_with_primitives(
        &strict, &metric, &drifting, &beam, &endpoint);
  if(beam_error == ghl_success) {
    if(!(fabs(endpoint.P[0][0] - beam.E) <= 8 * DBL_EPSILON)) {
      fail("comoving counterstreaming beam pressure");
    }
  }
  else if(
        beam_error != ghl_error_m1_closure_residual_too_large
        || endpoint.P[0][0] != -1.) {
    fail("unresolved counterstreaming beam changed pressure");
  }
  // At this boost the admitted near-beam has E - F.v = 0 in binary64.
  const double aligned_v = 1. / near_beam.F[0];
  const ghl_primitive_quantities aligned
        = { .u0 = 1. / sqrt((1. - aligned_v) * (1. + aligned_v)), .vU = { aligned_v } };
  if(ghl_m1_compute_closure_with_primitives(
           &params, &metric, &aligned, &near_beam, &endpoint)
     != ghl_error_m1_invalid_state) {
    fail("comoving closure accepted a singular beam boost");
  }
  const ghl_primitive_quantities invalid_fluid = { .vU = { NAN } };
  if(ghl_m1_closure_private_radiation_derivatives(
           &metric, &invalid_fluid, &counterflow, &closure, dP)
     || ghl_m1_compute_closure_with_primitives(
              &params, &metric, &invalid_fluid, &counterflow, &closure)
              != ghl_error_m1_invalid_state) {
    fail("comoving closure accepted a nonfinite velocity");
  }
  ghl_m1_parameters limited = params;
  limited.closure_root_max_iterations = 1;
  if(ghl_m1_compute_closure_with_primitives(
           &limited, &metric, &fast, &counterflow, &closure)
     != ghl_error_m1_closure_residual_too_large) {
    fail("comoving closure accepted an unconverged root");
  }
  // An inconsistent flux-factor estimate can exhaust or leave the derivative
  // refinement bracket. Both failures must request numerical derivatives.
  const struct {
    double speed, fx, fy, xi;
  } inconsistent[] = { { 63. / 64., -.875, 0., 0. }, { .5, 47. / 16., 4., .875 } };
  for(size_t i = 0; i < sizeof inconsistent / sizeof *inconsistent; ++i) {
    const double v = inconsistent[i].speed;
    const ghl_primitive_quantities fluid
          = { .u0 = 1. / sqrt((1. - v) * (1. + v)), .vU = { v } };
    const ghl_m1_rad_state moments
          = { .E = 1., .F = { inconsistent[i].fx, inconsistent[i].fy } };
    ghl_m1_closure stale = pencil_closure;
    stale.xi = inconsistent[i].xi;
    dP[0][0][0] = -17.;
    if(ghl_m1_closure_private_radiation_derivatives(
             &metric, &fluid, &moments, &stale, dP)
       || dP[0][0][0] != -17.) {
      fail("inconsistent comoving derivative published a result");
    }
  }
  // A finite P^yy can have an unrepresentable derivative with respect to F_y.
  ghl_initialize_metric(1., 0., 0., 0., 1., 0., 0., 0x1p-700, 0., 1., &metric);
  const ghl_m1_rad_state narrow = { .E = 1., .F = { 0., .8 * 0x1p-350, 0. } };
  ghl_abort_if_error(ghl_m1_compute_closure_with_primitives(
        &params, &metric, &rest, &narrow, &closure));
  if(ghl_m1_closure_private_radiation_derivatives(
           &metric, &rest, &narrow, &closure, dP)) {
    fail("unrepresentable comoving derivative accepted");
  }

  // Inconsistent metric tensors give the isotropic pressure the wrong trace.
  m1_setup_flat_metric(&metric);
  metric.gammaUU[1][1] = 2.;
  const ghl_m1_rad_state isotropic = { .E = 1. };
  if(ghl_m1_compute_closure_with_primitives(
           &params, &metric, &rest, &isotropic, &closure)
     != ghl_error_m1_invalid_state) {
    fail("comoving pressure with invalid trace accepted");
  }

  // An off-diagonal inverse metric can preserve the trace but give the
  // isotropic pressure a negative eigenvalue.
  m1_setup_flat_metric(&metric);
  metric.gammaUU[0][1] = metric.gammaUU[1][0] = 2.;
  if(ghl_m1_compute_closure_with_primitives(
           &params, &metric, &rest, &isotropic, &closure)
     != ghl_error_m1_invalid_state) {
    fail("comoving pressure with negative covariance accepted");
  }
}

int main(void) {
  check_comoving_minerbo();
  check_nearly_streaming_aligned_boost();
  check_cached_boost();
  check_boosted_pressure_limits();
  check_minerbo_proposals();
  check_comoving_root_step();
  check_prepared_roots();
  check_private_comoving_invariant();
  check_fallback_covariance_rejection();
  check_private_fallback_invariants();
  check_private_eulerian_pressure_construction();
  check_private_root_driver();
  check_trace_failure_on_each_axis();
  check_large_energy_failure_paths();
  check_workspace_failure_paths();
  check_decomposition_trace_overflow();
  check_both_closure_endpoints();
  check_boosted_isotropic_endpoint();
  check_near_isotropic_endpoint_gate();
  check_large_energy_scaling();
  check_sub_ulp_root_tolerance_converges();
  check_subnormal_flux_derivative();
  check_derivative_fallbacks();
  check_derivative_energy_range();
  check_psd_fallback_publishes_symmetric_tensors();
  // The fallback's invariant H^2/J^2 must survive both square-range limits.
  check_zero_flux_fallback(1.0);
  check_zero_flux_fallback(0x1p520);
  check_zero_flux_fallback(0x1p-520);
  check_psd_regime_boundary();

  if(failures != 0) {
    fprintf(stderr, "unit_test_m1_closure_fallback: %d check(s) failed\n", failures);
    return 1;
  }

  ghl_info(
        "unit_test_m1_closure_fallback: admissibility fallback symmetry, "
        "accounting, and regime checks passed\n");
  return 0;
}
