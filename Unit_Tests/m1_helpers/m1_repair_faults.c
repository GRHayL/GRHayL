#if defined(__linux__)
#define _GNU_SOURCE
#include "ghl_m1_transport.h"
#include "m1_error_checks.h"
#include "m1_neutrino_helpers.h"
#include <float.h>
#include <string.h>

// Interpose the norm ratio to exercise failures after the repair step.
#include <dlfcn.h>

typedef struct {
  int calls;
  int fail_on_call;
  double return_value;
  ghl_error_codes_t return_code;
} scripted_finish_context;

static scripted_finish_context m1_finish_script = { 0, -1, 0.0, ghl_success };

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
      fail_test("RTLD_NEXT could not resolve ghl_m1_finish_scaled_norm_ratio");
    }
  }
  const int call = m1_finish_script.calls++;
  // Simulate a rescale landing one ulp outside the strict cone.
  if(call == 1 && m1_finish_script.fail_on_call == 2) {
    *ratio = m1_finish_script.return_value;
    return ghl_success;
  }
  if(call == m1_finish_script.fail_on_call) {
    *ratio = m1_finish_script.return_value;
    return m1_finish_script.return_code;
  }
  return ghl_m1_real_finish_scaled_norm_ratio(
        x_scale, A_scale, denom, scaled_norm, ratio);
}
/*
 * A nonfinite scalar retry must not replace the finite original flux
 * or apply the retry's reduced volume to it. Interpose only on the
 * requested scaled number jump and delegate every other component.
 */
static double failing_retry_speed;
static bool retry_failed;

double ghl_rusanov_candidate_finite(
      double left,
      double right,
      double fL,
      double fR,
      double speed) {
  if(failing_retry_speed > 0 && speed == failing_retry_speed && left == 0
     && right == DBL_MIN && fL == 0 && fR == 0) {
    retry_failed = true;
    return INFINITY;
  }
  typedef double (*candidate_fn)(double, double, double, double, double);
  candidate_fn candidate
        = (candidate_fn)dlsym(RTLD_NEXT, "ghl_rusanov_candidate_finite");
  if(candidate == NULL) {
    fail_test("could not resolve scalar Rusanov kernel");
  }
  return candidate(left, right, fL, fR, speed);
}

void check_failed_number_flux_retry(void) {
  ghl_m1_parameters params;
  ghl_abort_if_error(
        ghl_m1_initialize(0.5, 1.e-12, 1, 1.e-6, 1.e-10, 100, 1.e-10, &params));
  ghl_metric_quantities metric;
  ghl_initialize_metric(1, 0, 0, 0, 16, 0, 0, 1, 0, 1, &metric);
  const ghl_m1_neutrino_parameters nu = { 0 };
  const ghl_m1_neutrino_state left = { .E = 1 }, right = { .E = 1, .N = DBL_MIN };
  const ghl_m1_closure closure = { .chi = 1, .P = { { 0.0625 } } };
  const double zero[3] = { 0 };
  double N, E, F[3];
  // Speed 1/2 gives -DBL_MIN/4 before multiplication by volume four.
  failing_retry_speed = 2;
  const ghl_error_codes_t error = ghl_m1_compute_neutrino_rusanov_flux(
        &params, &nu, &metric, ghl_m1_dirn0, &left, &right, &closure, &closure, zero,
        zero, zero, zero, 0.5, &N, &E, F);
  failing_retry_speed = 0;
  if(error != ghl_success || !retry_failed || N != -DBL_MIN || E != 0 || F[0] != 4) {
    fail_test("failed scalar retry corrupted densitized flux");
  }
}

void check_repair_post_ratio_contract(void) {
  ghl_m1_parameters params;
  require_error_code(
        ghl_m1_initialize(0.5, 1.0e-12, 1.0, 1.0e-6, 1.0e-10, 100, 1.0e-10, &params),
        ghl_success, "post-ratio parameters rejected");
  ghl_metric_quantities metric;
  m1_setup_flat_metric(&metric);
  const double permitted_flux_factor = sqrt(1.0 - params.epsilon_c);
  const double focus = nextafter(permitted_flux_factor, DBL_MAX);

  /*
   * The first norm evaluation places the flux factor strictly above the
   * permitted boundary, so the repair rescales and evaluates the norm
   * again. Scripting the second evaluation to reject exercises the
   * error the library returns in that case.
   */
  m1_finish_script
        = (scripted_finish_context){ .calls = 0,
                                     .fail_on_call = 1,
                                     .return_value = NAN,
                                     .return_code = ghl_error_m1_invalid_state };
  ghl_m1_rad_state state = { .E = 1.0, .F = { focus, 0.0, 0.0 } };
  const ghl_m1_rad_state original = state;
  require_error_code(
        ghl_m1_realizability_repair(&params, &metric, &state),
        ghl_error_m1_invalid_state, "repair did not propagate a post-ratio rejection");
  if(memcmp(&state, &original, sizeof(state)) != 0) {
    fail_test("post-ratio rejection changed the published state");
  }
  if(m1_finish_script.calls != 2) {
    fail_test("repair skipped a scaled-norm evaluation");
  }

  // A finite post-repair ratio strictly above the rounding allowance
  // signals an invalid state and leaves the input unchanged.
  m1_finish_script
        = (scripted_finish_context){ .calls = 0,
                                     .fail_on_call = 1,
                                     .return_value = 2.0 * permitted_flux_factor,
                                     .return_code = ghl_success };
  state = original;
  require_error_code(
        ghl_m1_realizability_repair(&params, &metric, &state),
        ghl_error_m1_invalid_state, "repair accepted a post-ratio above the allowance");
  if(memcmp(&state, &original, sizeof(state)) != 0) {
    fail_test("post-ratio cone rejection changed the published state");
  }
  if(m1_finish_script.calls != 2) {
    fail_test("cone rejection did not reach the second norm evaluation");
  }
  for(int i = 0; i < 2; ++i) {
    m1_finish_script
          = (scripted_finish_context){ .fail_on_call = 2,
                                       .return_value = focus,
                                       .return_code
                                       = i ? ghl_success : ghl_error_m1_invalid_state };
    state = original;
    require_error_code(
          ghl_m1_realizability_repair(&params, &metric, &state),
          ghl_error_m1_invalid_state,
          "repair published an unverified inward adjustment");
    if(m1_finish_script.calls != 3 || memcmp(&state, &original, sizeof state)) {
      fail_test("failed inward adjustment changed state or skipped verification");
    }
  }
  // At the rounded cone boundary the direct hypot comparison passes.
  // Failure of the strict ratio check must still reject the anchor.
  const double flux[3] = { permitted_flux_factor };
  m1_finish_script
        = (scripted_finish_context){ .fail_on_call = 0,
                                     .return_code = ghl_error_m1_invalid_state };
  double theta = -1;
  require_error_code(
        ghl_m1_transport_cone_blend_factor(&params, NULL, 0, 1, flux, 1, flux, &theta),
        ghl_error_m1_implicit_admissibility, "limiter admitted an unverified anchor");
  if(theta != -1 || m1_finish_script.calls != 1) {
    fail_test("invalid cone evaluation");
  }
  // A zero norm cannot define a pencil direction.
  m1_finish_script = (scripted_finish_context){ .fail_on_call = 0 };
  double speed;
  ghl_abort_if_error(ghl_m1_compute_thin_limit_characteristic_speed(
        &metric, &original, ghl_m1_dirn1, &speed));
  if(speed != 1) {
    fail_test("degenerate norm did not retain light speed");
  }
  m1_finish_script = (scripted_finish_context){ .calls = 0, .fail_on_call = -1 };
}
#endif /* __linux__ */
