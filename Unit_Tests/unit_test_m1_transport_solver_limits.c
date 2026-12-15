#include "ghl_m1_dense_solver.h"
#include "ghl_m1_transport.h"

#include <fenv.h>
#include <float.h>
#include <math.h>
#include <string.h>

#define CHECK(expr)                                \
  do {                                             \
    if(!(expr))                                    \
      ghl_error("Line %d: %s\n", __LINE__, #expr); \
  } while(0)

static void check_cone_limits(void) {
  const ghl_m1_parameters params = { .epsilon_c = 0. };
  const double zero[3] = { 0. }, beam[3] = { 2., 0., 0. };
  ghl_metric_quantities metric;
  ghl_initialize_metric(1., 0., 0., 0., 1., 0., 0., 1., 0., 1., &metric);
  double theta, norm;
  for(int scale = 1; scale <= 2; ++scale) {
    metric.gammaUU[0][0] = scale * scale;
    ghl_abort_if_error(ghl_m1_compute_covariant_flux_norm(&metric, beam, &norm));
    CHECK(norm == 2. * scale);
    /* Constant E = 1, with flux theta times the candidate flux. */
    ghl_abort_if_error(ghl_m1_transport_cone_blend_factor(
          &params, &metric, 0., 1., zero, 1., beam, &theta));
    CHECK(theta == 1. / norm);
    ghl_abort_if_error(ghl_m1_transport_cone_blend_factor(
          &params, &metric, 0., 1., zero, norm, beam, &theta));
    CHECK(theta == 1.);
  }
  /* The floor, rather than the flux, limits the 3 -> 1 energy update. */
  ghl_abort_if_error(ghl_m1_transport_cone_blend_factor(
        &params, NULL, 2., 3., zero, 1., zero, &theta));
  CHECK(fabs(theta - .5) <= DBL_EPSILON);
  /* The energy difference overflows, but its convex combination has a
   * finite zero at the midpoint. */
  ghl_abort_if_error(ghl_m1_transport_cone_blend_factor(
        &params, NULL, 0., DBL_MAX, zero, -DBL_MAX, zero, &theta));
  CHECK(theta == nextafter(.5, 0.));

  /* An overflowing flux difference selects the weighted update. Upward
   * rounding can overflow trial energy even when the endpoint energies fit.
   * The search must retain an admissible fraction. */
  const double opposing[3] = { -.75 * DBL_MAX }, streaming[3] = { DBL_MAX };
  const ghl_m1_parameters strict_cone = { .epsilon_c = .25 };
  const int rounding = fegetround();
  CHECK(fesetround(FE_UPWARD) == 0);
  const ghl_error_codes_t rounded = ghl_m1_transport_cone_blend_factor(
        &strict_cone, NULL, 0., DBL_MAX, opposing, DBL_MAX, streaming, &theta);
  CHECK(fesetround(rounding) == 0);
  CHECK(rounded == ghl_success && theta >= .5 && theta < 1.);

  for(int i = 0; i < 3; ++i) {
    double low[3] = { 0. }, candidate[3] = { 0. };
    low[i] = DBL_MAX;
    candidate[i] = -DBL_MAX;
    /* |1 - 2 theta| <= 1 - theta gives theta <= 2/3. */
    ghl_abort_if_error(ghl_m1_transport_cone_blend_factor(
          &params, NULL, 0., DBL_MAX, low, 0., candidate, &theta));
    CHECK(fabs(theta - 2. / 3.) <= DBL_EPSILON);
    theta = -1.;
    low[i] = NAN;
    CHECK(ghl_m1_transport_cone_blend_factor(
                &params, NULL, 0., 1., low, 1., zero, &theta)
          == ghl_error_m1_invalid_state);
    CHECK(ghl_m1_transport_cone_blend_factor(
                &params, NULL, 0., 1., zero, 1., low, &theta)
          == ghl_error_m1_invalid_state);
    CHECK(theta == -1.);
  }

  theta = -1.;
  CHECK(ghl_m1_transport_cone_blend_factor(&params, NULL, 0., 0., zero, 1., zero, &theta)
        == ghl_error_m1_implicit_admissibility);
  CHECK(ghl_m1_transport_cone_blend_factor(
              &params, NULL, -1., 1., zero, 1., zero, &theta)
        == ghl_error_m1_invalid_E_floor);
  const ghl_m1_parameters invalid = { .epsilon_c = 1. };
  CHECK(ghl_m1_transport_cone_blend_factor(
              &invalid, NULL, 0., 1., zero, 1., zero, &theta)
        == ghl_error_m1_invalid_epsilon_c);
  const double invalid_epsilon[] = { NAN, -.25 };
  for(size_t i = 0; i < sizeof invalid_epsilon / sizeof invalid_epsilon[0]; ++i) {
    const ghl_m1_parameters bad = { .epsilon_c = invalid_epsilon[i] };
    CHECK(ghl_m1_transport_cone_blend_factor(&bad, NULL, 0., 1., zero, 1., zero, &theta)
          == ghl_error_m1_invalid_epsilon_c);
  }
  CHECK(ghl_m1_transport_cone_blend_factor(
              &params, NULL, NAN, 1., zero, 1., zero, &theta)
        == ghl_error_m1_invalid_E_floor);
  CHECK(ghl_m1_transport_cone_blend_factor(
              &params, NULL, 0., NAN, zero, 1., zero, &theta)
        == ghl_error_m1_invalid_state);
  CHECK(ghl_m1_transport_cone_blend_factor(
              &params, NULL, 0., 1., zero, INFINITY, zero, &theta)
        == ghl_error_m1_invalid_state);
  for(int missing = 0; missing < 4; ++missing) {
    CHECK(ghl_m1_transport_cone_blend_factor(
                missing == 0 ? NULL : &params, NULL, 0., 1., missing == 1 ? NULL : zero,
                1., missing == 2 ? NULL : beam, missing == 3 ? NULL : &theta)
          == ghl_error_m1_null_pointer);
  }
  CHECK(theta == -1.);
  norm = -1.;
  for(int axis = 0; axis < 3; ++axis) {
    double bad[3] = { 0. };
    bad[axis] = NAN;
    CHECK(ghl_m1_compute_covariant_flux_norm(&metric, bad, &norm)
          == ghl_error_m1_invalid_state);
  }
  CHECK(norm == -1.);

  const double large[3] = { DBL_MAX, DBL_MAX, 0. };
  for(int scale = 1; scale <= 2; ++scale) {
    metric.gammaUU[0][0] = scale;
    CHECK(ghl_m1_compute_covariant_flux_norm(&metric, large, &norm)
          == ghl_error_m1_invalid_state);
    /* The whole candidate has an overflowing norm. Scaling its flux by
     * theta makes it admissible at theta = 1/sqrt(gamma^xx + 1). */
    ghl_abort_if_error(ghl_m1_transport_cone_blend_factor(
          &params, &metric, 0., DBL_MAX, zero, DBL_MAX, large, &theta));
    CHECK(fabs(theta - 1. / sqrt(scale + 1.)) <= 2. * DBL_EPSILON);
  }
  const ghl_metric_quantities invalid_metrics[]
        = { { 0 },
            { .gammaUU = { { NAN } } },
            { .gammaUU = { { 1., .25 }, { 0., 1. }, { 0., 0., 1. } } },
            { .gammaUU = { { 1. }, { 0., -1. }, { 0., 0., 1. } } } };
  for(size_t i = 0; i < sizeof invalid_metrics / sizeof invalid_metrics[0]; ++i) {
    CHECK(ghl_m1_compute_covariant_flux_norm(&invalid_metrics[i], zero, &norm)
          == ghl_error_m1_invalid_metric);
    CHECK(ghl_m1_transport_cone_blend_factor(
                &params, &invalid_metrics[i], 0., 1., zero, 1., beam, &theta)
          == ghl_error_m1_invalid_metric);
  }
}

/* Model a face on which the first species sets the flux limit. */
typedef struct {
  double limit, failed_at;
  ghl_error_codes_t expected;
} face_case;

static int admissible_face(const double theta[3], void *context) {
  const face_case *face = context;
  return theta[0] == face->failed_at ? -1 : theta[0] <= face->limit;
}

typedef struct {
  bool accepted_limit;
  int recheck_status;
} face_recheck;

static int recheck_face(const double theta[3], void *context) {
  face_recheck *probe = context;
  if(theta[0] != .25) {
    return theta[0] < .25;
  }
  if(probe->accepted_limit) {
    return probe->recheck_status;
  }
  probe->accepted_limit = true;
  return 1;
}

static void check_face_limits(void) {
  face_case cases[] = { { 1., NAN, ghl_success },
                        { .25, NAN, ghl_success },
                        { 0., NAN, ghl_success },
                        { -1., NAN, ghl_error_m1_implicit_admissibility },
                        { .25, 1., ghl_error_m1_microphysics_failure },
                        { .25, 0., ghl_error_m1_microphysics_failure },
                        { .25, .5, ghl_error_m1_microphysics_failure } };
  for(size_t i = 0; i < sizeof cases / sizeof cases[0]; ++i) {
    double theta[3] = { 1., .5, .25 }, factor = -1.;
    size_t probes;
    const ghl_error_codes_t error = ghl_m1_transport_retained_actual_face_factor(
          theta, admissible_face, &cases[i], &probes, &factor);
    CHECK(probes > 0 && error == cases[i].expected);
    if(error == ghl_success) {
      const double limit = cases[i].limit;
      CHECK(factor == limit && theta[0] == limit && theta[1] == .5 * limit
            && theta[2] == .25 * limit);
    }
    else {
      CHECK(theta[0] == 1. && theta[1] == .5 && theta[2] == .25 && factor == -1.);
    }
  }
  const double invalid[] = { NAN, -.25, 1.25 };
  for(size_t i = 0; i < sizeof invalid / sizeof invalid[0]; ++i) {
    double theta[3] = { 1., invalid[i], .25 }, factor = -1.;
    size_t probes = 1;
    CHECK(ghl_m1_transport_retained_actual_face_factor(
                theta, admissible_face, &cases[0], &probes, &factor)
          == ghl_error_m1_invalid_state);
    CHECK(probes == 0 && factor == -1.);
  }
  for(int missing = 0; missing < 4; ++missing) {
    double theta[3] = { 1., .5, .25 }, factor = -1.;
    size_t probes = 1;
    CHECK(ghl_m1_transport_retained_actual_face_factor(
                missing == 0 ? NULL : theta, missing == 1 ? NULL : admissible_face,
                &cases[0], missing == 2 ? NULL : &probes, missing == 3 ? NULL : &factor)
          == ghl_error_m1_null_pointer);
    CHECK(probes == 1 && factor == -1.);
  }
  /* A previously accepted trial can fail when the host re-evaluates the
   * actual retained face. Neither failure mode may commit the trial. */
  for(int status = -1; status <= 0; ++status) {
    face_recheck probe = { .recheck_status = status };
    double theta[3] = { 1., .5, .25 }, factor = -1.;
    size_t probes = 0;
    const ghl_error_codes_t expected = status < 0 ? ghl_error_m1_microphysics_failure
                                                  : ghl_error_m1_implicit_admissibility;
    CHECK(ghl_m1_transport_retained_actual_face_factor(
                theta, recheck_face, &probe, &probes, &factor)
          == expected);
    CHECK(probe.accepted_limit && probes > 0);
    CHECK(theta[0] == 1. && theta[1] == .5 && theta[2] == .25 && factor == -1.);
  }
}

static void check_dense_input_limits(void) {
  double a = 1., b = 2., x = -1.;
  size_t pivot = 0;
  const double scale = 1.;
  for(int missing = 0; missing < 5; ++missing) {
    const size_t n = missing == 0 ? 0 : 1;
    double *matrix = missing == 1 ? NULL : &a;
    double *rhs = missing == 2 ? NULL : &b;
    double *out = missing == 3 ? NULL : &x;
    if(missing < 4) {
      CHECK(!ghl_m1_dense_linear_solve(n, matrix, rhs, out));
    }
    CHECK(!ghl_m1_dense_linear_solve_equilibrated(
          n, matrix, rhs, out, missing == 4 ? NULL : &scale));
    if(missing < 3) {
      CHECK(!ghl_m1_dense_lu_factor(n, matrix, missing == 2 ? NULL : &pivot));
    }
    if(missing < 4) {
      CHECK(!ghl_m1_dense_lu_solve(n, matrix, missing == 3 ? NULL : &pivot, rhs));
    }
    CHECK(a == 1. && b == 2. && x == -1. && pivot == 0);
  }
  double nonfinite[2][2] = { { 1., 0. }, { NAN, 1. } };
  size_t pivots[2];
  CHECK(!ghl_m1_dense_lu_factor(2, nonfinite, pivots));
}

static void check_dense_solves(void) {
  const double matrix[2][2] = { { 0., 2. }, { 4., 1. } };
  double a[2][2], rhs[2] = { 4., 6. }, x[2];
  size_t pivot[2];
  memcpy(a, matrix, sizeof a);
  CHECK(ghl_m1_dense_lu_factor(2, a, pivot));
  CHECK(ghl_m1_dense_lu_solve(2, a, pivot, rhs) && rhs[0] == 1. && rhs[1] == 2.);
  double second[2] = { -2., 7. };
  CHECK(ghl_m1_dense_lu_solve(2, a, pivot, second) && second[0] == 2.
        && second[1] == -1.);
  pivot[1] = 2;
  CHECK(!ghl_m1_dense_lu_solve(2, a, pivot, second));

  memcpy(a, matrix, sizeof a);
  const double scales[2] = { .5, 4. };
  double b[2] = { 4., 6. };
  CHECK(ghl_m1_dense_linear_solve_equilibrated(2, a, b, x, scales) && x[0] == 1.
        && x[1] == 2.);
  const double bad_scale[] = { 0., -1., NAN, INFINITY };
  for(size_t i = 0; i < sizeof bad_scale / sizeof bad_scale[0]; ++i) {
    CHECK(!ghl_m1_dense_linear_solve_equilibrated(1, a, b, x, &bad_scale[i]));
  }
  double singular[2][2] = { { 1., 2. }, { 2., 4. } };
  CHECK(!ghl_m1_dense_linear_solve_equilibrated(2, singular, b, x, scales));
  double tiny = 2. * DBL_MIN, large = DBL_MAX;
  CHECK(!ghl_m1_dense_linear_solve(1, &tiny, &large, x));
  double pivot_inf = INFINITY;
  CHECK(!ghl_m1_dense_lu_factor(1, &pivot_inf, pivot));

  /* The off-diagonal update is below one ulp of the receiving row.
   * Scaling up the entire RHS to retain it would overflow. */
  double triangular[2][2] = { { 1., 1e-300 }, { 0., 1. } };
  double wide_rhs[2] = { 1e300, 1e-100 };
  const double identity[2] = { 1., 1. };
  CHECK(ghl_m1_dense_linear_solve_equilibrated(2, triangular, wide_rhs, x, identity));
  CHECK(x[0] == 1e300 && x[1] == 1e-100);

  /* Both systems have finite inputs. Scaling overflows first the RHS,
   * then the off-diagonal coefficient when the RHS is zero. */
  const double units[2] = { .25, 1. };
  double large_rhs[2] = { DBL_MAX, 0. }, zero_rhs[2] = { 0. };
  double coupled[2][2] = { { 1., DBL_MAX }, { 0., 1. } };
  CHECK(!ghl_m1_dense_linear_solve_equilibrated(2, coupled, large_rhs, x, units));
  CHECK(!ghl_m1_dense_linear_solve_equilibrated(2, coupled, zero_rhs, x, units));
  /* The equilibrated solution fits, but restoring physical units overflows. */
  double half = .5, large_value = DBL_MAX;
  const double unit = 2.;
  CHECK(!ghl_m1_dense_linear_solve_equilibrated(1, &half, &large_value, x, &unit));
}

static void check_thick_dissipation(void) {
  ghl_m1_parameters params;
  ghl_abort_if_error(ghl_m1_initialize(1e-12, 1e-100, 1e-8, 1e-6, 1e-12, 20, 1e-10, &params));
  ghl_metric_quantities metric;
  ghl_initialize_metric(1, 0, 0, 0, 1, 0, 0, 1, 0, 1, &metric);
  const double state[4][5] = {
    { 1e200, 1e200 }, { 1e200, 1e200 }, { 3e200, 3e200 }, { 3e200, 3e200 }
  };
  const double left[5] = { 0, 0, 1e200 / 3 }, right[5] = { 0, 0, 1e200 };
  double flux[5];
  ghl_m1_four_point_transport_diagnostics diag;
  ghl_abort_if_error(ghl_m1_compute_neutrino_four_point_transport_flux(
        &params, &metric, state, left, right, 1, 1, 1e170, 1e170, flux, &diag));
  CHECK(fabs(flux[0] / 1e-140 + 1.) < 1e-14 && flux[0] == flux[1]);
}

int main(void) {
  check_thick_dissipation();
  check_cone_limits();
  check_face_limits();
  check_dense_input_limits();
  check_dense_solves();
  return 0;
}
