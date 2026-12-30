#include "ghl_m1_axial.h"
#include "ghl_m1_dense_solver.h"
#include "ghl_m1_transport.h"
#include "m1_test_utils.h"

#include <fenv.h>
#include <float.h>
#include <math.h>
#include <string.h>

#define CHECK(condition) M1_TEST_CHECK(condition)

static void check_axial_flux(void) {
  const double epsilon = 1.e-12;
  ghl_m1_axial_split flux;
  double state[5] = { 0. };
  CHECK(ghl_m1_axial_flux(state, epsilon, &flux));
  CHECK(flux.pos[1] == 0. && flux.neg[1] == 0. && flux.transverse == 0.);

  // At rest the pressure is isotropic. A beam travels in just one direction.
  state[0] = 2.;
  state[1] = 3.;
  CHECK(ghl_m1_axial_flux(state, epsilon, &flux));
  CHECK(flux.transverse == 1. && flux.pos[4] == .5 && flux.neg[4] == .5);
  for(int sign = -1; sign <= 1; sign += 2) {
    state[4] = sign * state[1];
    CHECK(ghl_m1_axial_flux(state, epsilon, &flux));
    CHECK(flux.transverse == 0.);
    for(int i = 0; i < 5; ++i) {
      CHECK(flux.pos[i] - flux.neg[i] == state[i]);
      CHECK(flux.pos[i] + flux.neg[i] == sign * state[i]);
    }
  }

  // Supply the invalid arguments at runtime even when the compiler inlines the flux.
  const double *volatile missing = NULL;
  ghl_m1_axial_split *volatile no_flux = NULL;
  const volatile double lower = 0., upper = 1.;
  CHECK(!ghl_m1_axial_flux(missing, epsilon, &flux));
  CHECK(!ghl_m1_axial_flux(state, epsilon, no_flux));
  CHECK(!ghl_m1_axial_valid(state, lower));
  CHECK(!ghl_m1_axial_valid(state, upper));
  static const double invalid[][5] = { { NAN },
                                       { -1 },
                                       { 0, NAN },
                                       { 0, -1 },
                                       { 0, 0, 1 },
                                       { 0, 0, 0, 1 },
                                       { 0, 0, 0, 0, NAN },
                                       { 1 },
                                       { 0, 0, 0, 0, 1 },
                                       { 1, 1, 0, 0, 2 },
                                       { 1, 1, 0, 0, 1. - DBL_EPSILON } };
  for(size_t i = 0; i < sizeof(invalid) / sizeof(invalid[0]); ++i) {
    CHECK(!ghl_m1_axial_flux(invalid[i], epsilon, &flux));
  }
  CHECK(flux.pos[1] == state[1]);
#if LDBL_MANT_DIG > DBL_MANT_DIG
  // The nearest double to sqrt(1/2) lies just outside the cone.
  const double rounded[5] = { 1., 1., 0., 0., sqrt(.5) };
  CHECK(!ghl_m1_axial_valid(rounded, .5));
#endif
}

static void check_axial_sweep(void) {
  double u[7][2] = { { 0 } }, delta[2];
  static const double invalid[][2] = {
    { NAN, 1 },           { 1, NAN },           { -1, 1 }, { 1, -1 }, { 0, 1 },
#if LDBL_MAX_EXP == DBL_MAX_EXP
    { DBL_MIN, DBL_MAX }, { DBL_MAX, DBL_MIN },
#endif
  };
  for(size_t i = 0; i < sizeof(invalid) / sizeof(invalid[0]); ++i) {
    memcpy(u[3], invalid[i], sizeof u[3]);
    CHECK(!ghl_m1_axial_swept_correction(u, .5, delta));
  }

  // Integrating a linear profile over the right half adds one eighth of its slope.
  for(int slope = -1; slope <= 1; ++slope) {
    for(int j = 0; j < 7; ++j) {
      u[j][0] = 4. + slope * (j - 3);
      u[j][1] = j + 2.;
    }
    CHECK(ghl_m1_axial_swept_correction(u, .5, delta));
    CHECK(fabs(delta[0] - slope * .125) < DBL_EPSILON
          && fabs(delta[1] - .125) < DBL_EPSILON);
  }

#if LDBL_MAX_EXP == DBL_MAX_EXP
  // A distant large energy overflows the weighted sum on a rising stencil.
  u[0][1] = DBL_MAX;
  CHECK(!ghl_m1_axial_swept_correction(u, .5, delta));
#endif

  // A cut at the midpoint leaves only the right state in the swept half.
  const double step[7][2]
        = { { 1, 2 }, { 1, 2 }, { 1, 2 }, { 2, 4 }, { 3, 6 }, { 3, 6 }, { 3, 6 } };
  CHECK(ghl_m1_axial_swept_correction(step, .5, delta));
  CHECK(delta[0] == .5 && delta[1] == 1.);
  const double (*volatile missing)[2] = NULL;
  double *volatile no_delta = NULL;
  const volatile double below = -.5, above = 1.5;
  CHECK(!ghl_m1_axial_swept_correction(missing, .5, delta));
  CHECK(!ghl_m1_axial_swept_correction(step, .5, no_delta));
  CHECK(!ghl_m1_axial_swept_correction(step, below, delta));
  CHECK(!ghl_m1_axial_swept_correction(step, above, delta));
  CHECK(delta[0] == .5 && delta[1] == 1.);
  for(int p = 0; p <= 1; ++p) {
    CHECK(ghl_m1_axial_swept_correction(step, p, delta));
    CHECK(delta[0] == 0. && delta[1] == 0.);
  }

  // Vary the middle cells of a uniform stencil. Both half-cell averages
  // must stay within the neighboring extrema, even next to vacuum.
  static const double profiles[][4][2] = { { { 0, 0 }, { 1, 1 }, { 1, 5 }, { 1, 5 } },
                                           { { 1, 1 }, { 1, 5 }, { 2, 6 }, { 2, 6 } },
                                           { { 1, 1 }, { 1, 2 }, { 2, 5 }, { 2, 5 } },
                                           { { 1, 1 }, { 2, 3 }, { 1, 4 }, { 1, 4 } },
                                           { { 1, 1 }, { 7, 11 }, { 7, 13 }, { 7, 13 } },
                                           { { 1, 1 }, { 2, 1 }, { 5, 2 }, { 1, 1 } },
                                           { { 1, 1 }, { 5, 2 }, { 6, 1 }, { 6, 2 } },
                                           { { 2, 2 }, { 2, 1 }, { 2, 2 }, { 2, 2 } },
                                           { { 2, 2 }, { 1, 3 }, { 2, 2 }, { 2, 2 } },
                                           { { 1, 1 }, { 1, 2 }, { 1, 1 }, { 1, 1 } },
                                           { { 0 } } };
  u[0][0] = u[0][1] = u[6][0] = u[6][1] = 1.;
  for(size_t i = 0; i < sizeof(profiles) / sizeof(profiles[0]); ++i) {
    memcpy(u + 2, profiles[i], sizeof(profiles[i]));
    memcpy(u[1], u[2], sizeof u[1]);
    CHECK(ghl_m1_axial_swept_correction(u, .5, delta));
    for(int k = 0; k < 2; ++k) {
      const double low = fmin(u[3][k], fmin(u[2][k], u[4][k]));
      const double high = fmax(u[3][k], fmax(u[2][k], u[4][k]));
      CHECK(2. * fabs(delta[k]) <= fmin(u[3][k] - low, high - u[3][k]) + DBL_EPSILON);
    }
  }
}

static void check_cone_limits(void) {
  const ghl_m1_parameters params = { .epsilon_c = 0. };
  const double zero[3] = { 0. }, beam[3] = { 2., 0., 0. };
  ghl_metric_quantities metric;
  ghl_initialize_metric(1., 0., 0., 0., 1., 0., 0., 1., 0., 1., &metric);
  double theta, norm;
  // An identical anchor and candidate on the beam boundary need no limiting.
  ghl_abort_if_error(ghl_m1_transport_cone_blend_factor(
        &params, &metric, 0., 2., beam, 2., beam, &theta));
  CHECK(theta == 1.);
  for(int scale = 1; scale <= 2; ++scale) {
    metric.gammaUU[0][0] = scale * scale;
    ghl_abort_if_error(ghl_m1_compute_covariant_flux_norm(&metric, beam, &norm));
    CHECK(norm == 2. * scale);
    // Constant E = 1, with flux theta times the candidate flux.
    ghl_abort_if_error(ghl_m1_transport_cone_blend_factor(
          &params, &metric, 0., 1., zero, 1., beam, &theta));
    CHECK(theta == 1. / norm);
    ghl_abort_if_error(ghl_m1_transport_cone_blend_factor(
          &params, &metric, 0., 1., zero, norm, beam, &theta));
    CHECK(theta == 1.);
  }
  // The floor, rather than the flux, limits the 3 -> 1 energy update.
  ghl_abort_if_error(ghl_m1_transport_cone_blend_factor(
        &params, NULL, 2., 3., zero, 1., zero, &theta));
  CHECK(fabs(theta - .5) <= DBL_EPSILON);
  // The energy difference overflows, but its convex combination has a
  // finite zero at the midpoint.
  ghl_abort_if_error(ghl_m1_transport_cone_blend_factor(
        &params, NULL, 0., DBL_MAX, zero, -DBL_MAX, zero, &theta));
  CHECK(theta == nextafter(.5, 0.));

  // An overflowing flux difference selects the weighted update. Upward
  // rounding can overflow trial energy even when the endpoint energies fit.
  // The search must retain an admissible fraction.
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
    // |1 - 2 theta| <= 1 - theta gives theta <= 2/3.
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
    // The whole candidate has an overflowing norm. Scaling its flux by
    // theta makes it admissible at theta = 1/sqrt(gamma^xx + 1).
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
  // A previously accepted trial can fail when the host re-evaluates the
  // actual retained face. Neither failure mode may commit the trial.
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
    CHECK(ghl_m1_dense_linear_solve_equilibrated_checked(
                n, matrix, rhs, out, missing == 4 ? NULL : &scale)
          != ghl_success);
    if(missing < 3) {
      CHECK(ghl_m1_dense_lu_factor_checked(n, matrix, missing == 2 ? NULL : &pivot)
            != ghl_success);
    }
    if(missing < 4) {
      CHECK(ghl_m1_dense_lu_solve_checked(n, matrix, missing == 3 ? NULL : &pivot, rhs)
            != ghl_success);
    }
    CHECK(a == 1. && b == 2. && x == -1. && pivot == 0);
  }
  double nonfinite[2][2] = { { 1., 0. }, { NAN, 1. } };
  size_t pivots[2];
  CHECK(ghl_m1_dense_lu_factor_checked(2, &nonfinite[0][0], pivots) != ghl_success);
}

static void check_scaled_solves(void) {
  // A normal multiplier times the RHS can round to zero before the
  // next division. Check both triangular orientations and reuse L and U.
  for(int k = 0; k < 2; ++k) {
    const double t = k ? 0.5 : 0x1p-600;
    const double r = k ? 0x1p-1074 : 0x1p-600;
    for(int i = 0; i < 2; ++i) {
      double a[4] = { 1., 0., 0., 1. }, lu[4], b[2] = { 0. }, x[2];
      a[2 * (1 - i) + i] = a[3 * (1 - i)] = t;
      b[i] = r;
      memcpy(lu, a, sizeof a);
      ghl_abort_if_error(ghl_m1_dense_linear_solve_checked(2, a, b, x));
      CHECK(x[i] == r && x[1 - i] == -r);
      size_t pivots[2];
      ghl_abort_if_error(ghl_m1_dense_lu_factor_checked(2, lu, pivots));
      for(int sign = -1; sign <= 1; sign += 2) {
        b[i] = sign * r;
        b[1 - i] = 0.;
        ghl_abort_if_error(ghl_m1_dense_lu_solve_checked(2, lu, pivots, b));
        CHECK(b[i] == sign * r && b[1 - i] == -sign * r);
      }
    }
  }
  // The last column can double the first RHS before the middle column
  // cancels its contribution. Both column orders have the same solution.
  for(int sign = -1; sign <= 1; sign += 2) {
    double a[9] = { 1., sign, -sign, 0., 1., 0., 0., 0., 1. }, lu[9];
    const double large = 1.e308;
    double b[3] = { large, large, large }, x[3];
    memcpy(lu, a, sizeof a);
    ghl_abort_if_error(ghl_m1_dense_linear_solve_checked(3, a, b, x));
    CHECK(x[0] == large && x[1] == large && x[2] == large);
    size_t pivots[3];
    ghl_abort_if_error(ghl_m1_dense_lu_factor_checked(3, lu, pivots));
    ghl_abort_if_error(ghl_m1_dense_lu_solve_checked(3, lu, pivots, x));
    CHECK(x[0] == large && x[1] == large && x[2] == large);
  }
  // Deferred division keeps a multiplier smaller than the least subnormal.
  // The large first RHS restores a finite, nonzero coupling.
  double lu[3][3] = { { 0x1p600 }, { 0x1p-500, 1. }, { 0x1p599, 0., 1. } };
  size_t pivot[3];
  double rhs[3] = { 0x1p600, 0., 0x1p599 };
  ghl_abort_if_error(ghl_m1_dense_lu_factor_checked(3, &lu[0][0], pivot));
  ghl_abort_if_error(ghl_m1_dense_lu_solve_checked(3, &lu[0][0], pivot, rhs));
  CHECK(rhs[0] == 1. && rhs[1] == -0x1p-500 && rhs[2] == 0.);

  // A subnormal intermediate update re-enters normal range at the
  // second pivot. Exercise both elimination and back substitution.
  const double units[2] = { 1., 1. };
  double x[2];
  for(int i = 0; i < 2; ++i) {
    double a[2][2] = { { 1., 0. }, { 0., 1. } }, b[2] = { 0. };
    a[1 - i][i] = 0x1p-600;
    a[1 - i][1 - i] = 0x1p-600;
    b[i] = 0x1p-600;
    ghl_abort_if_error(
          ghl_m1_dense_linear_solve_equilibrated_checked(2, &a[0][0], b, x, units));
    CHECK(x[i] == 0x1p-600 && x[1 - i] == -0x1p-600);
  }
  double wide[3][3] = { { 1. }, { 0x1p-600, 1. }, { 0., 0., 1. } };
  const double ones[3] = { 1., 1., 1. };
  double incompatible[3] = { 0x1p-600, 0., DBL_MAX }, answer[3];
  CHECK(ghl_m1_dense_linear_solve_equilibrated_checked(
              3, &wide[0][0], incompatible, answer, ones)
        == ghl_error_m1_dense_scaling_underflow);
  double a[2][2] = { { 1. }, { 0., 1. } }, b[2] = { DBL_MIN, 1. };
  const double scales[2] = { 0x1p100, 1. };
  ghl_abort_if_error(
        ghl_m1_dense_linear_solve_equilibrated_checked(2, &a[0][0], b, x, scales));
  CHECK(x[0] == DBL_MIN && x[1] == 1.);
}

static void check_dense_extreme_products(void) {
  const double units[3] = { 1., 1., 1. };
  size_t pivots[3];
  double a[9], rhs[3], x[3];
  // The first Schur complement contains -2^-1201. Dropping it
  // would give x[2] = 0 instead of 2^-201 after the pivot swap.
  const double t = 0x1p-600;
  const double matrix[9] = { 2., t, 0., t, 0., 1., 0., 1., 0. };
  const double load[3] = { 0., 0., 0x1p1000 };
  memcpy(a, matrix, sizeof a);
  memcpy(rhs, load, sizeof rhs);
  CHECK(ghl_m1_dense_linear_solve_checked(3, a, rhs, x)
        == ghl_error_m1_dense_scaling_underflow);
  memcpy(a, matrix, sizeof a);
  memcpy(rhs, load, sizeof rhs);
  CHECK(ghl_m1_dense_linear_solve_equilibrated_checked(3, a, rhs, x, units)
        == ghl_error_m1_dense_scaling_underflow);
  memcpy(a, matrix, sizeof a);
  CHECK(ghl_m1_dense_lu_factor_checked(3, a, pivots)
        == ghl_error_m1_dense_scaling_underflow);

  // A deferred multiplier can produce an exact subnormal coupling or
  // one halfway between adjacent subnormals. Only the first fits.
  for(int k = 0; k < 2; ++k) {
    double small[9] = { 1., 1. + .5 * k, 0., 0x1p-1074, 0., 1., 0., 1., 0. };
    const ghl_error_codes_t status = ghl_m1_dense_lu_factor_checked(3, small, pivots);
    if(k == 0) {
      ghl_abort_if_error(status);
      memcpy(rhs, load, sizeof rhs);
      ghl_abort_if_error(ghl_m1_dense_lu_solve_checked(3, small, pivots, rhs));
      CHECK(rhs[2] == 0x1p-74);
    }
    else {
      CHECK(status == ghl_error_m1_dense_scaling_underflow);
    }
  }

  // The product 2 * 2^1023 overflows before cancellation with b[0].
  // Larger coefficients require more than one binary shift.
  for(int k = 0; k < 2; ++k) {
    const double coefficient = k ? 8. : 2.;
    const double upper[4] = { coefficient, coefficient, 0., 1. };
    const double large[2] = { 0x1p1023, 0x1p1023 };
    const double expected = large[0] / coefficient - large[1];
    memcpy(a, upper, sizeof upper);
    memcpy(rhs, large, sizeof large);
    ghl_abort_if_error(ghl_m1_dense_linear_solve_checked(2, a, rhs, x));
    CHECK(x[0] == expected && x[1] == large[1]);
    memcpy(a, upper, sizeof upper);
    memcpy(rhs, large, sizeof large);
    ghl_abort_if_error(
          ghl_m1_dense_linear_solve_equilibrated_checked(2, a, rhs, x, units));
    CHECK(x[0] == expected && x[1] == large[1]);
    memcpy(a, upper, sizeof upper);
    memcpy(rhs, large, sizeof large);
    ghl_abort_if_error(ghl_m1_dense_lu_factor_checked(2, a, pivots));
    ghl_abort_if_error(ghl_m1_dense_lu_solve_checked(2, a, pivots, rhs));
    CHECK(rhs[0] == expected && rhs[1] == large[1]);
  }
  // Subtracting the smaller operand from DBL_MAX rounds the available
  // range upward at this tie. Division by two restores a normal result.
  double tie[4] = { 2., -0x1.8p971, 0., 1. };
  double near_max[2] = { 0x1.ffffffffffffep1023, 1. };
  ghl_abort_if_error(ghl_m1_dense_linear_solve_checked(2, tie, near_max, x));
  CHECK(x[0] == 0x1p1023 && x[1] == 1.);

  // A zero diagonal can acquire a normal pivot during elimination.
  double normal[4] = { 1., 1., 1., 0. };
  ghl_abort_if_error(ghl_m1_dense_lu_factor_checked(2, normal, pivots));
  CHECK(normal[3] == -1.);

  // Scaling the first row down must preserve the much smaller product
  // in the next row. Only the power-of-two multiplier survives exactly.
  for(int k = 0; k < 2; ++k) {
    double mixed[9] = { DBL_MAX, 0., DBL_MAX, 0., 1., 0x1p-1074, 0., 0., 1. };
    double b[3] = { 0., 0., k ? 1.5 : 2. };
    const ghl_error_codes_t status = ghl_m1_dense_linear_solve_checked(3, mixed, b, x);
    if(k == 0) {
      ghl_abort_if_error(status);
      CHECK(x[0] == -2. && x[1] == -0x1p-1073 && x[2] == 2.);
    }
    else {
      CHECK(status == ghl_error_m1_dense_scaling_underflow);
    }
  }

  // A damaged upper factor cannot be fixed by halving.
  normal[1] = INFINITY;
  double finite_rhs[2] = { 0., 1. };
  CHECK(ghl_m1_dense_lu_solve_checked(2, normal, pivots, finite_rhs)
        == ghl_error_m1_dense_nonfinite_solution);
}

static void check_dense_range_errors(void) {
  double x[3];
  const double t = 0x1p-600;
  // A common rescaling would overflow an independent row. Both forward
  // and backward substitution must diagnose the incompatible range.
  for(int i = 0; i < 2; ++i) {
    double a[9] = { 1., 0., 0., 0., 1., 0., 0., 0., 1. };
    a[i ? 2 : 6] = t;
    double b[3] = { i ? 0. : t, DBL_MAX, i ? t : 0. };
    size_t pivots[3];
    ghl_abort_if_error(ghl_m1_dense_lu_factor_checked(3, a, pivots));
    CHECK(ghl_m1_dense_lu_solve_checked(3, a, pivots, b)
          == ghl_error_m1_dense_scaling_underflow);
  }
  // Halving the pending rows to hold the first sum would erase the
  // smallest nonzero RHS in the second row.
  double upper_large[9] = { 1., 0., -1., 0., 1., 0., 0., 0., 1. };
  double mixed[3] = { DBL_MAX, 0x1p-1074, DBL_MAX };
  CHECK(ghl_m1_dense_linear_solve_checked(3, upper_large, mixed, x)
        == ghl_error_m1_dense_scaling_underflow);
  // An update at DBL_MIN is already normal. An unnecessary common shift
  // would overflow the unrelated last row.
  double edge[9] = { 1., 0., 0., .5, 1., 0., 0., 0., 1. },
         load[3] = { 2. * DBL_MIN, 0., DBL_MAX };
  ghl_abort_if_error(ghl_m1_dense_linear_solve_checked(3, edge, load, x));
  CHECK(x[0] == 2. * DBL_MIN && x[1] == -DBL_MIN && x[2] == DBL_MAX);
  // A finite first pivot can require a deferred multiplier.
  double lower[4] = { 0x1p600, 0., t, 1. };
  double rhs[2] = { 0x1p600, 0. };
  ghl_abort_if_error(ghl_m1_dense_linear_solve_checked(2, lower, rhs, x));
  CHECK(x[0] == 1. && x[1] == -t);
  double tiny = 0x1p-1074, two = 2.;
  CHECK(ghl_m1_dense_linear_solve_checked(1, &two, &tiny, x)
        == ghl_error_m1_dense_scaling_underflow);
  double zero = 0.;
  CHECK(ghl_m1_dense_linear_solve_checked(1, &zero, &two, x)
        == ghl_error_m1_dense_singular_pivot);
  double upper[9] = { 1., 0., 1., 0., 1., 2., 0., 0., 1. }, y[3] = { 0., 0., 2. };
  ghl_abort_if_error(ghl_m1_dense_linear_solve_checked(3, upper, y, x));
  CHECK(x[0] == -2. && x[1] == -4. && x[2] == 2.);
  size_t bad[2] = { 0, 0 };
  CHECK(ghl_m1_dense_lu_solve_checked(2, lower, bad, rhs)
        == ghl_error_m1_dense_invalid_pivot);
  bad[1] = ~(size_t)1;
  CHECK(ghl_m1_dense_lu_solve_checked(2, lower, bad, rhs)
        == ghl_error_m1_dense_invalid_pivot);

  // Distinguish initial overflow from loss caused by the common shift.
  for(int k = 0; k < 3; ++k) {
    double a[4] = { 1., 0., 0., 1. }, b[2] = { DBL_MIN, k == 2 ? INFINITY : DBL_MAX };
    const double scale[2] = { 4., k == 0 ? 1. : .5 };
    CHECK(ghl_m1_dense_linear_solve_equilibrated_checked(2, a, b, x, scale)
          == (k == 0 ? ghl_error_m1_dense_scaling_underflow
                     : ghl_error_m1_dense_nonfinite_scaled_entry));
  }
  // Rescaling an off-diagonal entry may preserve it exactly, round a
  // nonzero subnormal, or round it to zero.
  for(int k = 0; k < 3; ++k) {
    double a[4] = { 1., k * 0x1p-1074 + 0x1p-1074, 0., 1. }, b[2] = { 0., 0. };
    const double scale[2] = { 2., 1. };
    const ghl_error_codes_t status
          = ghl_m1_dense_linear_solve_equilibrated_checked(2, a, b, x, scale);
    if(k == 1 || (k == 2 && LDBL_MANT_DIG == DBL_MANT_DIG)) {
      CHECK(status == ghl_success && a[1] > 0.);
    }
    else {
      CHECK(status == ghl_error_m1_dense_scaling_underflow);
    }
  }
  // Nonfinite inputs on the deferred paths must never produce success.
  double invalid_rhs[2] = { INFINITY, 0. }, deferred[4] = { 0x1p600, 0., t, 1. };
  CHECK(ghl_m1_dense_linear_solve_checked(2, deferred, invalid_rhs, x)
        == ghl_error_m1_dense_nonfinite_solution);
  double invalid_column[4] = { 0x1p600, INFINITY, t, 1. };
  size_t pivots[2];
  CHECK(ghl_m1_dense_lu_factor_checked(2, invalid_column, pivots)
        == ghl_error_m1_dense_singular_pivot);
}

static void check_dense_solves(void) {
  const double matrix[2][2] = { { 0., 2. }, { 4., 1. } };
  double a[2][2], rhs[2] = { 4., 6. }, x[2];
  size_t pivot[2];
  memcpy(a, matrix, sizeof a);
  CHECK(ghl_m1_dense_lu_factor_checked(2, &a[0][0], pivot) == ghl_success);
  CHECK(ghl_m1_dense_lu_solve_checked(2, &a[0][0], pivot, rhs) == ghl_success
        && rhs[0] == 1. && rhs[1] == 2.);
  double second[2] = { -2., 7. };
  CHECK(ghl_m1_dense_lu_solve_checked(2, &a[0][0], pivot, second) == ghl_success
        && second[0] == 2. && second[1] == -1.);
  pivot[1] = 2;
  CHECK(ghl_m1_dense_lu_solve_checked(2, &a[0][0], pivot, second) != ghl_success);

  memcpy(a, matrix, sizeof a);
  const double scales[2] = { .5, 4. };
  double b[2] = { 4., 6. };
  CHECK(ghl_m1_dense_linear_solve_equilibrated_checked(2, &a[0][0], b, x, scales)
              == ghl_success
        && x[0] == 1. && x[1] == 2.);
  const double bad_scale[] = { 0., -1., NAN, INFINITY };
  for(size_t i = 0; i < sizeof bad_scale / sizeof bad_scale[0]; ++i) {
    CHECK(ghl_m1_dense_linear_solve_equilibrated_checked(
                1, &a[0][0], b, x, &bad_scale[i])
          != ghl_success);
  }
  double singular[2][2] = { { 1., 2. }, { 2., 4. } };
  CHECK(ghl_m1_dense_linear_solve_equilibrated_checked(2, &singular[0][0], b, x, scales)
        != ghl_success);
  double tiny = 2. * DBL_MIN, large = DBL_MAX;
  CHECK(!ghl_m1_dense_linear_solve(1, &tiny, &large, x));
  double pivot_inf = INFINITY;
  CHECK(ghl_m1_dense_lu_factor_checked(1, &pivot_inf, pivot) != ghl_success);

  // The off-diagonal update is below one ulp of the receiving row.
  // Scaling up the entire RHS to retain it would overflow.
  double triangular[2][2] = { { 1., 1e-300 }, { 0., 1. } };
  double wide_rhs[2] = { 1e300, 1e-100 };
  const double identity[2] = { 1., 1. };
  CHECK(ghl_m1_dense_linear_solve_equilibrated_checked(
              2, &triangular[0][0], wide_rhs, x, identity)
        == ghl_success);
  CHECK(x[0] == 1e300 && x[1] == 1e-100);

  // Both systems have finite inputs. Scaling overflows first the RHS,
  // then the off-diagonal coefficient when the RHS is zero.
  const double units[2] = { .25, 1. };
  double large_rhs[2] = { DBL_MAX, 0. }, zero_rhs[2] = { 0. };
  double coupled[2][2] = { { 1., DBL_MAX }, { 0., 1. } };
  CHECK(ghl_m1_dense_linear_solve_equilibrated_checked(
              2, &coupled[0][0], large_rhs, x, units)
        != ghl_success);
  CHECK(ghl_m1_dense_linear_solve_equilibrated_checked(
              2, &coupled[0][0], zero_rhs, x, units)
        != ghl_success);
  // The equilibrated solution fits, but restoring physical units overflows.
  double half = .5, large_value = DBL_MAX;
  const double unit = 2.;
  CHECK(ghl_m1_dense_linear_solve_equilibrated_checked(1, &half, &large_value, x, &unit)
        != ghl_success);
}

static void check_flux_precision(void) {
  const double left = 1., right = DBL_MAX, physical = DBL_MAX;
  double flux;
  ghl_abort_if_error(
        ghl_calculate_Rusanov_flux(&left, &right, &physical, &physical, 1, 2., &flux));
  CHECK(flux == 1.);
  // Small limiter weights survive multiplication by a large flux.
  ghl_abort_if_error(
        ghl_m1_compute_four_point_blended_flux(0x1p60, -1., 0x1p-60, false, 1., &flux));
  CHECK(flux == 0x1p-60);
  ghl_abort_if_error(
        ghl_m1_compute_four_point_blended_flux(0., 0x1p100, .5, false, DBL_MIN, &flux));
  CHECK(flux == 0x1p-923);

  const ghl_m1_parameters p = { .epsilon_c = 0., .zeta_min = 1.e-10 };
  const double zero[3] = { 0. }, outside[3] = { DBL_MIN };
  double theta;
  ghl_abort_if_error(ghl_m1_transport_cone_blend_factor(
        &p, NULL, 0., .5 * DBL_MIN, zero, .5 * DBL_MIN, outside, &theta));
  CHECK(theta * DBL_MIN == .5 * DBL_MIN);

  // A rounded velocity near the light cone still represents this W.
  ghl_metric_quantities g;
  ghl_initialize_metric(1., 0., 0., 0., 1., 0., 0., 1., 0., 1., &g);
  const double v[3] = { 1. - 0x1p-40 };
  const double W = 1. / sqrt(0x1p-39 + DBL_EPSILON);
  double blend;
  ghl_abort_if_error(ghl_m1_compute_diffusion_flux(
        &p, &g, 0, 0., 1., 1., true, 1., true, zero, W, v, 1000., 0., 1., &flux,
        &blend));
  CHECK(blend == 0. && fabs(flux / (W * W * v[0]) - 4. / 3.) < 1.e-14);
  // A large gradient exceeds double before the diffusion coefficient
  // is applied. An unrepresentable result must be rejected atomically.
  g.gammaUU[0][0] = 4.;
  g.gammaDD[0][0] = .25;
  g.sqrt_detgamma = .5;
  const double grad[3] = { DBL_MAX };
  flux = 3.;
  CHECK(ghl_m1_compute_diffusion_flux(
              &p, &g, 0, 0., 1., 1., true, 1., true, grad, 1., zero, 1000., 1., 1.,
              &flux, NULL)
        == ghl_error_m1_invalid_state);
  CHECK(flux == 3.);
}

static void check_thick_dissipation(void) {
  ghl_m1_parameters params;
  ghl_abort_if_error(
        ghl_m1_initialize(1e-12, 1e-100, 1e-8, 1e-6, 1e-12, 20, 1e-10, &params));
  ghl_metric_quantities metric;
  ghl_initialize_metric(1, 0, 0, 0, 1, 0, 0, 1, 0, 1, &metric);
  const double state[4][5]
        = { { 1e200, 1e200 }, { 1e200, 1e200 }, { 3e200, 3e200 }, { 3e200, 3e200 } };
  const double left[5] = { 0, 0, 1e200 / 3 }, right[5] = { 0, 0, 1e200 };
  double flux[5];
  ghl_m1_four_point_transport_diagnostics diag;
  ghl_abort_if_error(ghl_m1_compute_neutrino_four_point_transport_flux(
        &params, &metric, state, left, right, 1, 1, 1e170, 1e170, flux, &diag));
  CHECK(fabs(flux[0] / 1e-140 + 1.) < 1e-14 && flux[0] == flux[1]);
}

int main(void) {
  check_axial_flux();
  check_axial_sweep();
  check_flux_precision();
  check_thick_dissipation();
  check_cone_limits();
  check_face_limits();
  check_dense_input_limits();
  check_dense_range_errors();
  check_dense_extreme_products();
  check_dense_solves();
  check_scaled_solves();
  return 0;
}
