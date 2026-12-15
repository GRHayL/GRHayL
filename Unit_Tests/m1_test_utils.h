#ifndef UNIT_TESTS_M1_TEST_UTILS_H_
#define UNIT_TESTS_M1_TEST_UTILS_H_

#include "ghl_m1.h"
#include "ghl_unit_tests.h"
#include <float.h>
#include <math.h>
#include <stdint.h>

typedef struct {
  uint64_t state;
} m1_test_rng;

/* SplitMix64-v1: state advance, finalizer, and high-bit conversion are part of
 * the deterministic replay contract. Unsigned overflow is defined by C99 for
 * uint64_t. */
static inline uint64_t m1_test_rng_next_u64(m1_test_rng *restrict rng) {
  uint64_t z = (rng->state += UINT64_C(0x9e3779b97f4a7c15));
  z = (z ^ (z >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
  z = (z ^ (z >> 27)) * UINT64_C(0x94d049bb133111eb);
  return z ^ (z >> 31);
}

static inline double m1_test_rng_unit(m1_test_rng *restrict rng) {
  return (double)(m1_test_rng_next_u64(rng) >> 11) * 0x1.0p-53;
}

static inline double
m1_test_rng_between(m1_test_rng *restrict rng, const double lower, const double upper) {
  return lower + (upper - lower) * m1_test_rng_unit(rng);
}

#define M1_TEST_CHECK(condition)                                        \
  do {                                                                  \
    if(!(condition)) {                                                  \
      ghl_error("Check failed at line %d: %s\n", __LINE__, #condition); \
    }                                                                   \
  } while(0)

#define M1_TEST_RECORD_CHECK(failures, condition)                            \
  do {                                                                       \
    if(!(condition)) {                                                       \
      ghl_warn("%s:%d: check failed: %s\n", __FILE__, __LINE__, #condition); \
      ++(failures);                                                          \
    }                                                                        \
  } while(0)

#define M1_TEST_REQUIRE(condition, message, case_index)                          \
  do {                                                                           \
    if(!(condition)) {                                                           \
      ghl_error("%s:%d case %d: %s\n", __FILE__, __LINE__, case_index, message); \
    }                                                                            \
  } while(0)

static inline void m1_test_require_error(
      const char *file,
      const int line,
      const ghl_error_codes_t actual,
      const ghl_error_codes_t expected,
      const char *operation,
      const int case_index) {
  if(actual != expected) {
    ghl_error(
          "%s:%d case %d: %s returned %d, expected %d\n", file, line, case_index,
          operation, (int)actual, (int)expected);
  }
}

#define M1_TEST_REQUIRE_ERROR(actual, expected, operation, case_index) \
  m1_test_require_error(__FILE__, __LINE__, actual, expected, operation, case_index)

static inline void m1_test_require_close(
      const char *file,
      const int line,
      const double actual,
      const double expected,
      const double relative_tolerance,
      const double absolute_tolerance,
      const char *quantity,
      const int case_index) {
  if(!(isfinite(actual) && isfinite(expected)
       && fabs(actual - expected)
                <= absolute_tolerance
                         + relative_tolerance * fmax(fabs(actual), fabs(expected)))) {
    ghl_error(
          "%s:%d case %d: %s mismatch (got %.17e, expected %.17e)\n", file, line,
          case_index, quantity, actual, expected);
  }
}

#define M1_TEST_REQUIRE_CLOSE(actual, expected, rtol, atol, quantity, case_index) \
  m1_test_require_close(                                                          \
        __FILE__, __LINE__, actual, expected, rtol, atol, quantity, case_index)

static inline void m1_setup_flat_metric(ghl_metric_quantities *restrict metric) {

  *metric = (ghl_metric_quantities){ 0 };
  metric->lapse = 1.0;
  metric->lapseinv = 1.0;
  metric->lapseinv2 = 1.0;
  metric->detgamma = 1.0;
  metric->sqrt_detgamma = 1.0;

  metric->gammaDD[0][0] = 1.0;
  metric->gammaDD[1][1] = 1.0;
  metric->gammaDD[2][2] = 1.0;
  metric->gammaUU[0][0] = 1.0;
  metric->gammaUU[1][1] = 1.0;
  metric->gammaUU[2][2] = 1.0;
}

static inline void m1_setup_metric_anchor_B(ghl_metric_quantities *restrict metric) {

  *metric = (ghl_metric_quantities){ 0 };
  metric->lapse = 0.91;
  metric->lapseinv = 1.0 / metric->lapse;
  metric->lapseinv2 = 1.0 / (metric->lapse * metric->lapse);
  metric->betaU[0] = 0.09;
  metric->betaU[1] = -0.06;
  metric->betaU[2] = 0.02;

  metric->gammaDD[0][0] = 1.00;
  metric->gammaDD[0][1] = 0.05;
  metric->gammaDD[0][2] = 0.00;
  metric->gammaDD[1][0] = 0.05;
  metric->gammaDD[1][1] = 1.15;
  metric->gammaDD[1][2] = -0.04;
  metric->gammaDD[2][0] = 0.00;
  metric->gammaDD[2][1] = -0.04;
  metric->gammaDD[2][2] = 0.93;

  metric->gammaUU[0][0] = 1.0021819205593225;
  metric->gammaUU[0][1] = -0.0436384111864486;
  metric->gammaUU[0][2] = -0.0018769209112451;
  metric->gammaUU[1][0] = -0.0436384111864486;
  metric->gammaUU[1][1] = 0.8727682237289727;
  metric->gammaUU[1][2] = 0.0375384182249020;
  metric->gammaUU[2][0] = -0.0018769209112451;
  metric->gammaUU[2][1] = 0.0375384182249020;
  metric->gammaUU[2][2] = 1.0768833728268774;

  metric->detgamma = 1.065575;
  metric->sqrt_detgamma = sqrt(metric->detgamma);
}

static inline void m1_permute_metric_xy(
      const ghl_metric_quantities *restrict input,
      ghl_metric_quantities *restrict output) {

  static const int p[3] = { 1, 0, 2 };

  *output = (ghl_metric_quantities){ 0 };
  output->lapse = input->lapse;
  output->lapseinv = input->lapseinv;
  output->lapseinv2 = input->lapseinv2;
  output->detgamma = input->detgamma;
  output->sqrt_detgamma = input->sqrt_detgamma;
  for(int i = 0; i < 3; i++) {
    output->betaU[i] = input->betaU[p[i]];
    for(int j = 0; j < 3; j++) {
      output->gammaDD[i][j] = input->gammaDD[p[i]][p[j]];
      output->gammaUU[i][j] = input->gammaUU[p[i]][p[j]];
    }
  }
}

static inline void m1_permute_state_xy(
      const ghl_m1_rad_state *restrict input,
      ghl_m1_rad_state *restrict output) {

  *output = *input;
  output->F[0] = input->F[1];
  output->F[1] = input->F[0];
}

static inline int m1_nearly_equal(
      const double a,
      const double b,
      const double rel_tol,
      const double abs_tol) {

  if(!isfinite(a) || !isfinite(b)) {
    return 0;
  }
  const double scale = fmax(1.0, fmax(fabs(a), fabs(b)));
  return fabs(a - b) <= fmax(abs_tol, rel_tol * scale);
}

static inline double m1_invariant_slack(const double scale) {

  return 128.0 * DBL_EPSILON * fmax(1.0, fabs(scale));
}

/* Compare two published closures by their named members.
 *
 * ghl_m1_closure mixes doubles with int/enum/bool, so it carries tail padding
 * whose bytes C does not define across a struct assignment (C11 6.2.6.1p6).
 * memcmp over the whole object therefore tests representation equality, not
 * the transactional contract these tests mean to assert: that no member was
 * published.  Compare the members instead.  Doubles are compared exactly on
 * purpose -- an unchanged closure must be bit-for-bit unchanged. */
static inline int m1_closure_identical(
      const ghl_m1_closure *restrict a,
      const ghl_m1_closure *restrict b) {

  for(int i = 0; i < 3; i++) {
    for(int j = 0; j < 3; j++) {
      if(a->P[i][j] != b->P[i][j]) {
        return 0;
      }
    }
  }
  return a->chi == b->chi && a->xi == b->xi && a->root_residual == b->root_residual
         && a->root_iterations == b->root_iterations
         && a->solve_status == b->solve_status
         && a->four_point_compatibility == b->four_point_compatibility;
}

#endif // UNIT_TESTS_M1_TEST_UTILS_H_
