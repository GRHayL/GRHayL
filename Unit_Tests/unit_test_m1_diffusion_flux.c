#include <float.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

#include "../GRHayL/Radiation/ghl_m1_utils.h"
#include "m1_helpers/m1_pressure_helpers.h"
#include "m1_helpers/m1_thcm1_fixture_utils.h"
#include "m1_test_utils.h"

/*
 * Check Jthick, harmonic diffusion coefficients and metric face distances.
 * Invalid inputs must leave the diffusion outputs unchanged.
 */

static void fail_test(const char *message) {
  ghl_error("unit_test_m1_diffusion_flux: %s\n", message);
}

static void check_close(const double actual, const double expected, const char *label) {
  if(!m1_nearly_equal(actual, expected, 3.0e-12, 2.0e-13)) {
    fail_test(label);
  }
}

static void check_thin_limit_speed(const ghl_metric_quantities *metric) {
  const ghl_m1_rad_state beam = { .E = 1.0, .F = { 0.6, 0.8, 0.0 } };
  double speed = -1.0;
  for(int missing = 0; missing < 3; ++missing) {
    M1_TEST_CHECK(
          ghl_m1_compute_thin_limit_characteristic_speed(
                missing == 0 ? NULL : metric, missing == 1 ? NULL : &beam, ghl_m1_dirn0,
                missing == 2 ? NULL : &speed)
          == ghl_error_m1_null_pointer);
    M1_TEST_CHECK(speed == -1.0);
  }
  M1_TEST_CHECK(
        ghl_m1_compute_thin_limit_characteristic_speed(
              metric, &beam, (ghl_m1_direction_t)3, &speed)
        == ghl_error_m1_invalid_state);
  ghl_metric_quantities bad = *metric;
  bad.gammaUU[0][0] = 0.0;
  M1_TEST_CHECK(
        ghl_m1_compute_thin_limit_characteristic_speed(&bad, &beam, ghl_m1_dirn0, &speed)
        == ghl_error_m1_invalid_metric);
  M1_TEST_CHECK(speed == -1.0);

  // A unit beam in a valid transverse direction must not be narrowed using
  // an indefinite metric, even when the normal light-cone speed is finite.
  for(int axis = 0; axis < 3; ++axis) {
    bad = *metric;
    bad.gammaUU[axis][axis] = -1.;
    const int normal = (axis + 1) % 3;
    ghl_m1_rad_state transverse_beam = { .E = 1. };
    transverse_beam.F[(axis + 2) % 3] = 1.;
    ghl_abort_if_error(ghl_m1_compute_thin_limit_characteristic_speed(
          &bad, &transverse_beam, (ghl_m1_direction_t)normal, &speed));
    check_close(speed, 1., "indefinite transverse metric");
  }

  const double expected[] = { 0.6, 0.8, 0.0 };
  for(int d = 0; d < 3; ++d) {
    ghl_abort_if_error(ghl_m1_compute_thin_limit_characteristic_speed(
          metric, &beam, (ghl_m1_direction_t)d, &speed));
    check_close(speed, expected[d], "thin-limit beam projection");
  }
  // Shearing each coordinate plane gives a unit axial beam a transverse speed of 1/2.
  for(int axis = 0; axis < 2; ++axis) {
    for(int normal = axis + 1; normal < 3; ++normal) {
      double g[3][3] = { { 1. }, { 0., 1. }, { 0., 0., 1. } };
      g[axis][axis] = 1.25;
      g[axis][normal] = -.5;
      ghl_metric_quantities shear;
      ghl_initialize_metric(
            1., 0., 0., 0., g[0][0], g[0][1], g[0][2], g[1][1], g[1][2], g[2][2],
            &shear);
      ghl_m1_rad_state ray = { .E = 1. };
      ray.F[axis] = 1.;
      ghl_abort_if_error(ghl_m1_compute_thin_limit_characteristic_speed(
            &shear, &ray, (ghl_m1_direction_t)normal, &speed));
      check_close(speed, .5, "beam speed in sheared coordinates");
    }
  }
  // An invalid lower triangle can leave the beam contraction unchanged but
  // fail the full metric check. Keep the normal light-cone bound in that case.
  for(int row = 1; row < 3; ++row) {
    for(int col = 0; col < row; ++col) {
      bad = *metric;
      bad.gammaUU[row][col] = 2.;
      ghl_m1_rad_state ray = { .E = 1. };
      ray.F[3 - row - col] = 1.;
      ghl_abort_if_error(ghl_m1_compute_thin_limit_characteristic_speed(
            &bad, &ray, (ghl_m1_direction_t)row, &speed));
      check_close(speed, 1., "indefinite lower triangle");
    }
  }
  // The light-cone speed still fits if a malformed upper triangle
  // overflows the raised beam component.
  bad = *metric;
  bad.gammaUU[0][1] = DBL_MAX;
  const ghl_m1_rad_state transverse_pencil = { .E = 1.5, .F = { 0., 1.5 } };
  ghl_abort_if_error(ghl_m1_compute_thin_limit_characteristic_speed(
        &bad, &transverse_pencil, ghl_m1_dirn0, &speed));
  check_close(speed, 1., "overflow in raised beam direction");
  const ghl_m1_rad_state finite_width = { .E = 1, .F = { 0, .99, 0 } };
  ghl_abort_if_error(ghl_m1_compute_thin_limit_characteristic_speed(
        metric, &finite_width, ghl_m1_dirn0, &speed));
  check_close(speed, 1.0, "finite-width transverse speed");
  const ghl_m1_rad_state unit_speed_states[]
        = { { .E = NAN, .F = { 1.0 } },
            { .E = 0.0 },
            { .E = 1.0, .F = { NAN } },
            { .E = 1.0 },
            { .E = 1.0, .F = { DBL_MAX } },
            { .E = 1.0, .F = { 1.0 } },
            { .E = DBL_MAX, .F = { 0., DBL_MIN } },
            { .E = DBL_MIN, .F = { 0., DBL_MAX } } };
  for(size_t i = 0; i < sizeof unit_speed_states / sizeof unit_speed_states[0]; ++i) {
    ghl_abort_if_error(ghl_m1_compute_thin_limit_characteristic_speed(
          metric, &unit_speed_states[i], ghl_m1_dirn0, &speed));
    M1_TEST_CHECK(speed == 1.0);
  }

  // The normal light-cone component is representable even when malformed
  // transverse metric components overflow flux raising or normalization.
  bad = *metric;
  bad.gammaUU[1][1] = DBL_MAX;
  const ghl_m1_rad_state large_transverse = { .E = 1.0, .F = { 0.0, 2.0, 0.0 } };
  ghl_abort_if_error(ghl_m1_compute_thin_limit_characteristic_speed(
        &bad, &large_transverse, ghl_m1_dirn0, &speed));
  M1_TEST_CHECK(speed == 1.0);

  bad.gammaUU[1][1] = DBL_MIN;
  bad.gammaUU[0][1] = bad.gammaUU[1][0] = DBL_MAX;
  const ghl_m1_rad_state transverse = { .E = 1.0, .F = { 0.0, 0.5, 0.0 } };
  ghl_abort_if_error(ghl_m1_compute_thin_limit_characteristic_speed(
        &bad, &transverse, ghl_m1_dirn0, &speed));
  M1_TEST_CHECK(speed == 1.0);

  // Here the projected direction is finite but multiplying it by the lapse
  // overflows. The raw normal light-cone speed is still representable.
  bad.gammaUU[1][1] = 1.0;
  bad.gammaUU[0][1] = bad.gammaUU[1][0] = 2.0;
  bad.lapse = DBL_MAX;
  ghl_abort_if_error(ghl_m1_compute_thin_limit_characteristic_speed(
        &bad, &transverse, ghl_m1_dirn0, &speed));
  M1_TEST_CHECK(speed == DBL_MAX);

  // Only the upper triangle enters the x projection here. A malformed
  // asymmetric metric can overflow the projection or the lapse product.
  bad.gammaUU[1][0] = 0;
  for(int i = 0; i < 2; ++i) {
    bad.gammaUU[0][1] = i ? DBL_MAX : 2;
    bad.gammaUU[1][1] = i ? 0.25 : 1;
    ghl_abort_if_error(ghl_m1_compute_thin_limit_characteristic_speed(
          &bad, &transverse, ghl_m1_dirn0, &speed));
    M1_TEST_CHECK(speed == DBL_MAX);
  }

  // Restore a nearly transverse projection with the lapse.
  bad = *metric;
  bad.gammaUU[0][0] = 0x1p-1040;
  bad.lapse = 0x1p600;
  ghl_m1_rad_state faint = { .E = 1, .F = { 1, 1 } };
  ghl_abort_if_error(ghl_m1_compute_thin_limit_characteristic_speed(
        &bad, &faint, ghl_m1_dirn0, &speed));
  M1_TEST_CHECK(speed == 0x1p-440);

  // If the original norm cannot be represented, retain the cone.
  bad.gammaUU[1][1] = 0.0625;
  faint.F[0] = faint.F[1] = nextafter(0.0, 1.0);
  ghl_abort_if_error(ghl_m1_compute_thin_limit_characteristic_speed(
        &bad, &faint, ghl_m1_dirn0, &speed));
  M1_TEST_CHECK(speed == 0x1p80);
  bad.gammaUU[1][1] = 4;
  faint.F[0] = faint.F[1] = 0x1p1023;
  faint.E = DBL_MAX;
  ghl_abort_if_error(ghl_m1_compute_thin_limit_characteristic_speed(
        &bad, &faint, ghl_m1_dirn0, &speed));
  M1_TEST_CHECK(speed == 0x1p80);
}

static double expected_diffusion_flux(
      const ghl_m1_parameters *restrict params,
      const ghl_metric_quantities *restrict metric,
      const int direction,
      const double hll_flux_tildeE,
      const double E_star,
      const double J_left,
      const double J_right,
      const double gradJ[3],
      const double W,
      const double V[3],
      const double chi_tr,
      const double D,
      const double delta_l,
      double *restrict a_out) {

  const double tau = chi_tr * delta_l;
  const double a = exp(-tau);
  const double J_face = 0.5 * (J_left + J_right);
  const double W2 = W * W;
  const double F_adv = (4.0 / 3.0) * W2 * V[direction] * J_face;
  double gamma_grad = 0.0;
  double VdotGrad = 0.0;
  for(int i = 0; i < 3; ++i) {
    gamma_grad += metric->gammaUU[direction][i] * gradJ[i];
    VdotGrad += V[i] * gradJ[i];
  }
  const double F_diff = W * D * (gamma_grad + V[direction] * VdotGrad);
  const double F_asym = F_adv - F_diff;
  const double scalar_shift = fmax(E_star, params->E_floor);
  const double flux_asym
        = metric->sqrt_detgamma
          * (metric->lapse * F_asym - metric->betaU[direction] * scalar_shift);
  if(a_out != NULL) {
    *a_out = a;
  }
  return a * hll_flux_tildeE + (1.0 - a) * flux_asym;
}

static void setup_primitives(
      ghl_primitive_quantities *restrict prims,
      const double vx,
      const double vy,
      const double vz) {
  *prims = (ghl_primitive_quantities){ 0 };
  prims->rho = 1.0;
  prims->press = 0.4;
  prims->eps = 0.2;
  prims->u0 = 1.0;
  prims->vU[0] = vx;
  prims->vU[1] = vy;
  prims->vU[2] = vz;
}

static void check_diffusion_transport_boundaries(
      ghl_m1_parameters *restrict params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_rad_state *restrict state) {
  ghl_m1_closure closure = { 0 };
  closure.P[0][0] = closure.P[1][1] = closure.P[2][2] = state->E / 3.0;
  double flux_E, flux_F[3], V_con[3], V_cov[3], W;
  ghl_m1_comoving comoving;
  for(int argument = 0; argument < 5; ++argument) {
    if(ghl_m1_compute_physical_flux_validated(
             argument == 0 ? NULL : metric, ghl_m1_dirn0, argument == 1 ? NULL : state,
             argument == 2 ? NULL : &closure, argument == 3 ? NULL : &flux_E,
             argument == 4 ? NULL : flux_F)
       != ghl_error_m1_null_pointer) {
      fail_test("validated physical flux NULL argument accepted");
    }
  }
  if(ghl_m1_compute_physical_flux_validated(
           metric, (ghl_m1_direction_t)-1, state, &closure, &flux_E, flux_F)
     != ghl_error_m1_invalid_state) {
    fail_test("validated physical flux invalid direction accepted");
  }
  for(int argument = 0; argument < 3; ++argument) {
    if(ghl_m1_compute_comoving_moments_with_velocity(
             params, metric, prims, state, &closure, &comoving,
             argument == 0 ? NULL : V_con, argument == 1 ? NULL : V_cov,
             argument == 2 ? NULL : &W)
       != ghl_error_m1_null_pointer) {
      fail_test("comoving velocity NULL output accepted");
    }
  }

  double thin[3][3], thick[3][3];
  for(int argument = 0; argument < 6; ++argument) {
    if(m1_test_compute_minerbo_decomposition(
             argument == 0 ? NULL : params, argument == 1 ? NULL : metric,
             argument == 2 ? NULL : prims, argument == 3 ? NULL : state,
             argument == 4 ? NULL : thin, argument == 5 ? NULL : thick)
       != ghl_error_m1_null_pointer) {
      fail_test("Minerbo decomposition NULL argument accepted");
    }
  }
  ghl_m1_rad_state bad_decomposition_state = *state;
  bad_decomposition_state.E = -1.0;
  if(m1_test_compute_minerbo_decomposition(
           params, metric, prims, &bad_decomposition_state, thin, thick)
     != ghl_error_m1_invalid_state) {
    fail_test("Minerbo decomposition invalid state accepted");
  }
  ghl_primitive_quantities bad_decomposition_prims = *prims;
  bad_decomposition_prims.vU[0] = NAN;
  if(m1_test_compute_minerbo_decomposition(
           params, metric, &bad_decomposition_prims, state, thin, thick)
     != ghl_error_m1_invalid_state) {
    fail_test("Minerbo decomposition invalid velocity accepted");
  }

  double Jthick = 31.0;
  bool valid = true;
  if(ghl_m1_compute_Jthick(NULL, metric, prims, state, &Jthick, &valid)
           != ghl_error_m1_null_pointer
     || ghl_m1_compute_Jthick(params, NULL, prims, state, &Jthick, &valid)
              != ghl_error_m1_null_pointer
     || ghl_m1_compute_Jthick(params, metric, NULL, state, &Jthick, &valid)
              != ghl_error_m1_null_pointer
     || ghl_m1_compute_Jthick(params, metric, prims, NULL, &Jthick, &valid)
              != ghl_error_m1_null_pointer
     || ghl_m1_compute_Jthick(params, metric, prims, state, NULL, &valid)
              != ghl_error_m1_null_pointer
     || ghl_m1_compute_Jthick(params, metric, prims, state, &Jthick, NULL)
              != ghl_error_m1_null_pointer) {
    fail_test("Jthick NULL arguments were not rejected");
  }

  ghl_primitive_quantities high_energy_prims = *prims;
  high_energy_prims.vU[0] = 0.9;
  ghl_m1_rad_state high_energy = { .E = DBL_MAX, .F = { 0.0, 0.0, 0.0 } };
  if(ghl_m1_compute_Jthick(
           params, metric, &high_energy_prims, &high_energy, &Jthick, &valid)
           != ghl_success
     || isfinite(Jthick) || valid) {
    fail_test("finite high-energy Jthick overflow was not reported");
  }
  ghl_m1_rad_state invalid_state = *state;
  invalid_state.F[0] = 2.0 * invalid_state.E;
  if(ghl_m1_compute_Jthick(params, metric, prims, &invalid_state, &Jthick, &valid)
     != ghl_error_m1_invalid_state) {
    fail_test("unrealizable Jthick state was accepted");
  }
  ghl_primitive_quantities invalid_prims = *prims;
  invalid_prims.vU[0] = NAN;
  if(ghl_m1_compute_Jthick(params, metric, &invalid_prims, state, &Jthick, &valid)
     != ghl_error_m1_invalid_state) {
    fail_test("invalid Jthick primitive velocity was accepted");
  }

  double raw_minus = 17.0, raw_plus = 18.0;
  if(ghl_m1_compute_raw_lightcone_speeds(NULL, ghl_m1_dirn0, &raw_minus, &raw_plus)
           != ghl_error_m1_null_pointer
     || ghl_m1_compute_raw_lightcone_speeds(
              metric, (ghl_m1_direction_t)3, &raw_minus, &raw_plus)
              != ghl_error_m1_invalid_state
     || ghl_m1_compute_raw_lightcone_speeds(metric, ghl_m1_dirn0, NULL, &raw_plus)
              != ghl_error_m1_null_pointer
     || ghl_m1_compute_raw_lightcone_speeds(metric, ghl_m1_dirn0, &raw_minus, NULL)
              != ghl_error_m1_null_pointer) {
    fail_test("raw light-cone speed boundary was not rejected");
  }
  ghl_metric_quantities invalid_metric = *metric;
  invalid_metric.lapse = NAN;
  if(ghl_m1_compute_raw_lightcone_speeds(
           &invalid_metric, ghl_m1_dirn0, &raw_minus, &raw_plus)
     != ghl_error_m1_invalid_metric) {
    fail_test("nonfinite raw-speed scale was accepted");
  }
  invalid_metric.lapse = 0.0;
  if(ghl_m1_compute_raw_lightcone_speeds(
           &invalid_metric, ghl_m1_dirn0, &raw_minus, &raw_plus)
     != ghl_error_m1_invalid_metric) {
    fail_test("zero raw-speed scale was accepted");
  }
  invalid_metric = *metric;
  invalid_metric.lapse = DBL_MAX;
  invalid_metric.betaU[0] = DBL_MAX;
  if(ghl_m1_compute_raw_lightcone_speeds(
           &invalid_metric, ghl_m1_dirn0, &raw_minus, &raw_plus)
     != ghl_error_m1_invalid_metric) {
    fail_test("overflowing raw light-cone speed was accepted");
  }
  invalid_metric.betaU[0] = -DBL_MAX;
  if(ghl_m1_compute_raw_lightcone_speeds(
           &invalid_metric, ghl_m1_dirn0, &raw_minus, &raw_plus)
     != ghl_error_m1_invalid_metric) {
    fail_test("positive raw light-cone speed overflow was accepted");
  }
  invalid_metric = *metric;
  invalid_metric.lapse = DBL_MAX;
  invalid_metric.gammaDD[0][0] = 1.0e-100;
  invalid_metric.gammaUU[0][0] = 1.0e100;
  invalid_metric.detgamma = 1.0e-100;
  invalid_metric.sqrt_detgamma = 1.0e-50;
  if(ghl_m1_compute_raw_lightcone_speeds(
           &invalid_metric, ghl_m1_dirn0, &raw_minus, &raw_plus)
     != ghl_error_m1_invalid_metric) {
    fail_test("overflowing raw light-cone scale was accepted");
  }

  double clipped_minus = 41.0, clipped_plus = 42.0;
  if(ghl_m1_clip_hll_speeds(NAN, 1.0, &clipped_minus, &clipped_plus)
           != ghl_error_m1_invalid_state
     || ghl_m1_clip_hll_speeds(1.0, NAN, &clipped_minus, &clipped_plus)
              != ghl_error_m1_invalid_state
     || ghl_m1_clip_hll_speeds(2.0, 1.0, &clipped_minus, &clipped_plus)
              != ghl_error_m1_invalid_state
     || ghl_m1_clip_hll_speeds(-2.0, -1.0, &clipped_minus, &clipped_plus) != ghl_success
     || clipped_minus != -2.0 || clipped_plus != 0.0
     || ghl_m1_clip_hll_speeds(1.0, 2.0, &clipped_minus, &clipped_plus) != ghl_success
     || clipped_minus != 0.0 || clipped_plus != 2.0
     || ghl_m1_clip_hll_speeds(1.0, 2.0, NULL, &clipped_plus)
              != ghl_error_m1_null_pointer
     || ghl_m1_clip_hll_speeds(1.0, 2.0, &clipped_minus, NULL)
              != ghl_error_m1_null_pointer) {
    fail_test("HLL speed clipping boundary failed");
  }

  double speed_minus = 51.0, speed_plus = 52.0;
  if(ghl_m1_compute_wavespeeds(NULL, ghl_m1_dirn0, &speed_minus, &speed_plus)
           != ghl_error_m1_null_pointer
     || ghl_m1_compute_wavespeeds(metric, ghl_m1_dirn0, NULL, &speed_plus)
              != ghl_error_m1_null_pointer
     || ghl_m1_compute_wavespeeds(metric, ghl_m1_dirn0, &speed_minus, NULL)
              != ghl_error_m1_null_pointer
     || ghl_m1_compute_wavespeeds(
              metric, (ghl_m1_direction_t)3, &speed_minus, &speed_plus)
              != ghl_error_m1_invalid_state) {
    fail_test("combined wave-speed boundary failed");
  }

  const double grad[3] = { 0.2, -0.1, 0.05 };
  const double V[3] = { 0.0, 0.0, 0.0 };
  const double valid_W = 1.0;
  double corrected = 61.0;
  double a_face = 62.0;
  if(ghl_m1_compute_diffusion_flux(
           NULL, metric, ghl_m1_dirn0, 0.4, 0.1, 1.0, true, 1.0, true, grad, valid_W, V,
           1.0, 0.2, 1.0, &corrected, &a_face)
           != ghl_error_m1_null_pointer
     || corrected != 61.0 || a_face != 62.0) {
    fail_test("diffusion NULL arguments were not rejected");
  }
  corrected = 63.0;
  a_face = 64.0;
  if(ghl_m1_compute_diffusion_flux(
           params, NULL, ghl_m1_dirn0, 0.4, 0.1, 1.0, true, 1.0, true, grad, valid_W, V,
           1.0, 0.2, 1.0, &corrected, &a_face)
           != ghl_error_m1_null_pointer
     || corrected != 63.0 || a_face != 64.0) {
    fail_test("diffusion NULL metric changed outputs");
  }
  corrected = 65.0;
  a_face = 66.0;
  if(ghl_m1_compute_diffusion_flux(
           params, metric, ghl_m1_dirn0, 0.4, 0.1, 1.0, true, 1.0, true, NULL, valid_W,
           V, 1.0, 0.2, 1.0, &corrected, &a_face)
           != ghl_error_m1_null_pointer
     || corrected != 65.0 || a_face != 66.0) {
    fail_test("diffusion NULL gradient changed outputs");
  }
  corrected = 67.0;
  a_face = 68.0;
  if(ghl_m1_compute_diffusion_flux(
           params, metric, ghl_m1_dirn0, 0.4, 0.1, 1.0, true, 1.0, true, grad, valid_W,
           NULL, 1.0, 0.2, 1.0, &corrected, &a_face)
           != ghl_error_m1_null_pointer
     || corrected != 67.0 || a_face != 68.0) {
    fail_test("diffusion NULL velocity changed outputs");
  }
  a_face = 69.0;
  if(ghl_m1_compute_diffusion_flux(
           params, metric, ghl_m1_dirn0, 0.4, 0.1, 1.0, true, 1.0, true, grad, valid_W,
           V, 1.0, 0.2, 1.0, NULL, &a_face)
           != ghl_error_m1_null_pointer
     || a_face != 69.0) {
    fail_test("diffusion NULL corrected output changed optional output");
  }

  corrected = 61.0;
  a_face = 62.0;
  if(ghl_m1_compute_diffusion_flux(
           params, metric, (ghl_m1_direction_t)3, 0.4, 0.1, 1.0, true, 1.0, true, grad,
           valid_W, V, 1.0, 0.2, 1.0, &corrected, &a_face)
           != ghl_error_m1_invalid_state
     || corrected != 61.0 || a_face != 62.0) {
    fail_test("invalid diffusion direction changed outputs");
  }
  corrected = 81.0;
  a_face = 82.0;
  if(ghl_m1_compute_diffusion_flux(
           params, metric, ghl_m1_dirn0, NAN, 0.1, 1.0, true, 1.0, true, grad, valid_W,
           V, 1.0, 0.2, 1.0, &corrected, &a_face)
           != ghl_error_m1_invalid_state
     || corrected != 81.0 || a_face != 82.0) {
    fail_test("nonfinite diffusion HLL/star inputs were accepted");
  }
  corrected = 83.0;
  a_face = 84.0;
  if(ghl_m1_compute_diffusion_flux(
           params, metric, ghl_m1_dirn0, 0.4, NAN, 1.0, true, 1.0, true, grad, valid_W,
           V, 1.0, 0.2, 1.0, &corrected, &a_face)
           != ghl_error_m1_invalid_state
     || corrected != 83.0 || a_face != 84.0) {
    fail_test("nonfinite diffusion star energy changed outputs");
  }
  const double invalid_chi[] = { NAN, -1.0 };
  const double invalid_D[] = { NAN, -1.0 };
  const double invalid_delta[] = { NAN, 0.0 };
  for(int case_index = 0; case_index < 2; ++case_index) {
    corrected = 85.0;
    a_face = 86.0;
    if(ghl_m1_compute_diffusion_flux(
             params, metric, ghl_m1_dirn0, 0.4, 0.1, 1.0, true, 1.0, true, grad, valid_W,
             V, invalid_chi[case_index], 0.2, 1.0, &corrected, &a_face)
             != ghl_error_m1_invalid_state
       || corrected != 85.0 || a_face != 86.0) {
      fail_test("invalid diffusion opacity changed outputs");
    }
    corrected = 87.0;
    a_face = 88.0;
    if(ghl_m1_compute_diffusion_flux(
             params, metric, ghl_m1_dirn0, 0.4, 0.1, 1.0, true, 1.0, true, grad, valid_W,
             V, 1.0, invalid_D[case_index], 1.0, &corrected, &a_face)
             != ghl_error_m1_invalid_state
       || corrected != 87.0 || a_face != 88.0) {
      fail_test("invalid diffusion coefficient changed outputs");
    }
    corrected = 89.0;
    a_face = 90.0;
    if(ghl_m1_compute_diffusion_flux(
             params, metric, ghl_m1_dirn0, 0.4, 0.1, 1.0, true, 1.0, true, grad, valid_W,
             V, 1.0, 0.2, invalid_delta[case_index], &corrected, &a_face)
             != ghl_error_m1_invalid_state
       || corrected != 89.0 || a_face != 90.0) {
      fail_test("invalid diffusion cell width changed outputs");
    }
  }

  corrected = 71.0;
  a_face = 72.0;
  if(ghl_m1_compute_diffusion_flux(
           params, metric, ghl_m1_dirn0, 0.4, 0.1, 1.0, true, 1.0, true, grad, valid_W,
           V, DBL_MAX, 0.2, DBL_MAX, &corrected, &a_face)
           != ghl_success
     || a_face != 0.0) {
    fail_test("large optical depth did not reach the thick limit");
  }
  check_close(corrected, -0.2 * grad[0], "thick-limit diffusion flux");

  ghl_metric_quantities small_lapse = *metric;
  small_lapse.lapse = 0x1p-400;
  const double large_gradient[3] = { 0x1p600 };
  if(ghl_m1_compute_diffusion_flux(
           params, &small_lapse, ghl_m1_dirn0, 0.0, 1.0, 1.0, true, 1.0, true,
           large_gradient, valid_W, V, 1.0, 0x1p600, 1000.0, &corrected, NULL)
           != ghl_success
     || corrected != -0x1p800) {
    fail_test("lapse-scaled diffusion flux lost a finite gradient contribution");
  }

  const bool validity_cases[3] = { false, true, true };
  const double J_cases[3] = { 1.0, NAN, 0.0 };
  for(int case_index = 0; case_index < 3; ++case_index) {
    if(ghl_m1_compute_diffusion_flux(
             params, metric, ghl_m1_dirn0, 0.4, 0.1, J_cases[case_index],
             validity_cases[case_index], 1.0, true, grad, valid_W, V, 1.0, 0.2, 1.0,
             &corrected, &a_face)
             != ghl_success
       || corrected != 0.4 || a_face != 1.0
       || ghl_m1_compute_diffusion_flux(
                params, metric, ghl_m1_dirn0, 0.4, 0.1, 1.0, true, J_cases[case_index],
                validity_cases[case_index], grad, valid_W, V, 1.0, 0.2, 1.0, &corrected,
                &a_face)
                != ghl_success
       || corrected != 0.4 || a_face != 1.0) {
      fail_test("invalid Jthick validity did not take the no-op path");
    }
  }

  // Each early successful return also supports an omitted blend output.
  for(int no_op = 0; no_op < 3; ++no_op) {
    corrected = 17.0;
    if(ghl_m1_compute_diffusion_flux(
             params, metric, ghl_m1_dirn0, 0.4, 0.1, 1.0, no_op != 1, 1.0, true, grad,
             no_op == 2 ? NAN : valid_W, V, no_op == 0 ? 0.0 : 1.0, 0.2, 1.0, &corrected,
             NULL)
             != ghl_success
       || corrected != 0.4) {
      fail_test("diffusion no-op requires optional blend output");
    }
  }

  const double bad_grad[3] = { NAN, 0.0, 0.0 };
  corrected = 73.0;
  a_face = 74.0;
  if(ghl_m1_compute_diffusion_flux(
           params, metric, ghl_m1_dirn0, 0.4, 0.1, 1.0, true, 1.0, true, bad_grad,
           valid_W, V, 1.0, 0.2, 1.0, &corrected, &a_face)
           != ghl_error_m1_invalid_state
     || corrected != 73.0 || a_face != 74.0) {
    fail_test("nonfinite diffusion gradient was accepted");
  }
  const double huge_grad[3] = { 2.0, 0.0, 0.0 };
  corrected = 65.0;
  a_face = 66.0;
  if(ghl_m1_compute_diffusion_flux(
           params, metric, ghl_m1_dirn0, 0.4, 0.1, 1.0, true, 1.0, true, huge_grad,
           valid_W, V, 1.0, DBL_MAX, 1.0, &corrected, &a_face)
           != ghl_error_m1_invalid_state
     || corrected != 65.0 || a_face != 66.0) {
    fail_test("overflowing diffusion asymptotic flux changed outputs");
  }
  ghl_metric_quantities huge_volume_metric = *metric;
  huge_volume_metric.gammaDD[0][0] = 4.0;
  huge_volume_metric.gammaUU[0][0] = 0.25;
  huge_volume_metric.detgamma = 4.0;
  huge_volume_metric.sqrt_detgamma = 2.0;
  huge_volume_metric.betaU[0] = -2.0;
  corrected = 75.0;
  a_face = 76.0;
  if(ghl_m1_compute_diffusion_flux(
           params, &huge_volume_metric, ghl_m1_dirn0, 0.4, DBL_MAX, 1.0, true, 1.0, true,
           grad, valid_W, V, 1.0, 0.2, 1.0, &corrected, &a_face)
           != ghl_error_m1_invalid_state
     || corrected != 75.0 || a_face != 76.0) {
    fail_test("overflowing diffusion volume flux was accepted");
  }

  if(ghl_m1_compute_diffusion_flux(
           params, metric, ghl_m1_dirn0, 0.4, 0.1, 1.0, true, 1.0, true, grad, NAN, V,
           1.0, 0.2, 1.0, &corrected, &a_face)
           != ghl_success
     || corrected != 0.4 || a_face != 1.0
     || ghl_m1_compute_diffusion_flux(
              params, metric, ghl_m1_dirn0, 0.4, 0.1, 1.0, true, 1.0, true, grad, 0.5, V,
              1.0, 0.2, 1.0, &corrected, &a_face)
              != ghl_success
     || corrected != 0.4 || a_face != 1.0) {
    fail_test("invalid face Lorentz factor did not take no-op path");
  }
  const double superluminal_V[3] = { DBL_MAX, 0.0, 0.0 };
  if(ghl_m1_compute_diffusion_flux(
           params, metric, ghl_m1_dirn0, 0.4, 0.1, 1.0, true, 1.0, true, grad, 1.0,
           superluminal_V, 1.0, 0.2, 1.0, &corrected, &a_face)
           != ghl_success
     || corrected != 0.4 || a_face != 1.0) {
    fail_test("nonfinite face velocity norm did not take no-op path");
  }
  const double bad_velocity_component[3] = { NAN, 0.0, 0.0 };
  if(ghl_m1_compute_diffusion_flux(
           params, metric, ghl_m1_dirn0, 0.4, 0.1, 1.0, true, 1.0, true, grad, 1.0,
           bad_velocity_component, 1.0, 0.2, 1.0, &corrected, &a_face)
           != ghl_success
     || corrected != 0.4 || a_face != 1.0) {
    fail_test("nonfinite face velocity component did not take no-op path");
  }
  const double moving_velocity[3] = { 0.2, 0.1, 0.0 };
  const double moving_W = 1.0 / sqrt(1.0 - 0.2 * 0.2 - 0.1 * 0.1);
  double corrected_without_a = NAN;
  double corrected_with_a = NAN;
  double observed_a = NAN;
  if(ghl_m1_compute_diffusion_flux(
           params, metric, ghl_m1_dirn0, 0.4, 0.1, 1.0, true, 1.0, true, grad, moving_W,
           moving_velocity, 1.0, 0.2, 1.0, &corrected_without_a, NULL)
           != ghl_success
     || ghl_m1_compute_diffusion_flux(
              params, metric, ghl_m1_dirn0, 0.4, 0.1, 1.0, true, 1.0, true, grad,
              moving_W, moving_velocity, 1.0, 0.2, 1.0, &corrected_with_a, &observed_a)
              != ghl_success
     || !isfinite(corrected_without_a) || !isfinite(corrected_with_a)
     || !isfinite(observed_a) || corrected_without_a != corrected_with_a) {
    fail_test("optional diffusion a_face output changed the flux");
  }
  corrected = 77.0;
  a_face = 78.0;
  if(ghl_m1_compute_diffusion_flux(
           params, metric, ghl_m1_dirn0, 0.4, 0.1, DBL_MAX, true, DBL_MAX, true, grad,
           moving_W, moving_velocity, 1.0, 0.2, 1.0, &corrected, &a_face)
     != ghl_success) {
    fail_test("finite Jthick average was rejected");
  }
  check_close(
        corrected / DBL_MAX,
        -expm1(-1.0) * (4.0 / 3.0) * moving_W * moving_W * moving_velocity[0],
        "large Jthick advective flux");

  ghl_m1_neutrino_rates rates = { 0 };
  rates.kappa_tr = 1.0;
  corrected = 79.0;
  a_face = 80.0;
  if(ghl_m1_compute_neutrino_diffusion_flux(
           params, metric, ghl_m1_dirn0, 0.4, 0.1, 1.0, true, 1.0, true, grad, valid_W,
           V, NULL, 0.2, 1.0, &corrected, &a_face)
           != ghl_error_m1_null_pointer
     || corrected != 79.0 || a_face != 80.0) {
    fail_test("neutrino diffusion NULL rates were accepted");
  }
  if(ghl_m1_compute_neutrino_diffusion_flux(
           params, metric, ghl_m1_dirn0, 0.4, 0.1, 1.0, true, 1.0, true, grad, valid_W,
           V, &rates, 0.2, 1.0, &corrected, &a_face)
     != ghl_success) {
    fail_test("valid neutrino diffusion wrapper failed");
  }
  corrected = 67.0;
  a_face = 68.0;
  if(ghl_m1_compute_neutrino_diffusion_flux(
           params, metric, (ghl_m1_direction_t)3, 0.4, 0.1, 1.0, true, 1.0, true, grad,
           valid_W, V, &rates, 0.2, 1.0, &corrected, &a_face)
           != ghl_error_m1_invalid_state
     || corrected != 67.0 || a_face != 68.0) {
    fail_test("invalid neutrino diffusion direction changed outputs");
  }
  const double wrapper_huge_grad[3] = { 2.0, 0.0, 0.0 };
  corrected = 69.0;
  a_face = 70.0;
  if(ghl_m1_compute_neutrino_diffusion_flux(
           params, metric, ghl_m1_dirn0, 0.4, 0.1, 1.0, true, 1.0, true,
           wrapper_huge_grad, valid_W, V, &rates, DBL_MAX, 1.0, &corrected, &a_face)
           != ghl_error_m1_invalid_state
     || corrected != 69.0 || a_face != 70.0) {
    fail_test("overflowing neutrino diffusion flux changed outputs");
  }
}

/* E, F_i, lapse, beta^i, gammaDD[9] row-major, and coordinate velocity. */
enum { jthick_fixture_input_count = 20 };

static int setup_jthick_fixture_state(
      const double input[jthick_fixture_input_count],
      ghl_metric_quantities *restrict metric,
      ghl_primitive_quantities *restrict prims,
      ghl_m1_rad_state *restrict rad_state) {
  ghl_initialize_metric(
        input[4], input[5], input[6], input[7], input[8], input[9], input[10], input[12],
        input[13], input[16], metric);
  *prims = (ghl_primitive_quantities){ 0 };
  for(int i = 0; i < 3; ++i) {
    prims->vU[i] = input[17 + i];
  }
  double V_con[3];
  for(int i = 0; i < 3; ++i) {
    V_con[i] = (prims->vU[i] + metric->betaU[i]) / metric->lapse;
  }
  double v2 = 0.0;
  for(int i = 0; i < 3; ++i) {
    for(int j = 0; j < 3; ++j) {
      v2 += metric->gammaDD[i][j] * V_con[i] * V_con[j];
    }
  }
  if(!isfinite(v2) || v2 < 0.0 || v2 >= 1.0) {
    return 0;
  }
  prims->u0 = 1.0 / (metric->lapse * sqrt(1.0 - v2));
  *rad_state
        = (ghl_m1_rad_state){ .E = input[0], .F = { input[1], input[2], input[3] } };
  return 1;
}

static void check_jthick_thcm1_fixtures(
      const ghl_m1_parameters *restrict params,
      const char *restrict fixture_path) {
  static const char *const expected_case_ids[] = {
    "rngpkt-v2-rd-radiation-seed-v1-0000-a00", "rngpkt-v2-rd-radiation-seed-v1-0000-a01",
    "rngpkt-v2-rd-radiation-seed-v1-0000-a02", "rngpkt-v2-rd-radiation-seed-v1-0001-a00",
    "rngpkt-v2-rd-radiation-seed-v1-0001-a01", "rngpkt-v2-rd-radiation-seed-v1-0001-a02"
  };
  const size_t expected_case_count
        = sizeof(expected_case_ids) / sizeof(expected_case_ids[0]);
  m1_thcm1_fixture_collection fixtures = { 0 };
  char error[M1_THCM1_FIXTURE_TEXT_MAX] = { 0 };
  if(!m1_thcm1_fixture_load(
           fixture_path, "jthick", jthick_fixture_input_count, 1, &fixtures, error,
           sizeof(error))) {
    ghl_error("%s: %s\n", fixture_path, error);
  }
  if(strcmp(fixtures.policy, "pointwise_a1_a2_v1") != 0) {
    ghl_error("unrecognized Jthick fixture comparison policy\n");
  }
  if(fixtures.record_count != expected_case_count) {
    ghl_error("Jthick fixture does not contain the six seeded radiation pairs\n");
  }

  for(size_t i = 0; i < fixtures.record_count; ++i) {
    const m1_thcm1_fixture_record *record = &fixtures.records[i];
    if(strcmp(record->case_id, expected_case_ids[i]) != 0
       || !m1_thcm1_fixture_pair_id_matches_case_suffix(record, "-pair")
       || strcmp(record->origin, "seeded") != 0
       || strcmp(record->family, "radiation") != 0
       || strcmp(record->perturbation, "radiation.E") != 0
       || record->sensitivity_start != 0 || record->sensitivity_count != 1) {
      ghl_error("Jthick fixture pair metadata differs at %zu\n", i);
    }

    const double normalization
          = fmax(fabs(record->baseline_input[0]), fabs(record->perturbed_input[0]));
    if(normalization != record->normalization[0]) {
      ghl_error("Jthick fixture normalization differs from its input at %zu\n", i);
    }

    const double *inputs[2] = { record->baseline_input, record->perturbed_input };
    const char *const labels[2] = { "baseline", "perturbed" };
    double actual[2] = { NAN, NAN };
    for(int state_index = 0; state_index < 2; ++state_index) {
      ghl_metric_quantities metric;
      ghl_primitive_quantities prims;
      ghl_m1_rad_state rad_state;
      if(!setup_jthick_fixture_state(inputs[state_index], &metric, &prims, &rad_state)) {
        ghl_error(
              "Jthick fixture %s state is not an admissible primitive state: %s\n",
              labels[state_index], record->case_id);
      }
      bool valid = false;
      const ghl_error_codes_t jthick_error = ghl_m1_compute_Jthick(
            params, &metric, &prims, &rad_state, &actual[state_index], &valid);
      if(jthick_error != ghl_success || !valid || !isfinite(actual[state_index])) {
        ghl_error(
              "Jthick fixture %s evaluation failed: %s error=%d actual=%.17g valid=%d\n",
              labels[state_index], record->case_id, jthick_error, actual[state_index],
              valid);
      }
    }
    const double computed_normalization[1] = { normalization };
    m1_thcm1_fixture_comparison_report report = { 0 };
    char compare_error[M1_THCM1_FIXTURE_TEXT_MAX] = { 0 };
    if(!m1_thcm1_fixture_compare_paired(
             record, computed_normalization, actual, actual + 1, &report, compare_error,
             sizeof(compare_error))) {
      ghl_error(
            "Jthick fixture paired comparison failed: %s gate=%s component=%zu\n",
            compare_error, report.gate != NULL ? report.gate : "unknown",
            report.component);
    }
  }
  ghl_info(
        "unit_test_m1_diffusion_flux: %zu baseline/perturbed THC_M1 Jthick pairs "
        "passed baseline, perturbed, and response comparisons\n",
        fixtures.record_count);
  m1_thcm1_fixture_free(&fixtures);
}

static void check_shifted_diffusion(const ghl_m1_parameters *params) {
  ghl_metric_quantities metric;
  ghl_initialize_metric(15, 8, 0, 0, 1, 0, 0, 1, 0, 1, &metric);
  const double velocity[3] = { 0.5, 0.5, 0.5 };
  // With W=2 the advective flux is 8J/3. Exercise a subnormal
  // advection, a subnormal lapse product and exact shift cancellation.
  const double rest[3] = { 0 };
  const double grad[3] = { 1 };
  double result;
  metric.betaU[0] = 0;
  M1_TEST_CHECK(
        ghl_m1_compute_diffusion_flux(
              params, &metric, ghl_m1_dirn0, 0, 1, 1, true, 1, true, rest, 1, rest, 1000,
              1, 1, &result, NULL)
        == ghl_success);
  M1_TEST_CHECK(result == 0);
  metric.lapse = 0x1p600;
  M1_TEST_CHECK(
        ghl_m1_compute_diffusion_flux(
              params, &metric, ghl_m1_dirn0, 0, 1, 0x1.8p-1039, true, 0x1.8p-1039, true,
              rest, 2, velocity, 1000, 0, 1, &result, NULL)
        == ghl_success);
  M1_TEST_CHECK(result == 0x1p-437);
  metric.lapse = 0x1p-600;
  metric.sqrt_detgamma = 0x1p500;
  for(int i = 0; i < 2; ++i) {
    const double D = i ? 0x1p-500 : 0x1p-1040;
    M1_TEST_CHECK(
          ghl_m1_compute_diffusion_flux(
                params, &metric, ghl_m1_dirn0, 0, 1, 1, true, 1, true, grad, 1, rest,
                1000, D, 1, &result, NULL)
          == ghl_success);
    M1_TEST_CHECK(result == -0x1p-100 * D);
  }
  metric.sqrt_detgamma = 1;
  metric.lapse = 1;
  metric.betaU[0] = -1;
  M1_TEST_CHECK(
        ghl_m1_compute_diffusion_flux(
              params, &metric, ghl_m1_dirn0, 0, 1, 1, true, 1, true, grad, 1, rest, 1000,
              1, 1, &result, NULL)
        == ghl_success);
  M1_TEST_CHECK(result == 0);
  // Overflow in alpha F_adv is offset by the small volume.
  metric.lapse = 0x1p1022;
  metric.betaU[0] = 0;
  metric.sqrt_detgamma = 0.125;
  M1_TEST_CHECK(
        ghl_m1_compute_diffusion_flux(
              params, &metric, ghl_m1_dirn0, 0, 15, 3, true, 3, true, grad, 2, velocity,
              1000, DBL_MIN / 8, 1, &result, NULL)
        == ghl_success);
  M1_TEST_CHECK(result == 0x1p1022);
  ghl_initialize_metric(15, 8, 0, 0, 1, 0, 0, 1, 0, 1, &metric);
  // W = 2, J = 3 gives F_adv = 8 and E = 15. The shift cancels
  // advection, leaving only -alpha W D (1 + Vx^2) grad_x J.
  for(int sign = -1; sign <= 1; ++sign) {
    const double gradient[3] = { sign, 0, 0 };
    double flux;
    M1_TEST_CHECK(
          ghl_m1_compute_diffusion_flux(
                params, &metric, ghl_m1_dirn0, 0, 15, 3, true, 3, true, gradient, 2,
                velocity, 1e18, 1.0 / 3e18, 1, &flux, NULL)
          == ghl_success);
    M1_TEST_REQUIRE_CLOSE(flux, -sign * 1.25e-17, 1e-14, 0, "shifted diffusion", sign);
  }
}

int main(int argc, char **argv) {
  const char *jthick_fixture_path = NULL;
  if(argc == 3 && strcmp(argv[1], "--fixture") == 0 && argv[2][0] != '\0') {
    jthick_fixture_path = argv[2];
  }
  else if(argc != 1) {
    ghl_error("Usage: %s [--fixture PATH]\n", argv[0]);
  }
  const ghl_m1_neutrino_state *volatile no_state = NULL;
  double rejected_J = -1.0;
  bool rejected_valid = true;
  if(ghl_m1_compute_neutrino_Jthick(
           NULL, NULL, NULL, no_state, &rejected_J, &rejected_valid)
           != ghl_error_m1_null_pointer
     || rejected_J != -1.0 || !rejected_valid) {
    fail_test("NULL neutrino state did not preserve Jthick outputs");
  }
  ghl_m1_parameters params = { 0 };
  if(ghl_m1_initialize(1.0e-10, 0.1, 0.25, 1.0e-6, 1.0e-12, 20, 1.0e-10, &params)
     != ghl_success) {
    fail_test("M1 initialization failed");
  }

  check_shifted_diffusion(&params);
  ghl_metric_quantities flat_metric;
  m1_setup_flat_metric(&flat_metric);
  ghl_primitive_quantities static_prims;
  setup_primitives(&static_prims, 0.0, 0.0, 0.0);
  const ghl_m1_rad_state static_state = { .E = 1.2, .F = { 0.2, 0.1, 0.0 } };
  double Jthick = NAN;
  bool valid = false;
  if(ghl_m1_compute_Jthick(
           &params, &flat_metric, &static_prims, &static_state, &Jthick, &valid)
           != ghl_success
     || !valid) {
    fail_test("static Jthick computation failed");
  }
  check_close(Jthick, static_state.E, "static Jthick should equal E");

  ghl_primitive_quantities moving_prims;
  setup_primitives(&moving_prims, 0.2, 0.1, 0.0);
  double moving_J = NAN;
  bool moving_valid = false;
  if(ghl_m1_compute_neutrino_Jthick(
           &params, &flat_metric, &moving_prims,
           (const ghl_m1_neutrino_state *)&(const ghl_m1_neutrino_state){
                 .N = 0.4,
                 .E = static_state.E,
                 .F = { static_state.F[0], static_state.F[1], static_state.F[2] } },
           &moving_J, &moving_valid)
           != ghl_success
     || !moving_valid) {
    fail_test("moving Jthick computation failed");
  }
  const double W2 = 1.0 / (1.0 - 0.2 * 0.2 - 0.1 * 0.1);
  const double FdotV = static_state.F[0] * 0.2 + static_state.F[1] * 0.1;
  const double expected_moving_J
        = 3.0 / (2.0 * W2 + 1.0)
          * ((2.0 * W2 - 1.0) * static_state.E - 2.0 * W2 * FdotV);
  check_close(moving_J, expected_moving_J, "moving Jthick formula failed");

  double D_face = NAN;
  if(ghl_m1_compute_harmonic_diffusion_coefficient(1.0, 2.0, &D_face) != ghl_success) {
    fail_test("harmonic diffusion coefficient failed");
  }
  check_close(D_face, 2.0 / 9.0, "harmonic diffusion coefficient mismatch");
  if(ghl_m1_compute_harmonic_diffusion_coefficient(DBL_MAX, DBL_MAX, &D_face)
           != ghl_success
     || D_face != (1.0 / 3.0) / DBL_MAX) {
    fail_test("representable harmonic coefficient was rejected at DBL_MAX opacity");
  }
  if(ghl_m1_compute_harmonic_diffusion_coefficient(1.0e-200, 1.0e-200, &D_face)
           != ghl_success
     || !m1_nearly_equal(D_face, 1.0 / (3.0e-200), 3.0e-12, 0.0)) {
    fail_test("harmonic coefficient overflowed before finite division");
  }
  const double subnormal_product_opacity = 2.7777777777777778e161;
  if(ghl_m1_compute_harmonic_diffusion_coefficient(
           subnormal_product_opacity, subnormal_product_opacity, &D_face)
           != ghl_success
     || !m1_nearly_equal(D_face / 1.2e-162, 1.0, 2.0e-15, 0.0)) {
    fail_test("subnormal intermediate product distorted the harmonic coefficient");
  }
  D_face = 17.0;
  if(ghl_m1_compute_harmonic_diffusion_coefficient(0.0, 2.0, &D_face)
           != ghl_error_m1_invalid_state
     || D_face != 17.0) {
    fail_test("invalid harmonic coefficient was not transactional");
  }

  const double grad[3] = { 0.3, 0.0, 0.0 };
  const double V_static[3] = { 0.0, 0.0, 0.0 };
  double corrected = NAN;
  double a_face = NAN;
  if(ghl_m1_compute_diffusion_flux(
           &params, &flat_metric, ghl_m1_dirn0, 0.7, 0.06, 0.8, true, 0.92, true, grad,
           1.0, V_static, 0.4, 1.0 / 6.0, 0.5, &corrected, &a_face)
           != ghl_success
     || corrected != 0.7 || a_face != 1.0) {
    fail_test("below-threshold diffusion gate was not an exact no-op");
  }

  // At the threshold the active branch is selected, including E_floor in the
  // shift term. Check the full blend against the reference value.
  if(ghl_m1_compute_diffusion_flux(
           &params, &flat_metric, ghl_m1_dirn0, 0.7, 0.06, 0.8, true, 0.92, true, grad,
           1.0, V_static, 0.5, 1.0 / 6.0, 0.5, &corrected, &a_face)
     != ghl_success) {
    fail_test("threshold diffusion branch failed");
  }
  double expected_a = NAN;
  const double expected = expected_diffusion_flux(
        &params, &flat_metric, 0, 0.7, 0.06, 0.8, 0.92, grad, 1.0, V_static, 0.5,
        1.0 / 6.0, 0.5, &expected_a);
  check_close(a_face, expected_a, "threshold blend factor mismatch");
  check_close(corrected, expected, "threshold corrected flux mismatch");

  ghl_metric_quantities curved_metric;
  m1_setup_metric_anchor_B(&curved_metric);
  for(int direction = ghl_m1_dirn0; direction <= ghl_m1_dirn2; ++direction) {
    double delta_l = NAN;
    if(ghl_m1_compute_face_normal_delta_l(
             &curved_metric, (ghl_m1_direction_t)direction, 0.5, &delta_l)
       != ghl_success) {
      fail_test("face-normal proper thickness failed");
    }
    check_close(
          delta_l, 0.5 / sqrt(curved_metric.gammaUU[direction][direction]),
          "face-normal proper thickness mismatch");
  }
  double unchanged_delta_l = 19.0;
  if(ghl_m1_compute_face_normal_delta_l(
           &curved_metric, (ghl_m1_direction_t)3, 0.5, &unchanged_delta_l)
           != ghl_error_m1_invalid_state
     || unchanged_delta_l != 19.0) {
    fail_test("invalid face direction was not transactional");
  }

  const double V_moving[3] = { 0.2, 0.1, 0.0 };
  const double W_moving
        = 1.0 / sqrt(1.0 - ghl_compute_vec2_from_vec3D(curved_metric.gammaDD, V_moving));
  const double moving_grad[3] = { 0.3, -0.12, 0.07 };
  if(ghl_m1_compute_diffusion_flux(
           &params, &curved_metric, ghl_m1_dirn0, 0.22, 0.8, 0.8, true, 0.92, true,
           moving_grad, W_moving, V_moving, 1.4, 0.20, 0.5, &corrected, &a_face)
     != ghl_success) {
    fail_test("moving active diffusion branch failed");
  }
  const double moving_expected = expected_diffusion_flux(
        &params, &curved_metric, 0, 0.22, 0.8, 0.8, 0.92, moving_grad, W_moving,
        V_moving, 1.4, 0.20, 0.5, &expected_a);
  check_close(a_face, expected_a, "moving blend factor mismatch");
  check_close(corrected, moving_expected, "moving corrected flux mismatch");

  // An invalid face velocity must leave the flux unchanged.
  const double invalid_V[3] = { 1.0, 0.0, 0.0 };
  if(ghl_m1_compute_diffusion_flux(
           &params, &flat_metric, ghl_m1_dirn0, 0.42, 1.0, 0.8, true, 0.9, true, grad,
           1.0, invalid_V, 1.0, 0.2, 1.0, &corrected, &a_face)
           != ghl_success
     || corrected != 0.42 || a_face != 1.0) {
    fail_test("invalid face velocity did not take the documented no-op path");
  }
  // An indefinite face metric makes the quadratic contraction negative, so
  // the velocity check must reject a negative norm.
  ghl_metric_quantities indefinite_metric = flat_metric;
  indefinite_metric.gammaDD[0][0] = -1.0;
  indefinite_metric.gammaUU[0][0] = -1.0;
  if(ghl_m1_compute_diffusion_flux(
           &params, &indefinite_metric, ghl_m1_dirn0, 0.42, 1.0, 0.8, true, 0.9, true,
           grad, 1.0, invalid_V, 1.0, 0.2, 1.0, &corrected, &a_face)
           != ghl_success
     || corrected != 0.42 || a_face != 1.0) {
    fail_test("indefinite face metric did not take the no-op path");
  }

  ghl_m1_neutrino_rates rates = { 0 };
  rates.kappa_tr = 0.5;
  if(ghl_m1_compute_neutrino_diffusion_flux(
           &params, &flat_metric, ghl_m1_dirn0, 0.7, 0.06, 0.8, true, 0.92, true, grad,
           1.0, V_static, &rates, 1.0 / 6.0, 0.5, &corrected, &a_face)
     != ghl_success) {
    fail_test("neutrino diffusion wrapper failed");
  }
  check_close(corrected, expected, "neutrino diffusion wrapper mismatch");

  double rejected = 37.0;
  if(ghl_m1_compute_diffusion_flux(
           &params, &flat_metric, ghl_m1_dirn0, NAN, 0.1, 0.8, true, 0.9, true, grad,
           1.0, V_static, 0.5, 0.2, 0.5, &rejected, NULL)
           != ghl_error_m1_invalid_state
     || rejected != 37.0) {
    fail_test("invalid diffusion input was not transactional");
  }

  check_diffusion_transport_boundaries(
        &params, &flat_metric, &static_prims, &static_state);
  // Static thermal equilibrium has constant lapse^4 J.
  const double grad_log_lapse[3] = { 0.1, 0, 0 };
  const double equilibrium_grad[3] = { -0.4, 0, 0 };
  ghl_abort_if_error(ghl_m1_compute_static_diffusion_flux(
        &params, &flat_metric, ghl_m1_dirn0, 0, 1, 1, true, 1, true, equilibrium_grad,
        grad_log_lapse, 100, 1.0 / 300, 1, &corrected, NULL));
  check_close(corrected, 0, "static equilibrium energy flux");
  const double uniform_J[3] = { 0 };
  ghl_abort_if_error(ghl_m1_compute_static_diffusion_flux(
        &params, &flat_metric, ghl_m1_dirn0, 0, 1, 1, true, 1, true, uniform_J,
        grad_log_lapse, 100, 1.0 / 300, 1, &corrected, NULL));
  check_close(corrected, -0.4 / 300, "static acceleration energy flux");
  const struct {
    double flux, energy, opacity, diffusion, width;
  } invalid_face[] = { { NAN, 1, 1, 1, 1 }, { 1, NAN, 1, 1, 1 }, { 1, 1, NAN, 1, 1 },
                       { 1, 1, -1, 1, 1 },  { 1, 1, 1, NAN, 1 }, { 1, 1, 1, -1, 1 },
                       { 1, 1, 1, 1, NAN }, { 1, 1, 1, 1, 0 } };
  for(size_t i = 0; i < sizeof invalid_face / sizeof *invalid_face; ++i) {
    corrected = 17;
    a_face = 19;
    if(ghl_m1_compute_static_diffusion_flux(
             &params, &flat_metric, ghl_m1_dirn0, invalid_face[i].flux,
             invalid_face[i].energy, 1, true, 1, true, uniform_J, grad_log_lapse,
             invalid_face[i].opacity, invalid_face[i].diffusion, invalid_face[i].width,
             &corrected, &a_face)
             != ghl_error_m1_invalid_state
       || corrected != 17 || a_face != 19) {
      fail_test("invalid static face data changed outputs");
    }
  }

  for(int missing = 0; missing < 5; ++missing) {
    corrected = 17;
    a_face = 19;
    if(ghl_m1_compute_static_diffusion_flux(
             missing == 0 ? NULL : &params, missing == 1 ? NULL : &flat_metric,
             ghl_m1_dirn0, 0, 1, 1, true, 1, true, missing == 2 ? NULL : uniform_J,
             missing == 3 ? NULL : grad_log_lapse, 100, 1.0 / 300, 1,
             missing == 4 ? NULL : &corrected, &a_face)
             != ghl_error_m1_null_pointer
       || corrected != 17 || a_face != 19) {
      fail_test("missing static diffusion argument changed outputs");
    }
  }

  M1_TEST_CHECK(
        ghl_m1_compute_static_diffusion_flux(
              &params, &flat_metric, (ghl_m1_direction_t)3, 0, 1, 1, true, 1, true,
              uniform_J, grad_log_lapse, 100, 1.0 / 300, 1, &corrected, &a_face)
        == ghl_error_m1_invalid_state);
  M1_TEST_CHECK(corrected == 17 && a_face == 19);
  // Thin faces and faces without two thick states keep the hyperbolic flux.
  const struct {
    double opacity, left, right;
    bool left_valid, right_valid, return_blend;
  } faces[] = { { 0, 1, 1, true, true, false },    { 0, 1, 1, true, true, true },
                { 100, 1, 1, false, true, false }, { 100, 1, 1, true, false, true },
                { 100, NAN, 1, true, true, true }, { 100, 1, NAN, true, true, true },
                { 100, 0, 1, true, true, true },   { 100, 1, 0, true, true, true } };
  for(size_t i = 0; i < sizeof faces / sizeof *faces; ++i) {
    a_face = 19;
    ghl_abort_if_error(ghl_m1_compute_static_diffusion_flux(
          &params, &flat_metric, ghl_m1_dirn0, 0.7, 1, faces[i].left,
          faces[i].left_valid, faces[i].right, faces[i].right_valid, uniform_J,
          grad_log_lapse, faces[i].opacity, 1.0 / 300, 1, &corrected,
          faces[i].return_blend ? &a_face : NULL));
    check_close(corrected, 0.7, "static hyperbolic flux");
    if(faces[i].return_blend) {
      check_close(a_face, 1, "static hyperbolic blend");
    }
  }
  const double bad_gradient[3] = { 0, NAN, 0 };
  for(int i = 0; i < 2; ++i) {
    corrected = 17;
    a_face = 19;
    if(ghl_m1_compute_static_diffusion_flux(
             &params, &flat_metric, ghl_m1_dirn0, 0, 1, 1, true, 1, true,
             i == 0 ? bad_gradient : uniform_J, i == 1 ? bad_gradient : grad_log_lapse,
             100, 1.0 / 300, 1, &corrected, &a_face)
             != ghl_error_m1_invalid_state
       || corrected != 17 || a_face != 19) {
      fail_test("invalid static diffusion gradient changed outputs");
    }
  }
  const double unit_gradient[3] = { 1, 0, 0 };
  const double large_J = .45 * DBL_MAX;
  ghl_abort_if_error(ghl_m1_compute_static_diffusion_flux(
        &params, &flat_metric, ghl_m1_dirn0, 0, large_J, large_J, true, large_J, true,
        uniform_J, unit_gradient, 100, 1.0 / 300, 1, &corrected, NULL));
  check_close(corrected / large_J, -4.0 / 300, "scaled static acceleration flux");

  // The force is finite but doubling it would exceed the flux range.
  const double large_gradient[3] = { DBL_MAX, 0., 0. };
  corrected = 17.;
  M1_TEST_CHECK(
        ghl_m1_compute_static_diffusion_flux(
              &params, &flat_metric, ghl_m1_dirn0, 0., 1., 1., true, 1., true,
              large_gradient, uniform_J, 1000., 2., 1., &corrected, NULL)
        == ghl_error_m1_invalid_state);
  M1_TEST_CHECK(corrected == 17.);
  // A tiny lapse underflows alpha*F_diff before the volume restores it.
  ghl_metric_quantities stretched;
  ghl_initialize_metric(
        0x1p-1000, 0., 0., 0., 1., 0., 0., 0x1p100, 0., 0x1p100, &stretched);
  ghl_abort_if_error(ghl_m1_compute_static_diffusion_flux(
        &params, &stretched, ghl_m1_dirn0, 0., 1., 1., true, 1., true, unit_gradient,
        uniform_J, 1000., 0x1p-80, 1., &corrected, NULL));
  M1_TEST_CHECK(corrected == -0x1p-980);
  // The same volume also restores a subnormal diffusion coefficient.
  stretched.lapse = .5;
  ghl_abort_if_error(ghl_m1_compute_static_diffusion_flux(
        &params, &stretched, ghl_m1_dirn0, 0., 1., 1., true, 1., true, unit_gradient,
        uniform_J, 1000., 0x1p-1033, 1., &corrected, NULL));
  M1_TEST_CHECK(corrected == -0x1p-934);
  // Exact cancellation with the shift should give zero flux in this direction.
  stretched = flat_metric;
  stretched.betaU[0] = -.25;
  ghl_abort_if_error(ghl_m1_compute_static_diffusion_flux(
        &params, &stretched, ghl_m1_dirn0, 0., 1., 1., true, 1., true, unit_gradient,
        uniform_J, 1000., .25, 1., &corrected, NULL));
  M1_TEST_CHECK(corrected == 0.);
  // The shift flux exceeds DBL_MAX. A tiny diffusion flux cannot offset
  // it, and a large acceleration flux in the same direction adds to it.
  stretched.betaU[0] = 2.;
  const struct {
    double J, D;
    const double *grad_lapse;
  } overflowing[] = { { 1., DBL_MIN / 2., uniform_J }, { DBL_MAX, 1., unit_gradient } };
  for(size_t i = 0; i < sizeof overflowing / sizeof *overflowing; ++i) {
    corrected = 17.;
    M1_TEST_CHECK(
          ghl_m1_compute_static_diffusion_flux(
                &params, &stretched, ghl_m1_dirn0, 0., DBL_MAX, overflowing[i].J, true,
                overflowing[i].J, true, unit_gradient, overflowing[i].grad_lapse, 1000.,
                overflowing[i].D, 1., &corrected, NULL)
          == ghl_error_m1_invalid_state);
    M1_TEST_CHECK(corrected == 17.);
  }
  // A nonfinite inverse metric cannot raise the diffusion gradient.
  stretched = flat_metric;
  stretched.gammaUU[0][0] = NAN;
  M1_TEST_CHECK(
        ghl_m1_compute_static_diffusion_flux(
              &params, &stretched, ghl_m1_dirn0, 0., 1., 1., true, 1., true,
              unit_gradient, uniform_J, 1000., 1., 1., &corrected, NULL)
        == ghl_error_m1_invalid_state);
  M1_TEST_CHECK(corrected == 17.);
  // A large lapse gradient and a small diffusion coefficient give a finite flux.
  const double steep_lapse[3] = { 0x1p1023, 0, 0 };
  ghl_abort_if_error(ghl_m1_compute_static_diffusion_flux(
        &params, &flat_metric, ghl_m1_dirn0, 0, .125, .125, true, .125, true, uniform_J,
        steep_lapse, 1000, 0x1p-1022, 1, &corrected, &a_face));
  check_close(corrected, -1, "static flux across a steep lapse gradient");
  check_close(a_face, 0, "opaque static face blend");

  ghl_metric_quantities shifted = flat_metric;
  shifted.betaU[0] = .5;
  ghl_m1_parameters positive = params;
  positive.state_admission = ghl_m1_state_admission_positive;
  const double energy = .01 * params.E_floor;
  positive.zeta_min = 0.;
  ghl_abort_if_error(ghl_m1_compute_static_diffusion_flux(
        &positive, &shifted, ghl_m1_dirn0, 0., energy, 1., true, 1., true, uniform_J,
        uniform_J, .25, 0., 1., &corrected, &a_face));
  check_close(corrected / energy, .5 * expm1(-.25), "partially opaque static shift");
  check_close(a_face, exp(-.25), "partially opaque static blend");
  ghl_abort_if_error(ghl_m1_compute_diffusion_flux(
        &positive, &shifted, ghl_m1_dirn0, -.5 * energy, energy, energy, true, energy,
        true, uniform_J, 1, V_static, 100, 1.0 / 300, 1, &corrected, NULL));
  check_close(corrected / energy, -.5, "subfloor shift energy flux");

  check_thin_limit_speed(&flat_metric);
  if(jthick_fixture_path != NULL) {
    ghl_m1_parameters fixture_params = { 0 };
    if(ghl_m1_initialize(
             1.0e-10, 1.0e-12, 1.0e-8, 1.0e-6, 1.0e-12, 20, 1.0e-10, &fixture_params)
       != ghl_success) {
      fail_test("Jthick fixture parameters failed to initialize");
    }
    check_jthick_thcm1_fixtures(&fixture_params, jthick_fixture_path);
  }

  ghl_info(
        "unit_test_m1_diffusion_flux: local Jthick/harmonic/diffusion checks passed\n");
  return 0;
}
