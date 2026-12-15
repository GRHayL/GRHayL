#include "ghl_m1.h"
#include "ghl_m1_stress_energy.h"
#include "ghl_m1_utils.h"

static ghl_error_codes_t ghl_m1_validate_stress_energy_inputs(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_closure *restrict closure) {

  ghl_error_codes_t error
        = ghl_m1_validate_realizability_state(m1_params, metric, rad_state, 64.0, NULL);
  if(error != ghl_success) {
    return error;
  }

  return ghl_m1_validate_closure_tensor(metric, rad_state, closure);
}

ghl_error_codes_t ghl_m1_compute_stress_energy(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_closure *restrict closure,
      ghl_stress_energy *restrict Rmunu) {
  if(m1_params == NULL || metric == NULL || rad_state == NULL || closure == NULL
     || Rmunu == NULL) {
    return ghl_error_m1_null_pointer;
  }

  ghl_error_codes_t error
        = ghl_m1_validate_stress_energy_inputs(m1_params, metric, rad_state, closure);
  if(error != ghl_success) {
    return error;
  }

  const double inv_alpha = 1.0 / metric->lapse;
  const double inv_alpha_sq = SQR(inv_alpha);
  if(!isfinite(inv_alpha_sq) || !(metric->lapse > 0.0)) {
    return ghl_error_m1_invalid_metric;
  }

  const double E = rad_state->E;

  double F_con[3];
  for(int i = 0; i < 3; ++i) {
    F_con[i] = ghl_m1_compensated_dot3(metric->gammaUU[i], rad_state->F);
  }

  const bool beam = ghl_m1_is_null_beam(metric, rad_state)
                    && ghl_m1_matches_beam_pressure(rad_state, closure, F_con);
  double beta_over_alpha[3];
  for(int i = 0; i < 3; i++) {
    beta_over_alpha[i] = metric->betaU[i] * inv_alpha;
  }

  ghl_stress_energy Rmunu_local = { 0 };
  /* Squaring the inverse lapse can lose significance or round to zero
   * before multiplication by a large radiation energy. */
  Rmunu_local.T4[0][0] = inv_alpha_sq < DBL_MIN
                               ? (E / metric->lapse) / metric->lapse
                               : E * inv_alpha_sq;

  double coordinate_flux[3];
  for(int i = 0; i < 3; i++) {
    coordinate_flux[i] = F_con[i] - beta_over_alpha[i] * E;
    if(fabs(coordinate_flux[i]) <= sqrt(DBL_EPSILON) * fabs(F_con[i])) {
      const double flux = ghl_m1_difference_of_products(
            metric->lapse, F_con[i], metric->betaU[i], E);
      coordinate_flux[i] = flux * inv_alpha;
    }
    const double R0i = coordinate_flux[i] * inv_alpha;
    Rmunu_local.T4[0][i + 1] = R0i;
    Rmunu_local.T4[i + 1][0] = R0i;
  }

  for(int i = 0; i < 3; i++) {
    for(int j = i; j < 3; j++) {
      const double bi = beta_over_alpha[i], bj = beta_over_alpha[j];
      /* For a beam cancel the lapse factors analytically before
       * R^00 or R^0i can round to a subnormal value. */
      const double shift = ghl_m1_tensor_term(bi, bj, E);
      double Rij = closure->P[i][j] - bi * F_con[j] - bj * F_con[i] + shift;
      const double scale = fmax(fabs(closure->P[i][j]), fabs(shift));
      if(beam && isfinite(coordinate_flux[i]) && isfinite(coordinate_flux[j])) {
        Rij = ghl_m1_scaled_product_ratio(
              coordinate_flux[i], coordinate_flux[j], 1.0, E, false);
      }
      else if(fabs(Rij) < sqrt(DBL_EPSILON) * scale) {
        /* Cancel shift terms before dividing by alpha^2. Rounding
         * beta/alpha first can spoil an exact zero of alpha F - beta E.
         * Scale all three metric factors by the same power of two. */
        int exponent;
        const double a = frexp(metric->lapse, &exponent);
        const double x = scalbn(metric->betaU[i], -exponent);
        const double y = scalbn(metric->betaU[j], -exponent);
        ghl_m1_compensated_pair sum = { 0 };
        ghl_m1_add_triple_product(&sum, a, a, closure->P[i][j]);
        ghl_m1_add_triple_product(&sum, -a, x, F_con[j]);
        ghl_m1_add_triple_product(&sum, -a, y, F_con[i]);
        ghl_m1_add_triple_product(&sum, x, y, E);
        Rij = (sum.hi + sum.lo) / SQR(a);
      }
      Rmunu_local.T4[i + 1][j + 1] = Rij;
      Rmunu_local.T4[j + 1][i + 1] = Rij;
    }
  }

  for(int mu = 0; mu < 4; mu++) {
    for(int nu = 0; nu < 4; nu++) {
      if(!isfinite(Rmunu_local.T4[mu][nu])) {
        return ghl_error_m1_invalid_state;
      }
    }
  }

  *Rmunu = Rmunu_local;

  return ghl_success;
}

ghl_error_codes_t ghl_m1_compute_stress_energy_covariant(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_closure *restrict closure,
      ghl_stress_energy *restrict Rmunu_lowered) {
  if(m1_params == NULL || metric == NULL || rad_state == NULL || closure == NULL
     || Rmunu_lowered == NULL) {
    return ghl_error_m1_null_pointer;
  }

  ghl_error_codes_t error
        = ghl_m1_validate_stress_energy_inputs(m1_params, metric, rad_state, closure);
  if(error != ghl_success) {
    return error;
  }

  const double alpha = metric->lapse;
  if(!isfinite(alpha) || !(alpha > 0.0)) {
    return ghl_error_m1_invalid_metric;
  }
  const double alpha_sq = SQR(alpha);
  if(!isfinite(alpha_sq)) {
    return ghl_error_m1_invalid_metric;
  }

  const double E = rad_state->E;

  double Pdd[3][3] = { { 0.0 } };
  ghl_m1_lower_spatial_tensor(metric, closure->P, Pdd);
  for(int i = 0; i < 3; i++) {
    for(int j = 0; j < i; j++) {
      Pdd[i][j] = Pdd[j][i];
    }
  }

  ghl_stress_energy Rmunu_local = { 0 };
  for(int i = 0; i < 3; i++) {
    Rmunu_local.T4[i + 1][i + 1] = Pdd[i][i];
    for(int j = i + 1; j < 3; j++) {
      Rmunu_local.T4[i + 1][j + 1] = Pdd[i][j];
      Rmunu_local.T4[j + 1][i + 1] = Pdd[i][j];
    }
  }

  double F_con[3], R00;
  if(ghl_m1_get_beam_flux(metric, rad_state, closure, F_con)) {
    /* The beam tensor is rank one. Use the same covariant projection
     * for R_00 and R_0i so rounding P_ij cannot spoil cancellation. */
    ghl_m1_compensated_pair sum = { 0 };
    /* Scale the moments together when alpha E and beta.F can overflow
     * individually. Their difference vanishes for a stationary beam. */
    const int exponent = ghl_m1_energy_exponent(E);
    ghl_m1_add_product(&sum, alpha, scalbn(E, -exponent));
    for(int i = 0; i < 3; ++i) {
      ghl_m1_add_product(&sum, -metric->betaU[i], scalbn(rad_state->F[i], -exponent));
    }
    const double projection = scalbn(sum.hi + sum.lo, exponent);
    if(!isfinite(projection)) {
      return ghl_error_m1_invalid_state;
    }
    R00 = ghl_m1_scaled_product_ratio(projection, projection, 1.0, E, false);
    for(int i = 0; i < 3; ++i) {
      const double R0i = ghl_m1_scaled_product_ratio(
            -projection, rad_state->F[i], 1.0, E, false);
      Rmunu_local.T4[0][i + 1] = Rmunu_local.T4[i + 1][0] = R0i;
    }
  }
  else {
    R00 = ghl_m1_tensor_term(alpha, alpha, E);
    for(int i = 0; i < 3; ++i) {
      ghl_m1_compensated_pair mixed = { 0 };
      ghl_m1_add_product(&mixed, -alpha, rad_state->F[i]);
      for(int j = 0; j < 3; ++j) {
        ghl_m1_add_product(&mixed, metric->betaU[j], Pdd[j][i]);
      }
      Rmunu_local.T4[0][i + 1] = Rmunu_local.T4[i + 1][0] = mixed.hi + mixed.lo;
      R00 -= 2.0 * ghl_m1_tensor_term(alpha, metric->betaU[i], rad_state->F[i]);
    }
    for(int i = 0; i < 3; ++i) {
      for(int j = 0; j < 3; ++j) {
        R00 += ghl_m1_tensor_term(metric->betaU[i], metric->betaU[j], Pdd[i][j]);
      }
    }
    if(fabs(R00) < sqrt(DBL_EPSILON) * (alpha_sq * E)) {
      R00 = ghl_m1_energy_contraction(rad_state, Pdd, metric->betaU, alpha);
    }
  }
  Rmunu_local.T4[0][0] = R00;

  for(int mu = 0; mu < 4; mu++) {
    for(int nu = 0; nu < 4; nu++) {
      if(!isfinite(Rmunu_local.T4[mu][nu])) {
        return ghl_error_m1_invalid_state;
      }
    }
  }

  *Rmunu_lowered = Rmunu_local;

  return ghl_success;
}
