#include "ghl_m1.h"
#include "ghl_m1_utils.h"

ghl_error_codes_t ghl_m1_compute_raw_lightcone_speeds(
      const ghl_metric_quantities *restrict metric_face,
      const ghl_m1_direction_t direction,
      double *restrict s_minus_raw,
      double *restrict s_plus_raw) {
  if(metric_face == NULL || s_minus_raw == NULL || s_plus_raw == NULL) {
    return ghl_error_m1_null_pointer;
  }
  ghl_error_codes_t error = ghl_m1_validate_direction(direction);
  if(error != ghl_success) {
    return error;
  }
  const double gamma = metric_face->gammaUU[direction][direction];
  const double root = sqrt(gamma);
  const double lapse = metric_face->lapse;
  const double shift = metric_face->betaU[direction];
  const double scale = lapse * root;
  if(!isfinite(scale) || lapse <= 0.0 || gamma <= 0.0
     || (scale == 0.0 && shift == 0.0)) {
    return ghl_error_m1_invalid_metric;
  }
  double minus = fma(-lapse, root, -shift);
  double plus = fma(lapse, root, -shift);
  // Near a stationary characteristic the sign determines which HLL
  // speed is clipped. Recover the square-root residual before cancellation.
  // Binary scaling keeps the residual normal even for tiny gamma.
  if(fabs(scale - fabs(shift)) < 0.5 * scale) {
    int exponent;
    const double r = frexp(root, &exponent);
    const double residual = fma(-r, r, scalbn(gamma, -2 * exponent));
    const double correction = scale * (residual / (2.0 * r * r));
    if(shift > 0.0) {
      plus += correction;
    }
    else {
      minus -= correction;
    }
  }
  if(!isfinite(minus) || !isfinite(plus)) {
    return ghl_error_m1_invalid_metric;
  }
  *s_minus_raw = minus;
  *s_plus_raw = plus;
  return ghl_success;
}

ghl_error_codes_t ghl_m1_compute_thin_limit_characteristic_speed(
      const ghl_metric_quantities *restrict metric_face,
      const ghl_m1_rad_state *restrict rad_state,
      const ghl_m1_direction_t direction,
      double *restrict signal_speed) {
  if(metric_face == NULL || rad_state == NULL || signal_speed == NULL) {
    return ghl_error_m1_null_pointer;
  }
  ghl_error_codes_t error = ghl_m1_validate_direction(direction);
  if(error != ghl_success) {
    return error;
  }
  double s_minus_raw = 0.0, s_plus_raw = 0.0;
  error = ghl_m1_compute_raw_lightcone_speeds(
        metric_face, direction, &s_minus_raw, &s_plus_raw);
  if(error != ghl_success) {
    return error;
  }
  const double clight = fmax(fabs(s_minus_raw), fabs(s_plus_raw));
  // Default to the conservative light-cone estimate.
  *signal_speed = clight;
  const double E = rad_state->E;
  if(!isfinite(E) || E <= 0.0) {
    return ghl_success;
  }
  // The projection depends only on direction. Normalize before raising
  // the index so neither very bright nor very faint beams lose it.
  double scale = 0.0;
  for(int i = 0; i < 3; ++i) {
    if(!isfinite(rad_state->F[i])) {
      return ghl_success;
    }
    scale = fmax(scale, fabs(rad_state->F[i]));
  }
  if(scale == 0.0) {
    return ghl_success;
  }
  // A binary scale preserves the input ratios through cancellation.
  scale = scalbn(1.0, ilogb(scale));
  const double norm = E / scale;
  if(!(norm > 0.0 && isfinite(norm))) {
    return ghl_success;
  }
  double direction_cov[3];
  for(int i = 0; i < 3; ++i) {
    direction_cov[i] = rad_state->F[i] / scale;
  }
  // At the pencil-beam endpoint |F| = E. Any resolved angular width
  // needs the light cone, even when the flux is almost transverse.
  const double gap = ghl_m1_flux_squared_deficit(metric_face, rad_state);
  if(!(gap <= 0.0 && gap >= -64.0 * DBL_EPSILON)) {
    return ghl_success;
  }
  const double (*g)[3] = metric_face->gammaUU;
  double checked_norm;
  if(g[0][1] == 0.0 && g[1][0] == 0.0 && g[0][2] == 0.0 && g[2][0] == 0.0
     && g[1][2] == 0.0 && g[2][1] == 0.0 && g[0][0] > 0 && g[1][1] > 0 && g[2][2] > 0) {
    checked_norm = hypot(
          hypot(sqrt(g[0][0]) * direction_cov[0], sqrt(g[1][1]) * direction_cov[1]),
          sqrt(g[2][2]) * direction_cov[2]);
  }
  else if(
        ghl_m1_scaled_norm_ratio(g, direction_cov, 1.0, &checked_norm) != ghl_success) {
    return ghl_success;
  }
  if(checked_norm != norm) {
    return ghl_success;
  }
  const double projection
        = ghl_m1_compensated_dot3(metric_face->gammaUU[direction], direction_cov);
  bool lost_direction = false;
  for(int i = 0; i < 3; ++i) {
    const double weight = metric_face->gammaUU[direction][i];
    lost_direction
          |= weight != 0.0 && rad_state->F[i] != 0.0 && fabs(direction_cov[i]) < DBL_MIN;
  }
  const double n_d = projection / norm;
  if(!isfinite(n_d)) {
    return ghl_success;
  }
  double projected_speed = metric_face->lapse * n_d;
  if(lost_direction || (projection != 0.0 && fabs(n_d) < DBL_MIN)) {
    // Apply the lapse before rounding a nearly transverse component.
    // Combine exponents so the intermediate direction need not fit.
    const double flux_norm = scale * norm;
    ghl_m1_compensated_pair sum = { 0 };
    for(int i = 0; i < 3; ++i) {
      const double term = ghl_m1_scaled_product_ratio(
            metric_face->lapse, metric_face->gammaUU[direction][i], rad_state->F[i],
            flux_norm, false);
      const ghl_m1_compensated_pair next = ghl_m1_compensated_sum(sum.hi, term);
      sum.hi = next.hi;
      sum.lo += next.lo;
    }
    projected_speed = sum.hi + sum.lo;
  }
  const double pencil_plus = fabs(projected_speed - metric_face->betaU[direction]);
  const double pencil_minus = fabs(-projected_speed - metric_face->betaU[direction]);
  const double candidate = fmax(pencil_plus, pencil_minus);
  if(candidate < clight) {
    *signal_speed = candidate;
  }
  return ghl_success;
}

ghl_error_codes_t ghl_m1_clip_hll_speeds(
      const double s_minus_raw,
      const double s_plus_raw,
      double *restrict s_minus,
      double *restrict s_plus) {
  if(s_minus == NULL || s_plus == NULL) {
    return ghl_error_m1_null_pointer;
  }
  if(!isfinite(s_minus_raw) || !isfinite(s_plus_raw) || s_minus_raw > s_plus_raw) {
    return ghl_error_m1_invalid_state;
  }
  *s_minus = fmin(0.0, s_minus_raw);
  *s_plus = fmax(0.0, s_plus_raw);
  return ghl_success;
}

ghl_error_codes_t ghl_m1_compute_wavespeeds(
      const ghl_metric_quantities *restrict metric_face,
      const ghl_m1_direction_t direction,
      double *restrict s_minus,
      double *restrict s_plus) {
  if(metric_face == NULL || s_minus == NULL || s_plus == NULL) {
    return ghl_error_m1_null_pointer;
  }
  double minus_raw, plus_raw;
  ghl_error_codes_t error = ghl_m1_compute_raw_lightcone_speeds(
        metric_face, direction, &minus_raw, &plus_raw);
  if(error != ghl_success) {
    return error;
  }
  return ghl_m1_clip_hll_speeds(minus_raw, plus_raw, s_minus, s_plus);
}
