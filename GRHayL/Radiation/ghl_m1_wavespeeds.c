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
  const double scale
        = metric_face->lapse * sqrt(metric_face->gammaUU[direction][direction]);
  if(!isfinite(scale) || scale <= 0.0) {
    return ghl_error_m1_invalid_metric;
  }
  const double minus = -metric_face->betaU[direction] - scale;
  const double plus = -metric_face->betaU[direction] + scale;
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
  if(!isfinite(clight) || clight < 0.0) {
    return ghl_error_m1_invalid_metric;
  }
  /* Default to the conservative light-cone estimate. */
  *signal_speed = clight;
  const double E = rad_state->E;
  if(!isfinite(E) || E <= 0.0) {
    return ghl_success;
  }
  double F_up[3] = { 0.0, 0.0, 0.0 };
  double F_norm2 = 0.0;
  for(int i = 0; i < 3; ++i) {
    if(!isfinite(rad_state->F[i])) {
      return ghl_success;
    }
    for(int j = 0; j < 3; ++j) {
      F_up[i] += metric_face->gammaUU[i][j] * rad_state->F[j];
    }
  }
  for(int i = 0; i < 3; ++i) {
    F_norm2 += rad_state->F[i] * F_up[i];
    if(!isfinite(F_up[i])) {
      return ghl_success;
    }
  }
  if(!isfinite(F_norm2) || F_norm2 <= 0.0) {
    /* Isotropized or flux-free state: keep the full light-cone estimate. */
    return ghl_success;
  }
  const double F_norm = sqrt(F_norm2);
  /* Thin-limit signal speed along coordinate direction d: the M1
   * characteristics of a collimated state project with physical speed
   * lambda = alpha * n^d - beta^d / alpha-guarded by both oriented pencils.
   * In flat space (lapse 1, zero shift) this reduces to |n^d|, which
   * vanishes transverse to a collimated beam, capping the Rusanov
   * dissipation to the true M1 signal structure. */
  const double n_d = F_up[direction] / F_norm;
  if(!isfinite(n_d)) {
    return ghl_success;
  }
  const double pencil_plus
        = fabs(metric_face->lapse * n_d - metric_face->betaU[direction]);
  const double pencil_minus
        = fabs(-metric_face->lapse * n_d - metric_face->betaU[direction]);
  const double candidate = fmax(pencil_plus, pencil_minus);
  if(isfinite(candidate) && candidate < clight) {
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
