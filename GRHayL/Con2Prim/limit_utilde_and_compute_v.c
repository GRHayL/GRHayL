#include "recovery.h"

ghl_error_codes_t ghl_limit_utilde_and_compute_v_checked(
      const ghl_parameters *restrict params,
      const ghl_metric_quantities *restrict metric_adm,
      double utU[3],
      ghl_primitive_quantities *restrict prims,
      bool *restrict speed_limited) {

  *speed_limited = false;
  const double max_W = params->max_Lorentz_factor;
  double u2 = ghl_compute_vec2_from_vec3D(metric_adm->gammaDD, utU);
  if(!isfinite(u2) || u2 < 0.0) {
    return ghl_error_invalid_utsq;
  }
  if(!isfinite(max_W) || max_W < 1.0 || !isfinite(metric_adm->lapse)
     || metric_adm->lapse <= 0.0) {
    return ghl_error_u0_singular;
  }
  if(sqrt(1.0 + u2) > max_W) {
    const double scale = sqrt((max_W - 1.0) * (max_W + 1.0)) / sqrt(u2);
    if(!isfinite(scale)) {
      return ghl_error_invalid_utsq;
    }
    for(int i = 0; i < 3; ++i) {
      utU[i] *= scale;
    }
    *speed_limited = true;
    u2 = ghl_compute_vec2_from_vec3D(metric_adm->gammaDD, utU);
    if(!isfinite(u2) || u2 < 0.0) {
      return ghl_error_invalid_utsq;
    }
  }
  const double W = sqrt(1.0 + u2);
  const double u0 = W * metric_adm->lapseinv;
  if(!isfinite(u0) || u0 <= 0.0 || W > max_W * (1.0 + 32.0 * DBL_EPSILON)
     || fabs(metric_adm->lapse * u0 - W) > 32.0 * DBL_EPSILON * W) {
    return ghl_error_u0_singular;
  }
  double v[3], V[3];
  for(int i = 0; i < 3; ++i) {
    v[i] = utU[i] / u0 - metric_adm->betaU[i];
    V[i] = (v[i] + metric_adm->betaU[i]) * metric_adm->lapseinv;
  }
  const double v2 = ghl_compute_vec2_from_vec3D(metric_adm->gammaDD, V);
  if(!isfinite(v2) || v2 < 0.0 || v2 >= 1.0
     || !ghl_velocity_normalization_ok(metric_adm->gammaDD, v, metric_adm->betaU,
                                       metric_adm->lapse, V, v2 - u2 / (1.0 + u2))) {
    return ghl_error_u0_singular;
  }
  prims->u0 = u0;
  for(int i = 0; i < 3; ++i) {
    prims->vU[i] = v[i];
  }
  return ghl_success;
}

/**
 * @ingroup c2p_internal
 * @brief Applies speed limit to \f$ \tilde{u}^i \f$ and computes \f$ u^0 \f$ and \f$ v^i \f$.
 *
 * @details
 * This function applies a speed limit to \f$ \tilde{u}^i \f$ based on
 * ghl_parameters::max_Lorentz_factor and then computes
 * ghl_primitive_quantities::u0 and ghl_primitive_quantities::vU.
 *
 * @todo
 * Add more comments like in @ref ghl_limit_v_and_compute_u0
 *
 * @param[in] params pointer to ghl_parameters struct
 *
 * @param[in] metric_adm pointer to ghl_metric_quantities struct with ADM metric data
 *
 * @param[in,out] utU spatial utilde variable \f$ \tilde{u}^i \f$
 *
 * @param[out] prims pointer to ghl_primitive_quantities struct
 *
 * @returns whether speed limiter was triggered (True) or not (False)
 */
bool ghl_limit_utilde_and_compute_v(
      const ghl_parameters *restrict params,
      const ghl_metric_quantities *restrict metric_adm,
      double utU[3],
      ghl_primitive_quantities *restrict prims) {

  bool limited;
  ghl_abort_if_error(ghl_limit_utilde_and_compute_v_checked(
        params, metric_adm, utU, prims, &limited));
  return limited;
}
