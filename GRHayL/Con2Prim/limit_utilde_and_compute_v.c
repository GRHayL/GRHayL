#include "ghl_con2prim.h"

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

  bool speed_limited = false;
  // Velocity limiter:
  double ut2 = ghl_compute_vec2_from_vec3D(metric_adm->gammaDD, utU);
  double au0m1 = ut2 / (1.0 + sqrt(1.0 + ut2));

  // *** Limit velocity
  if(au0m1 > 0.9999999 * (params->max_Lorentz_factor - 1.0)) {
    double fac
          = sqrt((SQR(params->max_Lorentz_factor) - 1.0) / (SQR(1.0 + au0m1) - 1.0));
    if(fac < 1.0) {
      utU[0] *= fac;
      utU[1] *= fac;
      utU[2] *= fac;
      ut2 = ut2 * SQR(fac);
      au0m1 = ut2 / (1.0 + sqrt(1.0 + ut2));
      speed_limited = true;
    }
  } // Finished limiting velocity

  // Calculate v^i and u^0 from \tilde{u}^i
  prims->u0 = (au0m1 + 1.0) * metric_adm->lapseinv;
  prims->vU[0] = utU[0] / prims->u0 - metric_adm->betaU[0];
  prims->vU[1] = utU[1] / prims->u0 - metric_adm->betaU[1];
  prims->vU[2] = utU[2] / prims->u0 - metric_adm->betaU[2];
  return speed_limited;
}
