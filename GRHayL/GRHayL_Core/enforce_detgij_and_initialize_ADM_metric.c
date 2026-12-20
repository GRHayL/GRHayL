#include "ghl.h"

/**
 * @ingroup pack_struct
 * @brief Initialize the metric struct from user input
 *
 * @details
 * As with @ref ghl_initialize_metric, this function takes pointwise
 * information about the spacetime and uses it to initialize every
 * element of the given ghl_metric_quantities struct. However, this
 * function takes the additional steps of forming the BSSN conformal metric,
 * enforcing the unit-determinant constraint on that conformal metric, and
 * then recomputing the ADM metric from the corrected conformal data.
 *
 * @param[in] lapse lapse \f$ \alpha \f$
 *
 * @param[in] betax,betay,betaz components of the shift \f$ \beta^i \f$
 *
 * @param[in] gxx,gxy,gxz,gyy,gyz,gzz components of the 3-metric \f$ g_{i j} \f$
 *
 * @param[out] metric_adm pointer to ghl_metric_quantities struct
 *
 */
void ghl_enforce_detgtij_and_initialize_ADM_metric(
      const double lapse,
      const double betax,
      const double betay,
      const double betaz,
      const double gxx,
      const double gxy,
      const double gxz,
      const double gyy,
      const double gyz,
      const double gzz,
      ghl_metric_quantities *restrict metric_adm) {

  ghl_initialize_metric(
        lapse, betax, betay, betaz,
        gxx, gxy, gxz,
        gyy, gyz, gzz,
        metric_adm);

  if(!isfinite(metric_adm->sqrt_detgamma)) {
    ghl_warn(
          "Invalid ADM data, lapse=%.15e, shift=(%.15e,%.15e,%.15e), "
          "original gamma=(%.15e,%.15e,%.15e,%.15e,%.15e,%.15e), det=%.15e. "
          "Skipping conformal rescaling.\n",
          lapse, betax, betay, betaz, gxx, gxy, gxz, gyy, gyz, gzz,
          metric_adm->detgamma);
    return;
  }
  const double phi = (1.0/12.0) * log(metric_adm->detgamma);

  const double psi2 = exp(2.0*phi);
  const double psi4 = SQR(psi2);
  const double psi4inv = 1.0/psi4;


        /**********************************************************************
         * Compute \tilde{\gamma_{ij}}, phi, and psi (BSSN) from g_{ij} (ADM) *
         **********************************************************************/

  const double gtxx = gxx*psi4inv;
  const double gtxy = gxy*psi4inv;
  const double gtxz = gxz*psi4inv;
  const double gtyy = gyy*psi4inv;
  const double gtyz = gyz*psi4inv;
  const double gtzz = gzz*psi4inv;

  /*********************************
   * Apply det gtij = 1 constraint *
   *********************************/
  const double gtijdet = gtxx * gtyy * gtzz
                       + gtxy * gtyz * gtxz
                       + gtxz * gtxy * gtyz
                       - gtxz * gtyy * gtxz
                       - gtxy * gtxy * gtzz
                       - gtxx * gtyz * gtyz;

  if(!isfinite(gtijdet) || gtijdet <= 0.0) {
    ghl_warn(
          "Invalid conformal determinant %.15e, ADM det=%.15e. "
          "Keeping the original ADM metric.\n",
          gtijdet, metric_adm->detgamma);
    return;
  }
  const double gtijdet_Fm1o3 = 1.0 / cbrt(gtijdet);

  const double gxx_new = gtxx * gtijdet_Fm1o3 * psi4;
  const double gxy_new = gtxy * gtijdet_Fm1o3 * psi4;
  const double gxz_new = gtxz * gtijdet_Fm1o3 * psi4;
  const double gyy_new = gtyy * gtijdet_Fm1o3 * psi4;
  const double gyz_new = gtyz * gtijdet_Fm1o3 * psi4;
  const double gzz_new = gtzz * gtijdet_Fm1o3 * psi4;

  ghl_metric_quantities rescaled;
  ghl_initialize_metric(
        lapse, betax, betay, betaz, gxx_new, gxy_new, gxz_new, gyy_new, gyz_new, gzz_new,
        &rescaled);
  if(!isfinite(rescaled.sqrt_detgamma)) {
    ghl_warn(
          "Invalid rescaled ADM metric. Original gamma=(%e,%e,%e,%e,%e,%e), det=%e, "
          "rescaled gamma=(%e,%e,%e,%e,%e,%e), det=%e. Keeping original.\n",
          gxx, gxy, gxz, gyy, gyz, gzz, metric_adm->detgamma, gxx_new, gxy_new, gxz_new,
          gyy_new, gyz_new, gzz_new, rescaled.detgamma);
    return;
  }
  *metric_adm = rescaled;
}
