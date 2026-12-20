#include "ghl.h"
#include <float.h>

/**
 * @ingroup pack_struct
 * @brief Initialize the metric struct from user input
 *
 * @details
 * This function takes pointwise information about the spacetime and uses it
 * to initialize every element of the given ghl_metric_quantities struct.
 * It also computes all the additional struct elements which are derived
 * from these inputs.
 *
 * @param[in] lapse lapse \f$ \alpha \f$
 *
 * @param[in] betax x-component of the shift \f$ \beta^i \f$
 *
 * @param[in] betay y-component of the shift \f$ \beta^i \f$
 *
 * @param[in] betaz z-component of the shift \f$ \beta^i \f$
 *
 * @param[in] gxx xx-component of the 3-metric \f$ g_{i j} \f$
 *
 * @param[in] gxy xy-component of the 3-metric \f$ g_{i j} \f$
 *
 * @param[in] gxz xz-component of the 3-metric \f$ g_{i j} \f$
 *
 * @param[in] gyy yy-component of the 3-metric \f$ g_{i j} \f$
 *
 * @param[in] gyz yz-component of the 3-metric \f$ g_{i j} \f$
 *
 * @param[in] gzz zz-component of the 3-metric \f$ g_{i j} \f$
 *
 * @param[out] metric pointer to ghl_metric_quantities struct
 *
 */
void ghl_initialize_metric(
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
      ghl_metric_quantities *restrict metric) {

  metric->lapse                                 = lapse;
  metric->betaU[0]                              = betax;
  metric->betaU[1]                              = betay;
  metric->betaU[2]                              = betaz;
  metric->gammaDD[0][0]                         = gxx;
  metric->gammaDD[1][1]                         = gyy;
  metric->gammaDD[2][2]                         = gzz;
  metric->gammaDD[0][1] = metric->gammaDD[1][0] = gxy;
  metric->gammaDD[0][2] = metric->gammaDD[2][0] = gxz;
  metric->gammaDD[1][2] = metric->gammaDD[2][1] = gyz;

  // Keep the supplied components for derivative callers. An invalid physical
  // metric has no usable inverse or volume factor.
  double det = NAN;
  if(!isfinite(gxx) || !isfinite(gxy) || !isfinite(gxz) || !isfinite(gyy)
     || !isfinite(gyz) || !isfinite(gzz)) {
    goto invalid;
  }

  const double cxx = gyy * gzz - gyz * gyz;
  const double cxy = gyz * gxz - gxy * gzz;
  const double cxz = gxy * gyz - gyy * gxz;
  const double cyy = gxx * gzz - gxz * gxz;
  const double cyz = gxy * gxz - gxx * gyz;
  const double czz = gxx * gyy - gxy * gxy;
  det = gxx * cxx + gxy * cxy + gxz * cxz;

  // Sylvester's criterion. Require a resolved second minor and determinant
  // relative to the terms that cancel in each expansion.
  if(!isfinite(det) || gxx <= 0.0 || gyy <= 0.0 || gzz <= 0.0 || cxx <= 0.0 || cyy <= 0.0
     || czz <= 4.0 * DBL_EPSILON * gxx * gyy
     || det <= 8.0 * DBL_EPSILON * gxx * gyy * gzz || !isfinite(lapse)
     || lapse < 1.0 / sqrt(DBL_MAX) || !isfinite(betax) || !isfinite(betay)
     || !isfinite(betaz)) {
    goto invalid;
  }

  // Divide by the signed determinant so no intermediate 1/det is required.
  const double uxx = cxx / det, uxy = cxy / det, uxz = cxz / det;
  const double uyy = cyy / det, uyz = cyz / det, uzz = czz / det;
  if(!isfinite(uxx) || !isfinite(uxy) || !isfinite(uxz) || !isfinite(uyy)
     || !isfinite(uyz) || !isfinite(uzz) || uxx <= 0.0 || uyy <= 0.0 || uzz <= 0.0) {
    goto invalid;
  }

  metric->lapseinv = 1.0 / lapse;
  metric->lapseinv2 = SQR(metric->lapseinv);
  if(!isfinite(metric->lapseinv2) || metric->lapseinv2 <= 0.0) {
    goto invalid;
  }
  metric->detgamma = det;
  metric->sqrt_detgamma = sqrt(det);
  metric->gammaUU[0][0] = uxx;
  metric->gammaUU[1][1] = uyy;
  metric->gammaUU[2][2] = uzz;
  metric->gammaUU[0][1] = metric->gammaUU[1][0] = uxy;
  metric->gammaUU[0][2] = metric->gammaUU[2][0] = uxz;
  metric->gammaUU[1][2] = metric->gammaUU[2][1] = uyz;
  return;

invalid:
  metric->detgamma = det;
  metric->sqrt_detgamma = NAN;
  metric->lapseinv = metric->lapseinv2 = NAN;
  for(int i = 0; i < 3; i++) {
    for(int j = 0; j < 3; j++) {
      metric->gammaUU[i][j] = NAN;
    }
  }
}
