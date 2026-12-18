#ifndef NRPYLEAKAGE_NC_RECOIL_PRIVATE_H_
#define NRPYLEAKAGE_NC_RECOIL_PRIVATE_H_

#include "ghl_nrpyleakage.h"
#include "ghl_nrpyleakage_nc_recoil.h"

#ifndef NRPyLeakage_enable_nc_recoil_form_factors
#define NRPyLeakage_enable_nc_recoil_form_factors 1
#endif

#if NRPyLeakage_enable_nc_recoil_form_factors
#ifdef __cplusplus
extern "C" {
#endif

/**
 * Convert table order [target][moment] to the provider's [moment][target]
 * only after all interpolated factors pass validation.
 */
static inline ghl_error_codes_t
nrpyl_nc_publish_factors(double result[3][2][2], double out[3][2][2]) {
  for(int s = 0; s < 3; ++s) {
    for(int target = 0; target < 2; ++target) {
      for(int k = 0; k < 2; ++k) {
        if(!robust_isfinite(result[s][target][k]) || !(result[s][target][k] > 0.0)) {
          return ghl_error_nrpyleakage_blocking;
        }
      }
    }
  }
  for(int s = 0; s < 3; ++s) {
    for(int m = 0; m < 2; ++m) {
      for(int target = 0; target < 2; ++target) {
        out[s][m][target] = result[s][target][m];
      }
    }
  }
  return ghl_success;
}

/** All LTE material rates use opposite degeneracies and additional material tables. */
ghl_error_codes_t
nrpyl_nc_recoil_prepared(double T, double eta, double factors[3][2][2]);

/** Optical-depth leakage calls use recoil factors down to 0.01 MeV. */
ghl_error_codes_t nrpyl_nc_recoil_factors_extended(
      double T,
      double eta_nue,
      double eta_anue,
      double factors[3][2][2]);

static inline ghl_error_codes_t nrpyl_nc_recoil_for_active_targets(
      const bool has_targets,
      const bool disable_recoil,
      const double T,
      const double eta_nue,
      const double eta_anue,
      double factors[3][2][2]) {
  if(has_targets && !disable_recoil) {
    return nrpyl_nc_recoil_factors_extended(T, eta_nue, eta_anue, factors);
  }

  const double factor = has_targets ? 1.0 : 0.0;
  for(int s = 0; s < 3; ++s) {
    for(int m = 0; m < 2; ++m) {
      for(int t = 0; t < 2; ++t) {
        factors[s][m][t] = factor;
      }
    }
  }
  return ghl_success;
}

#ifdef __cplusplus
} // extern "C"
#endif
#endif // NRPyLeakage_enable_nc_recoil_form_factors

#endif // NRPYLEAKAGE_NC_RECOIL_PRIVATE_H_
