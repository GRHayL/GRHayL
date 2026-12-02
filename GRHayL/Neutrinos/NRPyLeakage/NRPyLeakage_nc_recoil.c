#include "ghl_nrpyleakage_nc_recoil.h"
#include "ghl_radiation.h"
#include <stddef.h>

#if NRPyLeakage_enable_nc_recoil_form_factors
#include "NRPyLeakage_nc_recoil_form_factors_table.h"
#include "NRPyLeakage_nc_recoil_cold_table.h"
#include "NRPyLeakage_nc_recoil_private.h"
#include "NRPyLeakage_rate_helpers.h"

#ifndef NRPyLeakage_WM_ga
#define NRPyLeakage_WM_ga NRPyLeakage_alpha
#endif
#ifndef NRPyLeakage_WM_sinthw2
#define NRPyLeakage_WM_sinthw2 NRPyLeakage_sinthw2
#endif
#ifndef NRPyLeakage_WM_mass_MeV
#define NRPyLeakage_WM_mass_MeV 939.0
#endif

static inline int nc_cell(const double coordinate, const int size) {
  return (int)coordinate < size - 1 ? (int)coordinate : size - 2;
}

static inline void nc_weights(double coordinate, int n, int *index, double w[4]) {
  const int cell = nc_cell(coordinate, n);
  *index = nrpyl_cubic_weights(cell, coordinate - cell, n, w);
}

static inline double nc_temperature_coordinate(const double T) {
  return (log(T) + 2.302585092994045684) * NRPYL_NC_RECOIL_INV_LOG_T_STEP;
}

static inline int nc_temperature_weights(const double T, double w[4]) {
  int index;
  nc_weights(nc_temperature_coordinate(T), NRPYL_NC_RECOIL_T_COUNT, &index, w);
  return index;
}

static inline ghl_error_codes_t nrpyl_nc_grey_batch(
      const double T,
      const double eta[3],
      const double minimum_T,
      double out[3][2][2]) {
  if(!robust_isfinite(T) || T < minimum_T || T > 50.0) {
    return ghl_error_nrpyleakage_blocking;
  }
  const bool cold_material = minimum_T < 0.1 && T <= 0.1;
  const double eta_limit = cold_material ? NRPYL_NC_RECOIL_COLD_ETA_MAX : 40.0;
  bool beyond_warm_grid = false;
  for(int s = 0; s < 3; ++s) {
    if(!robust_isfinite(eta[s]) || fabs(eta[s]) > eta_limit) {
      return ghl_error_nrpyleakage_blocking;
    }
    beyond_warm_grid |= fabs(eta[s]) > 40.0;
  }

  double temperature_weights[4];
  const float (*row[4])[2][2][2];
  const bool cold = T < 0.1 || beyond_warm_grid;
  int i;
  if(cold) {
    const double coordinate = (T - NRPYL_NC_RECOIL_COLD_T_MIN) * NRPYL_NC_RECOIL_COLD_INV_T_STEP;
    nc_weights(coordinate, NRPYL_NC_RECOIL_COLD_T_COUNT, &i, temperature_weights);
  } else {
    i = nc_temperature_weights(T, temperature_weights);
  }
  for(int u = 0; u < 4; ++u) {
    row[u] = cold ? nrpyl_nc_factor_cold[i + u] : nrpyl_nc_factor[i + u];
  }
  double result[3][2][2] = { 0 };
  for(int s = 0; s < 3; ++s) {
    int j;
    double eta_weights[4];
    if(fabs(eta[s]) > 40.0) {
      nc_weights((eta[s] + NRPYL_NC_RECOIL_COLD_ETA_MAX) * NRPYL_NC_RECOIL_INV_ETA_STEP,
                 NRPYL_NC_RECOIL_COLD_ETA_COUNT, &j, eta_weights);
    } else {
      /* Retain the original one-sided stencils near both old endpoints. */
      nc_weights((eta[s] + 40.0) * NRPYL_NC_RECOIL_INV_ETA_STEP,
                 NRPYL_NC_RECOIL_ETA_COUNT, &j, eta_weights);
      if(cold) {
        j += NRPYL_NC_RECOIL_COLD_ETA_PAD;
      }
    }
    /* Electron flavors use opposite signs. The heavy group averages them. */
    const int first_sign = s == 0;
    const int end_sign = s == 1 ? 1 : 2;
    for(int u = 0; u < 4; ++u) {
      for(int v = 0; v < 4; ++v) {
        const double w = temperature_weights[u] * eta_weights[v] * (s == 2 ? 0.5 : 1.0);
        for(int target = 0; target < 2; ++target) {
          for(int z = first_sign; z < end_sign; ++z) {
            const float *f = row[u][j + v][target][z];
            for(int k = 0; k < 2; ++k) {
              result[s][target][k] += w * f[k];
            }
          }
        }
      }
    }
  }
  for(int s = 0; s < 3; ++s) {
    for(int target = 0; target < 2; ++target) {
      for(int k = 0; k < 2; ++k) {
        if(!(result[s][target][k] > 0.0) || !robust_isfinite(result[s][target][k])) {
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

static inline ghl_error_codes_t nc_recoil_factors(
      const double T,
      const double eta_nue,
      const double eta_anue,
      const double minimum_T,
      double factors[3][2][2]) {
  /* The table requires the standard GRHayL baseline constants. */
  if(factors == NULL || NRPyLeakage_WM_ga != 1.25 || NRPyLeakage_WM_sinthw2 != 0.23
     || NRPyLeakage_WM_mass_MeV != 939.0) {
    return ghl_error_nrpyleakage_blocking;
  }
  const double eta[3] = { eta_nue, eta_anue, 0.0 };
  const ghl_error_codes_t error = nrpyl_nc_grey_batch(T, eta, minimum_T, factors);
  if(error != ghl_success) {
    ghl_warn(
          "Neutral-current recoil evaluation failed at T=%.17g MeV, "
          "eta_nue=%.17g, eta_anue=%.17g. "
          "The recoil table covers T in [%g, 50] MeV; the degeneracy bound at this temperature is |eta| <= %g.\n",
          T, eta_nue, eta_anue, minimum_T,
          minimum_T < 0.1 && T <= 0.1 ? (double)NRPYL_NC_RECOIL_COLD_ETA_MAX : 40.0);
  }
  return error;
}

ghl_error_codes_t nrpyl_nc_recoil_factors_extended(
      const double T, const double eta_nue, const double eta_anue,
      double factors[3][2][2]) {
  return nc_recoil_factors(T, eta_nue, eta_anue, NRPYL_NC_RECOIL_COLD_T_MIN, factors);
}
#endif

ghl_error_codes_t NRPyLeakage_compute_nc_recoil_factors(
      const double T, const double eta_nue, const double eta_anue,
      double factors[3][2][2]) {
#if NRPyLeakage_enable_nc_recoil_form_factors
  return nc_recoil_factors(T, eta_nue, eta_anue, 0.1, factors);
#else
  (void)T;
  (void)eta_nue;
  (void)eta_anue;
  (void)factors;
  return ghl_error_nrpyleakage_blocking;
#endif
}
