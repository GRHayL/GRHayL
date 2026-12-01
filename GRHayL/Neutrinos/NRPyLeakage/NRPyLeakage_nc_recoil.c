#include "ghl_nrpyleakage_nc_recoil.h"
#include "ghl_radiation.h"
#include <stddef.h>

#if NRPyLeakage_enable_nc_recoil_form_factors
#include "NRPyLeakage_nc_recoil_form_factors_table.h"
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

static inline int
nrpyl_nc_grey_batch(double T, const double eta[3], double out[3][2][2]) {
  if(!robust_isfinite(T) || T < 0.1 || T > 50.0) {
    return 1;
  }
  for(int s = 0; s < 3; ++s) {
    if(!robust_isfinite(eta[s]) || eta[s] < -40.0 || eta[s] > 40.0) {
      return 1;
    }
  }

  double temperature_weights[4];
  const int i = nc_temperature_weights(T, temperature_weights);
  double result[3][2][2] = { 0 };
  for(int s = 0; s < 3; ++s) {
    int j;
    double eta_weights[4];
    nc_weights(
          (eta[s] + 40) * NRPYL_NC_RECOIL_INV_ETA_STEP, NRPYL_NC_RECOIL_ETA_COUNT, &j,
          eta_weights);
    /* Electron flavors use opposite signs. The heavy group averages them. */
    const int first_sign = s == 0;
    const int end_sign = s == 1 ? 1 : 2;
    for(int u = 0; u < 4; ++u) {
      for(int v = 0; v < 4; ++v) {
        const double w = temperature_weights[u] * eta_weights[v] * (s == 2 ? 0.5 : 1.0);
        for(int target = 0; target < 2; ++target) {
          for(int z = first_sign; z < end_sign; ++z) {
            const float *f = nrpyl_nc_factor[i + u][j + v][target][z];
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
          return 1;
        }
      }
    }
  }
  for(int s = 0; s < 3; ++s) {
    for(int target = 0; target < 2; ++target) {
      for(int k = 0; k < 2; ++k) {
        out[s][target][k] = result[s][target][k];
      }
    }
  }
  return 0;
}
#endif

ghl_error_codes_t NRPyLeakage_compute_nc_recoil_factors(
      const double T,
      const double eta_nue,
      const double eta_anue,
      double factors[3][2][2]) {
#if NRPyLeakage_enable_nc_recoil_form_factors
  /* The table requires the standard GRHayL baseline constants. */
  if(factors == NULL || NRPyLeakage_WM_ga != 1.25 || NRPyLeakage_WM_sinthw2 != 0.23
     || NRPyLeakage_WM_mass_MeV != 939.0) {
    return ghl_error_nrpyleakage_blocking;
  }
  const double eta[3] = { eta_nue, eta_anue, 0.0 };
  double answer[3][2][2];
  if(nrpyl_nc_grey_batch(T, eta, answer)) {
    ghl_warn(
          "Neutral-current recoil evaluation failed at T=%.17g MeV, "
          "eta_nue=%.17g, eta_anue=%.17g. "
          "The recoil table covers T in [0.1, 50] MeV and eta in [-40, 40].\n",
          T, eta_nue, eta_anue);
    return ghl_error_nrpyleakage_blocking;
  }
  for(int s = 0; s < 3; ++s) {
    for(int m = 0; m < 2; ++m) {
      for(int t = 0; t < 2; ++t) {
        factors[s][m][t] = answer[s][t][m];
      }
    }
  }
  return ghl_success;
#else
  (void)T;
  (void)eta_nue;
  (void)eta_anue;
  (void)factors;
  return ghl_error_nrpyleakage_blocking;
#endif
}
