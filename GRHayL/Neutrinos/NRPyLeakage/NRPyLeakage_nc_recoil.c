#include "ghl_nrpyleakage_nc_recoil.h"
#include "ghl_radiation.h"
#include <stddef.h>

#if NRPyLeakage_enable_nc_recoil_form_factors
#include "NRPyLeakage_nc_recoil_cold_degenerate.h"
#include "NRPyLeakage_nc_recoil_cold_table.h"
#include "NRPyLeakage_nc_recoil_form_factors_table.h"
#include "NRPyLeakage_nc_recoil_private.h"
#include "NRPyLeakage_nc_recoil_warm_material.h"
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

/* The extension is used only for |eta| > 40, so this bound also
 * restricts T to the temperature rows generated for the warm table. */
static inline bool nc_warm_material_domain(double T, double eta) {
  return T * eta <= NRPYL_NC_RECOIL_WARM_MATERIAL_MU_MAX;
}

static inline ghl_error_codes_t nrpyl_nc_grey_batch(
      const double T,
      const double eta[2],
      const double minimum_T,
      const bool lte,
      double out[3][2][2]) {
  if(!robust_isfinite(T) || T < minimum_T || T > 50.0) {
    return ghl_error_nrpyleakage_blocking;
  }
  const bool cold_material = minimum_T < 0.1 && T <= 0.1;
  const double eta_limit = cold_material ? NRPYL_NC_RECOIL_COLD_ETA_MAX : 40.0;
  bool beyond_warm_grid = false;
  for(int s = 0; s < 2; ++s) {
    if(!robust_isfinite(eta[s]) || (!lte && fabs(eta[s]) > eta_limit)
       || (lte && cold_material && fabs(eta[s]) > eta_limit
           && T * fabs(eta[s]) > NRPYL_NC_RECOIL_COLD_DEGENERATE_MU_MAX)) {
      return ghl_error_nrpyleakage_blocking;
    }
    beyond_warm_grid |= fabs(eta[s]) > 40.0;
  }

  double temperature_weights[4];
  const float (*row[4])[2][2][2];
  const bool cold = T < 0.1 || (cold_material && beyond_warm_grid);
  const int skip = cold ? NRPYL_NC_RECOIL_COLD_ETA_SKIP : NRPYL_NC_RECOIL_ETA_SKIP;
  int i;
  if(cold) {
    const double coordinate
          = (T - NRPYL_NC_RECOIL_COLD_T_MIN) * NRPYL_NC_RECOIL_COLD_INV_T_STEP;
    nc_weights(coordinate, NRPYL_NC_RECOIL_COLD_T_COUNT, &i, temperature_weights);
  }
  else {
    i = nc_temperature_weights(T, temperature_weights);
  }
  for(int u = 0; u < 4; ++u) {
    row[u] = cold ? nrpyl_nc_factor_cold[i + u] : nrpyl_nc_factor[i + u];
  }
  double result[3][2][2] = { 0 };
  for(int s = 0; s < 2; ++s) {
    int j, offset = skip;
    double eta_weights[4];
    const double abs_eta = fabs(eta[s]);
    const float (*rows[4])[2][2][2];
    for(int u = 0; u < 4; ++u) {
      rows[u] = row[u];
    }
    if(abs_eta <= 40.0) {
      /* Use one-sided stencils at eta = +/-40 to keep the warm and cold
       * grids consistent within the public degeneracy range. */
      nc_weights(
            (eta[s] + 40.0) * NRPYL_NC_RECOIL_INV_ETA_STEP, NRPYL_NC_RECOIL_ETA_COUNT,
            &j, eta_weights);
      if(cold) {
        j += NRPYL_NC_RECOIL_COLD_ETA_PAD;
      }
    }
    else if(!cold) {
      if(!nc_warm_material_domain(T, abs_eta)) {
        return ghl_error_nrpyleakage_blocking;
      }
      if(eta[s] < 0.0) {
        /* The eta=-40 knot is already the binary32 dilute limit. */
        j = 0;
        eta_weights[0] = 1.0;
        eta_weights[1] = eta_weights[2] = eta_weights[3] = 0.0;
      }
      else {
        /* Rows run from high to low mu. The hottest row has the
         * shortest stencil because the extension starts at mu = 40 T. */
        offset = 0;
        const double coordinate
              = NRPYL_NC_RECOIL_WARM_MATERIAL_MU_FIRST
                - T * abs_eta * NRPYL_NC_RECOIL_WARM_MATERIAL_INV_MU_STEP;
        const int count = nrpyl_nc_warm_offset[i + 4] - nrpyl_nc_warm_offset[i + 3];
        nc_weights(coordinate, count, &j, eta_weights);
        for(int u = 0; u < 4; ++u) {
          rows[u] = nrpyl_nc_factor_warm_material + nrpyl_nc_warm_offset[i + u];
        }
      }
    }
    else if(abs_eta <= 42.0) {
      /* Use one-sided weights at |eta| = 42 so the added cold knots
       * do not change interpolated rates inside this interval. */
      const int inner_pad = (int)((42.0 - 40.0) * NRPYL_NC_RECOIL_INV_ETA_STEP);
      nc_weights(
            (eta[s] + 42.0) * NRPYL_NC_RECOIL_INV_ETA_STEP,
            NRPYL_NC_RECOIL_ETA_COUNT + 2 * inner_pad, &j, eta_weights);
      j += NRPYL_NC_RECOIL_COLD_ETA_PAD - inner_pad;
    }
    else if(abs_eta <= NRPYL_NC_RECOIL_COLD_ETA_MAX) {
      nc_weights(
            (eta[s] + NRPYL_NC_RECOIL_COLD_ETA_MAX) * NRPYL_NC_RECOIL_INV_ETA_STEP,
            NRPYL_NC_RECOIL_COLD_ETA_COUNT, &j, eta_weights);
    }
    else if(eta[s] > NRPYL_NC_RECOIL_COLD_ETA_MAX) {
      offset = 0;
      nc_weights(
            T * eta[s] * NRPYL_NC_RECOIL_COLD_DEGENERATE_INV_MU_STEP,
            NRPYL_NC_RECOIL_COLD_DEGENERATE_MU_COUNT, &j, eta_weights);
      for(int u = 0; u < 4; ++u) {
        rows[u] = nrpyl_nc_factor_cold_degenerate[i + u];
      }
    }
    else {
      /* The negative-degeneracy endpoint is already the binary32
       * Maxwell-Boltzmann limit. Reuse that represented limiting value. */
      j = 0;
      eta_weights[0] = 1.0;
      eta_weights[1] = eta_weights[2] = eta_weights[3] = 0.0;
    }
    const int sign = s == 0; /* nu_e uses +1, anti-nu_e uses -1. */
    for(int u = 0; u < 4; ++u) {
      for(int v = 0; v < 4; ++v) {
        const double w = temperature_weights[u] * eta_weights[v];
        /* Preserve the logical stencil on the constant dilute prefix. */
        const int column = j + v > offset ? j + v - offset : 0;
        const float *proton = rows[u][column][0][sign];
        const float *neutron = rows[u][column][1][sign];
        result[s][0][0] += w * proton[0];
        result[s][0][1] += w * proton[1];
        result[s][1][0] += w * neutron[0];
        result[s][1][1] += w * neutron[1];
      }
    }
  }
  /*
   * Heavy flavors have eta=0, the central knot of both symmetric grids.
   * Only temperature interpolation and the average over signs remain.
   */
  const int center
        = (cold ? NRPYL_NC_RECOIL_COLD_ETA_COUNT : NRPYL_NC_RECOIL_ETA_COUNT) / 2 - skip;
  for(int u = 0; u < 4; ++u) {
    const double w = 0.5 * temperature_weights[u];
    for(int target = 0; target < 2; ++target) {
      for(int z = 0; z < 2; ++z) {
        for(int k = 0; k < 2; ++k) {
          result[2][target][k] += w * row[u][center][target][z][k];
        }
      }
    }
  }
  return nrpyl_nc_publish_factors(result, out);
}

static inline ghl_error_codes_t nc_recoil_factors(
      const double T,
      const double eta_nue,
      const double eta_anue,
      const double minimum_T,
      const bool lte,
      double factors[3][2][2]) {
  /* The table requires the standard GRHayL baseline constants. */
  if(factors == NULL || NRPyLeakage_WM_ga != 1.25 || NRPyLeakage_WM_sinthw2 != 0.23
     || NRPyLeakage_WM_mass_MeV != 939.0) {
    return ghl_error_nrpyleakage_blocking;
  }
  const double eta[2] = { eta_nue, eta_anue };
  return nrpyl_nc_grey_batch(T, eta, minimum_T, lte, factors);
}

ghl_error_codes_t
nrpyl_nc_recoil_prepared(const double T, const double eta, double factors[3][2][2]) {
  const double table_T = T == exp(-2.0 * log(10.0)) ? NRPYL_NC_RECOIL_COLD_T_MIN : T;
  return nc_recoil_factors(
        table_T, eta, -eta, NRPYL_NC_RECOIL_COLD_T_MIN, true, factors);
}

ghl_error_codes_t nrpyl_nc_recoil_factors_extended(
      const double T,
      const double eta_nue,
      const double eta_anue,
      double factors[3][2][2]) {
  /*
   * StellarCollapse reads the 0.01 MeV knot as exp(log(10) * -2).
   * Use the table's decimal form for this exact representation only.
   */
  const double eos_cold_knot = exp(-2.0 * log(10.0));
  const double table_T = T == eos_cold_knot ? NRPYL_NC_RECOIL_COLD_T_MIN : T;
  return nc_recoil_factors(
        table_T, eta_nue, eta_anue, NRPYL_NC_RECOIL_COLD_T_MIN, false, factors);
}
#endif

ghl_error_codes_t NRPyLeakage_compute_nc_recoil_factors(
      const double T,
      const double eta_nue,
      const double eta_anue,
      double factors[3][2][2]) {
#if NRPyLeakage_enable_nc_recoil_form_factors
  return nc_recoil_factors(T, eta_nue, eta_anue, 0.1, false, factors);
#else
  (void)T;
  (void)eta_nue;
  (void)eta_anue;
  (void)factors;
  return ghl_error_nrpyleakage_blocking;
#endif
}
