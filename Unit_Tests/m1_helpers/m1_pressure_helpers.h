#ifndef M1_PRESSURE_HELPERS_H_
#define M1_PRESSURE_HELPERS_H_

#include "../../GRHayL/Radiation/ghl_m1_minerbo_pressure.h"

static inline ghl_error_codes_t m1_test_compute_minerbo_decomposition(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_rad_state *restrict rad_state,
      double Pthin[3][3],
      double Pthick[3][3]) {
  if(m1_params == NULL || metric == NULL || prims == NULL || rad_state == NULL
     || Pthin == NULL || Pthick == NULL) {
    return ghl_error_m1_null_pointer;
  }
  ghl_error_codes_t error
        = ghl_m1_validate_realizability_state(m1_params, metric, rad_state, 128.0, NULL);
  if(error != ghl_success) {
    return error;
  }
  minerbo_workspace ws;
  error = build_minerbo_workspace(metric, prims, rad_state, &ws, NULL, false);
  if(error != ghl_success) {
    return error;
  }
  double thin_candidate[3][3], thick_candidate[3][3];
  for(int i = 0; i < 3; ++i) {
    for(int j = 0; j < 3; ++j) {
      thin_candidate[i][j] = 0.0;
      thick_candidate[i][j] = 0.0;
      for(int k = 0; k < 3; ++k) {
        for(int l = 0; l < 3; ++l) {
          thin_candidate[i][j] += ghl_m1_tensor_term(
                metric->gammaUU[i][k], metric->gammaUU[j][l], ws.PthinDD[k + 1][l + 1]);
          thick_candidate[i][j] += ghl_m1_tensor_term(
                metric->gammaUU[i][k], metric->gammaUU[j][l], ws.PthickDD[k + 1][l + 1]);
        }
      }
    }
  }
  for(int i = 0; i < 3; ++i) {
    for(int j = 0; j < 3; ++j) {
      Pthin[i][j] = thin_candidate[i][j];
      Pthick[i][j] = thick_candidate[i][j];
    }
  }
  return ghl_success;
}

static inline ghl_error_codes_t m1_test_closure_finish_evaluation(
      const ghl_metric_quantities *const metric,
      const double PDD[4][4],
      const double energy_scale,
      const double W,
      const double J,
      const double H2,
      const double scale,
      const double xi,
      const double chi,
      ghl_m1_closure_evaluation *const evaluation) {
  const ghl_error_codes_t error
        = evaluate_lowered_pressure(PDD, J, H2, scale, xi, chi, evaluation);
  if(error == ghl_success) {
    raise_minerbo_pressure(metric, energy_scale, W, evaluation);
  }
  return error;
}

#endif // M1_PRESSURE_HELPERS_H_
