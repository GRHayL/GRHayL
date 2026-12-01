#include "ghl_m1.h"
#include "ghl_m1_closure_private.h"
#include <math.h>

ghl_error_codes_t ghl_m1_compute_closure_decomposition_diagnostic(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_rad_state *restrict rad_state,
      ghl_m1_closure_decomposition_diagnostic *restrict diagnostic) {
  if(m1_params == NULL || metric == NULL || prims == NULL || rad_state == NULL
     || diagnostic == NULL) {
    return ghl_error_m1_null_pointer;
  }

  ghl_m1_closure closure = { 0 };
  ghl_error_codes_t error = ghl_m1_compute_closure_with_primitives(
        m1_params, metric, prims, rad_state, &closure);
  if(error != ghl_success) {
    return error;
  }

  const double chi = closure.chi;
  ghl_m1_closure_decomposition_diagnostic candidate
        = { .chi_minerbo_xi = chi,
            .xi_HaHa_over_J2 = SQR(closure.xi),
            .dthin_scalar = 0.5 * (3.0 * chi - 1.0),
            .dthick_scalar = 1.5 * (1.0 - chi) };
  error = ghl_m1_closure_private_covariant_basis(
        metric, prims, rad_state, closure.four_point_compatibility, candidate.Pthin_DD,
        candidate.Pthick_DD);
  if(error != ghl_success) {
    return error;
  }

  double thick_trace = 0.0;
  for(int i = 0; i < 3; ++i) {
    candidate.Pthick_minus_Pthin_DD[i]
          = candidate.Pthick_DD[i][i] - candidate.Pthin_DD[i][i];
    if(!isfinite(candidate.Pthick_minus_Pthin_DD[i])) {
      return ghl_error_m1_invalid_state;
    }
    for(int j = 0; j < 3; ++j) {
      thick_trace += metric->gammaUU[i][j] * candidate.Pthick_DD[i][j];
    }
  }
  candidate.Pthick_trace_over_3 = thick_trace / 3.0;
  if(!isfinite(thick_trace)) {
    long double wide_trace = 0.0L;
    for(int i = 0; i < 3; ++i) {
      for(int j = 0; j < 3; ++j) {
        wide_trace += (long double)metric->gammaUU[i][j] * candidate.Pthick_DD[i][j];
      }
    }
    candidate.Pthick_trace_over_3 = (double)(wide_trace / 3.0L);
    if(!isfinite(candidate.Pthick_trace_over_3)) {
      return ghl_error_m1_invalid_state;
    }
  }
  candidate.Pthick_xx = candidate.Pthick_DD[0][0];
  *diagnostic = candidate;
  return ghl_success;
}
