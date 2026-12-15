#include "ghl_m1.h"
#include "ghl_m1_utils.h"

ghl_error_codes_t ghl_m1_compute_Jthick(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const ghl_m1_rad_state *restrict rad_state,
      double *restrict Jthick,
      bool *restrict Jthick_is_valid) {
  if(m1_params == NULL || metric == NULL || prims == NULL || rad_state == NULL
     || Jthick == NULL || Jthick_is_valid == NULL) {
    return ghl_error_m1_null_pointer;
  }

  ghl_error_codes_t error
        = ghl_m1_validate_realizability_state(m1_params, metric, rad_state, 64.0, NULL);
  if(error != ghl_success) {
    return error;
  }

  double V_con[3];
  double W = 0.0;
  error = ghl_m1_compute_eulerian_velocity_validated(metric, prims, V_con, NULL, &W);
  if(error != ghl_success) {
    return error;
  }

  /* Normalize large and tiny energies by a common binary scale. */
  const int exponent = ghl_m1_energy_exponent(rad_state->E);
  const double E = scalbn(rad_state->E, -exponent);
  double F[3];
  for(int i = 0; i < 3; ++i) {
    F[i] = scalbn(rad_state->F[i], -exponent);
  }
  const double J_local
        = scalbn(ghl_m1_thick_energy(metric, prims, V_con, W, E, F), exponent);
  if(!isfinite(J_local)) {
    *Jthick = J_local;
    *Jthick_is_valid = false;
    return ghl_success;
  }

  *Jthick = J_local;
  *Jthick_is_valid = (J_local > 0.0);
  return ghl_success;
}
