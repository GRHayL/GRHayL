#include "ghl_nrpyeos_tabulated.h"

ghl_error_codes_t NRPyEOS_tabulated_compute_enthalpy_and_cs2(
      const ghl_eos_parameters *restrict eos,
      ghl_primitive_quantities *restrict prims,
      double *restrict enthalpy_ptr,
      double *restrict cs2_ptr) {

  if(!isfinite(prims->rho) || !isfinite(prims->Y_e) || !isfinite(prims->temperature)) {
    return ghl_error_invalid_eos_parameters;
  }
  ghl_tabulated_enforce_bounds_rho_Ye_T(eos, &prims->rho, &prims->Y_e, &prims->temperature);

  // Step 2: Get P, eps, cs2
  const ghl_error_codes_t error = ghl_tabulated_compute_P_eps_cs2_from_T(
      eos, prims->rho, prims->Y_e, prims->temperature, &prims->press, &prims->eps, cs2_ptr);

  if(error != ghl_success) {
    return error;
  }
  if(!isfinite(*cs2_ptr) || prims->rho <= 0.0) {
    return ghl_error_invalid_eos_table;
  }
  const double h = 1.0 + prims->eps + prims->press / prims->rho;

  if(!isfinite(h) || h <= 0.0) {
    return ghl_error_invalid_eos_table;
  }
  *enthalpy_ptr = h;
  return ghl_success;
}
