#include "NRPyEOS_tabulated_helpers.h"
#include "ghl_nrpyeos_tabulated.h"
/*
 * (c) 2022 Leo Werneck
 */
ghl_error_codes_t NRPyEOS_from_rho_Ye_T_interpolate_n_quantities(
      const ghl_eos_parameters *restrict eos,
      const int n,
      const double rho,
      const double Y_e,
      const double T,
      const int *restrict tablevars_keys,
      double *restrict tablevars) {

  // This function will interpolate n table quantities from
  // (rho,Ye,T). It replaces EOS_Omni calls with keytemp = 1
  if(n < 0 || n > NRPyEOS_ntablekeys) {
    return ghl_error_exceed_table_vars;
  }

  // Check table bounds for input variables
  const ghl_error_codes_t error = NRPyEOS_checkbounds(eos, rho, T, Y_e);
  if(error) {
    return error;
  }

  if(!n) {
    return ghl_success;
  }

  NRPyEOS_ray ray;
  const double lt = log(T);
  const int it = NRPyEOS_cell(eos->table_logT, eos->N_T, eos->dtempi, lt);
  if(it < 0 || !NRPyEOS_set_ray(eos, log(rho), Y_e, &ray)) {
    return ghl_error_invalid_eos_parameters;
  }
  const double w = NRPyEOS_fraction(eos->table_logT, it, lt);

  double results[NRPyEOS_ntablekeys];
  for(int i = 0; i < n; i++) {
    const int key = tablevars_keys[i];
    if(key < 0 || key >= NRPyEOS_ntablekeys) {
      return ghl_error_exceed_table_vars;
    }
    double value;
    if(key == NRPyEOS_enthalpy_key) {
      const double P = exp(NRPyEOS_interpolate(eos, &ray, it, w, NRPyEOS_press_key));
      const double shifted = exp(NRPyEOS_interpolate(eos, &ray, it, w, NRPyEOS_eps_key));
      value = 1.0 + (shifted - eos->energy_shift) + P / rho;
      if(!(P > 0 && shifted > 0 && value > 0)) {
        return ghl_error_invalid_eos_table;
      }
    }
    else {
      value = NRPyEOS_interpolate(eos, &ray, it, w, key);
      if(key == NRPyEOS_press_key || key == NRPyEOS_eps_key) {
        value = exp(value);
        if(!(value > 0)) {
          return ghl_error_invalid_eos_table;
        }
        if(key == NRPyEOS_eps_key) {
          value -= eos->energy_shift;
        }
      }
    }
    if(!isfinite(value)) {
      return ghl_error_invalid_eos_table;
    }
    results[i] = value;
  }
  for(int i = 0; i < n; i++) {
    tablevars[i] = results[i];
  }
  return ghl_success;
}
