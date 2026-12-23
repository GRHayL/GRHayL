#include "ghl_nrpyeos_tabulated.h"
#include "NRPyEOS_tabulated_helpers.h"
/*
 * (c) 2022 Leo Werneck
 */
ghl_error_codes_t NRPyEOS_P_eps_dPdrho_dPdeps_and_T_from_rho_Ye_h(
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const double Y_e,
      const double h,
      double *restrict P,
      double *restrict eps,
      double *restrict dPdrho,
      double *restrict dPdeps,
      double *restrict T) {

  // Step 1: Set EOS table keys
  const int keys[2] = {
    NRPyEOS_press_key,
    NRPyEOS_eps_key,
  };

  // Step 2: Declare output array
  double outvars[2] = {NAN, NAN};

  // Step 3: Perform the interpolation
  const double root_finding_precision = eos->root_finding_precision;
  const ghl_error_codes_t error = NRPyEOS_from_rho_Ye_aux_find_T_and_interpolate_n_quantities(
                                      eos, 2, root_finding_precision, rho, Y_e, h,
                                      NRPyEOS_enthalpy_key, keys, outvars, T);

  // Step 4: Check for errors
  if(error)
    return error;

  // Step 5: Update output variables
  *P   = outvars[0];
  *eps = outvars[1];

  // Step 6: Differentiate the interpolated ln(P) and ln(eps + energy_shift). Each is
  //         linear in ln(rho) and in ln(T) between table points, so a unit step in
  //         either variable gives its slope. The table's own dP/drho and dP/deps are
  //         not these slopes and can have the opposite sign.
  int idx[8];
  double delx, dely, delz, lP[3], le[3];
  NRPyEOS_get_interp_spots(eos, log(rho), log(*T), Y_e, &delx, &dely, &delz, idx);
  for(int i = 0; i < 3; i++) {
    // i = 1 lowers ln(rho) by one, and i = 2 lowers ln(T) by one.
    const double dx = delx + (i == 1), dy = dely + (i == 2);
    NRPyEOS_linterp_one(eos, idx, dx, dy, delz, &lP[i], NRPyEOS_press_key);
    NRPyEOS_linterp_one(eos, idx, dx, dy, delz, &le[i], NRPyEOS_eps_key);
  }
  const double e = *eps + eos->energy_shift;
  // Any smaller h also gives the lowest table temperature, where P depends on rho alone.
  *dPdeps = *T <= eos->table_T_min ? 0.0 : *P * (lP[0] - lP[2]) / (e * (le[0] - le[2]));
  *dPdrho = (*P * (lP[0] - lP[1]) - *dPdeps * e * (le[0] - le[1])) / rho;
  return ghl_success;
}
