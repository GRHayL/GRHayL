#include "../../../utils_Noble.h"
// Adapted from HARM:
/***********************************************************************************
******************************* HARM License ***************************************
************************************************************************************

    Copyright 2005 Scott C. Noble, Charles F. Gammie,
                   Jonathan C. McKinney, and Luca Del Zanna

    This file is part of PVS-GRMHD.

    PVS-GRMHD is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    PVS-GRMHD is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with PVS-GRMHD; if not, write to the Free Software
    Foundation, Inc., 51 Franklin St, Fifth Floor, Boston, MA  02110-1301  USA

***********************************************************************************/

/**
 * @ingroup hyb_c2p
 * @brief Solves for the primitive variables using the Noble1D method
 *
 * @details Solves the energy equation for Z, deriving the squared velocity
 * from the momentum equation. Pressure derivatives use the bounded hybrid
 * cold EOS. Invalid Newton steps return a recoverable failure.
 *
 * @param[in] params pointer to ghl_parameters struct
 *
 * @param[in] eos pointer to ghl_eos_parameters struct
 *
 * @param[in] metric_adm pointer to ghl_metric_quantities struct with ADM metric
 *
 * @param[in] metric_aux pointer to ghl_ADM_aux_quantities struct
 *
 * @param[in] cons_undens pointer to ghl_conservative_quantities struct with
 *                          **undensitized** conservative variables
 *
 * @param[in,out] prims pointer to ghl_primitive_quantities struct;
 *                          input is initial guess for iterative solver;
 *                          output is the primitives consistent with the
 *                          input conservatives
 *
 * @param[out] diagnostics diagnostics for this direct solver call
 *
 * @returns error code for any Con2Prim failures
 */
ghl_error_codes_t ghl_hybrid_Noble1D(
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric_adm,
      const ghl_ADM_aux_quantities *restrict metric_aux,
      const ghl_conservative_quantities *restrict cons_undens,
      ghl_primitive_quantities *restrict prims,
      ghl_con2prim_diagnostics *restrict diagnostics) {

  diagnostics->speed_limited = false;

  double gnr_out[1];

  harm_aux_vars_struct harm_aux;

  // Calculate Z:
  ghl_error_codes_t error = ghl_initialize_Noble(
        params, eos, metric_adm, metric_aux, cons_undens, prims, &harm_aux, &gnr_out[0]);
  if(error) {
    return error;
  }

  // To be consistent with entropy variants, unused argument 0.0 is needed
  const ghl_error_codes_t retval = ghl_general_newton_raphson(
        eos, &harm_aux, 1, 0.0, gnr_out, ghl_validate_1D, ghl_func_1D);

  const double Z = gnr_out[0];

  /* Problem with solver, so return denoting error before doing anything further */
  if(retval != 0) {
    return retval;
  }
  else if(Z <= 0. || Z > 1e20) {
    return ghl_error_invalid_Z;
  }

  // The successful 1D validator already requires this v^2 to be finite and < 1.
  double vsq = ghl_vsq_calc(&harm_aux, Z);
  if(vsq < 0.0) {
    if(vsq > -1e-15)  {
      vsq = 0.0;
    } else {
      //v should be real!
      return ghl_error_neg_vsq;
    }
  }

  // Recover the primitive variables from the scalars and conserved variables:
  const ghl_error_codes_t final_error = ghl_finalize_Noble(
        params, eos, metric_adm, metric_aux, cons_undens, &harm_aux, Z, vsq, prims,
        &diagnostics->speed_limited);
  if(final_error) {
    return final_error;
  }
  if(!ghl_Noble_pressure_is_valid(prims->press)) {
    return ghl_error_neg_pressure;
  }

  /* Done! */
  diagnostics->n_iter = harm_aux.n_iter;
  diagnostics->thermodynamic_limited = false;
  diagnostics->which_routine = ghl_con2prim_id_Noble1D;
  return ghl_success;
}
