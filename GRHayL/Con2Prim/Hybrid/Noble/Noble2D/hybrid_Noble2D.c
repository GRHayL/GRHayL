#include "../../../utils_Noble.h"
// Adapted from HARM:
/***********************************************************************************
******************************* HARM License ***************************************
************************************************************************************

    Copyright 2006 Charles F. Gammie, Jonathan C. McKinney, Scott C. Noble,
                   Gabor Toth, and Luca Del Zanna

                        HARM  version 1.0   (released May 1, 2006)

    HARM is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation; either version 2 of the License, or
    (at your option) any later version.

    HARM is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with HARM; if not, write to the Free Software
    Foundation, Inc., 51 Franklin St, Fifth Floor, Boston, MA  02110-1301  USA

***********************************************************************************/

/**
 * @ingroup hyb_c2p
 * @brief Solves for the primitive variables using the Noble2D method
 *
 * @details Solves the energy and momentum equations for Z and squared
 * velocity with derivatives of the bounded hybrid cold EOS.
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
ghl_error_codes_t ghl_hybrid_Noble2D(
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric_adm,
      const ghl_ADM_aux_quantities *restrict metric_aux,
      const ghl_conservative_quantities *restrict cons_undens,
      ghl_primitive_quantities *restrict prims,
      ghl_con2prim_diagnostics *restrict diagnostics) {

  diagnostics->speed_limited = false;

  double gnr_out[2];

  harm_aux_vars_struct harm_aux;

  // Calculate Z and vsq:
  ghl_error_codes_t error = ghl_initialize_Noble(
        params, eos, metric_adm, metric_aux, cons_undens, prims, &harm_aux, &gnr_out[0]);
  if(error) {
    return error;
  }

  gnr_out[1] = fabs(ghl_vsq_calc(&harm_aux, gnr_out[0]));
  gnr_out[1] = (gnr_out[1] > 1.0 - 1.e-15) ? (1.0 - 1.e-15) : gnr_out[1];

  // To be consistent with entropy variants, unused argument 0.0 is needed
  const ghl_error_codes_t retval = ghl_general_newton_raphson(
        eos, &harm_aux, 2, 0.0, gnr_out, ghl_validate_2D, ghl_func_2D);

  const double Z = gnr_out[0];

  /* Problem with solver, so return denoting error before doing anything further */
  if(retval != 0) {
    return retval;
  }
  else if(Z <= 0. || Z > 1e20) {
    return ghl_error_invalid_Z;
  }

  // Validation bounds v^2 to [0,1]; the final residual rejects the singular
  // derivative at exactly 1, so successful recovery already has 0 <= v^2 < 1.
  const double vsq = gnr_out[1];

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
  diagnostics->which_routine = ghl_con2prim_id_Noble2D;
  return ghl_success;
}
