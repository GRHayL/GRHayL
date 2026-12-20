#include "../../../utils_Noble.h"
// Adapted from HARM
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
 * @brief Solves for the primitive variables using an entropy variant
 *        of the Noble1D method
 *
 * @details Solves for Z with nested density solves closed by conservative
 * entropy. The EOS must have one polytropic piece with Gamma_th equal to
 * Gamma_ppoly[0]. Each solve and retry receives its own Newton budget;
 * successful diagnostics count all attempted Newton iterations.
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
ghl_error_codes_t ghl_hybrid_Noble1D_entropy(
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric_adm,
      const ghl_ADM_aux_quantities *restrict metric_aux,
      const ghl_conservative_quantities *restrict cons_undens,
      ghl_primitive_quantities *restrict prims,
      ghl_con2prim_diagnostics *restrict diagnostics) {

  if((eos->eos_type != ghl_eos_simple && eos->eos_type != ghl_eos_hybrid)
     || eos->neos != 1 || eos->Gamma_th != eos->Gamma_ppoly[0]) {
    return ghl_error_invalid_eos_type;
  }

  diagnostics->speed_limited = false;

  double gnr_out[1];

  harm_aux_vars_struct harm_aux;

  double rho0, Z_last;
  ghl_error_codes_t error = ghl_initialize_Noble_entropy(
        params, eos, metric_adm, metric_aux, cons_undens, prims, sqrt(11.0), &harm_aux,
        &rho0, &Z_last);
  if(error)
    return error;

  // Make sure that Z is large enough so that v^2 < 1 :
  int i_increase = 0;
  while( (( Z_last*Z_last*Z_last * ( Z_last + 2.*harm_aux.Bsq )
            - harm_aux.QdotBsq*(2.*Z_last + harm_aux.Bsq) ) <= Z_last*Z_last*(harm_aux.Qtsq-harm_aux.Bsq*harm_aux.Bsq))
         && (i_increase < 10) ) {
    Z_last *= 10.;
    i_increase++;
  }

  gnr_out[0] = Z_last;

  ghl_error_codes_t retval = ghl_general_newton_raphson(eos, &harm_aux, 1, rho0, gnr_out, ghl_validate_1D_entropy, ghl_func_Z);

  const double Z = gnr_out[0];

  /* Problem with solver, so return denoting error before doing anything further */
  if(retval != 0) {
    return retval;
  } else if(Z <= 0. || Z > 1e20) {
    return ghl_error_invalid_Z;
  }

  double rho_g    =  rho0;
  gnr_out[0] = rho0;

  int ntries = 0;
  while (
    (retval = ghl_general_newton_raphson(eos, &harm_aux, 1, Z, gnr_out, ghl_validate_1D_entropy, ghl_func_rho))
    && (ntries++ < 10) ) {
    rho_g *= 10.0;
    gnr_out[0] = rho_g;
  }

  if(retval != 0) {
    return retval;
  }

  // Calculate v^2:
  rho0       = gnr_out[0];

  const double rel_err = (harm_aux.D != 0.0) ? fabs((harm_aux.D-rho0)/harm_aux.D) :
                         (     (rho0 != 0.0) ? fabs((harm_aux.D-rho0)/rho0) : 0.0);
  const double utsq = (rel_err > 1e-15) ? (harm_aux.D-rho0)*(harm_aux.D+rho0)/(rho0*rho0) : 0.0;

  if(utsq < 0.0) {
    return ghl_error_neg_vsq;
  }

  // Recover the primitive variables from the scalars and conserved variables:
  const double Wsq = 1.0+utsq;
  const double W   = sqrt(Wsq);

  prims->rho = rho0;

  if(prims->rho <= 0.0) {
    return ghl_error_neg_rho;
  }

  const ghl_error_codes_t final_error = ghl_finalize_Noble_entropy(
        params, eos, metric_adm, metric_aux, cons_undens, &harm_aux, Z, W, prims,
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
  diagnostics->which_routine = ghl_con2prim_id_Noble1D_entropy;
  return ghl_success;
}
