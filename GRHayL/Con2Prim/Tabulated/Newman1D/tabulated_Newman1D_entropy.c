#include "../../utils_Palenzuela1D.h"

/**
 * @ingroup tab_c2p
 * @brief Recovers tabulated primitives with the Newman1D entropy method.
 *
 * Uses the conservative entropy to recover temperature. After density
 * validation, a failed recovery is retried with the EOS minimum temperature
 * as the initial guess.
 *
 * @param[in] params recovery parameters
 * @param[in] eos initialized tabulated EOS parameters
 * @param[in] metric_adm ADM metric quantities
 * @param[in] metric_aux unused; retained for the common solver interface
 * @param[in] cons_undens undensitized conservatives with finite positive density
 *                       and evolved entropy
 * @param[in,out] prims supplies the magnetic field and temperature guess;
 *                     receives recovered primitives on success
 * @param[in,out] diagnostics initialized recovery diagnostics; speed_limited
 *                           records this call's result and which_routine is
 *                           assigned only on success
 *
 * @retval ghl_error_neg_rho conservative density is nonfinite or nonpositive
 * @returns ghl_success on success, or a recovery or EOS error code on failure
 */
ghl_error_codes_t ghl_tabulated_Newman1D_entropy(
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric_adm,
      const ghl_ADM_aux_quantities *restrict metric_aux,
      const ghl_conservative_quantities *restrict cons_undens,
      ghl_primitive_quantities *restrict prims,
      ghl_con2prim_diagnostics *restrict diagnostics) {

  return ghl_newman_1D(true, params, eos, metric_adm, cons_undens, prims, diagnostics);
}
