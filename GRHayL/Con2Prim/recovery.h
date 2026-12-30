#ifndef GHL_RECOVERY_H
#define GHL_RECOVERY_H

#include "ghl_con2prim.h"

/**
 * @ingroup c2p_internal
 * @brief Floor tau, limit the momentum and contract it for the 1D solvers.
 *
 * Bound matter on a table with eps_min < 0 has tau as low as D eps_min, which
 * lies below tau_atm = rho_min eps_min for D > rho_min. The momentum limit in
 * ghl_compute_SU_Bsq_Ssq_BdotS() uses the floored energy in local. cons_undens
 * is unchanged.
 */
static inline ghl_error_codes_t ghl_prepare_1D_recovery(
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric_adm,
      const ghl_conservative_quantities *restrict cons_undens,
      const ghl_primitive_quantities *restrict prims,
      const ghl_error_codes_t nonpositive_energy,
      ghl_conservative_quantities *restrict local,
      double SU[3],
      double *restrict Bsq,
      double *restrict Ssq,
      double *restrict BdotS,
      ghl_con2prim_diagnostics *restrict diagnostics) {

  const double D = cons_undens->rho;
  if(!isfinite(D) || D <= 0.0) {
    return ghl_error_neg_rho;
  }
  const double S2 = ghl_compute_vec2_from_vec3D(metric_adm->gammaUU, cons_undens->SD);
  if(!isfinite(D + cons_undens->tau) || !isfinite(S2)) {
    return ghl_error_c2p_singular;
  }
  if(D + cons_undens->tau <= 0.0) {
    return nonpositive_energy;
  }

  const bool bound = eos->eos_type == ghl_eos_tabulated && eos->eps_min < 0.0;
  *local = *cons_undens;
  local->tau = fmax(cons_undens->tau, bound ? D * eos->eps_min : eos->tau_atm);
  ghl_compute_SU_Bsq_Ssq_BdotS(metric_adm, local, prims, SU, Bsq, Ssq, BdotS);

  diagnostics->tau_fix |= local->tau != cons_undens->tau;
  diagnostics->Stilde_fix |= S2 > SQR(D + local->tau);
  return ghl_success;
}

#endif // GHL_RECOVERY_H
