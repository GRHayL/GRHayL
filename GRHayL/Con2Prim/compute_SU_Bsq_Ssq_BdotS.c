#include "recovery.h"

// Use the same local covector for the norm, raised momentum and magnetic projection.
static bool compute_contractions(
      const ghl_metric_quantities *metric,
      const double BU[3],
      ghl_conservative_quantities *local,
      ghl_tabulated_primitive_guess_aux *aux) {

  const double E = local->rho + local->tau;
  if(!isfinite(E) || E <= 0.0) {
    return false;
  }
  double *SD = local->SD;
  aux->B_squared = recovery_norm_squared(metric->gammaDD, BU);
  aux->S_squared = recovery_norm_squared(metric->gammaUU, SD);
  if(!isfinite(aux->B_squared) || !isfinite(aux->S_squared)
     || !limit_total_momentum(metric, E, 0.9999, SD, &aux->S_squared)) {
    return false;
  }
  // Preserve Cauchy-Schwarz when either squared norm rounds to zero.
  aux->BdotS = aux->B_squared == 0.0 || aux->S_squared == 0.0
                     ? 0.0
                     : BU[0] * SD[0] + BU[1] * SD[1] + BU[2] * SD[2];
  ghl_raise_lower_vector_3D(metric->gammaUU, SD, aux->SU);
  return isfinite(aux->BdotS) && isfinite(aux->SU[0]) && isfinite(aux->SU[1])
         && isfinite(aux->SU[2]);
}

ghl_error_codes_t ghl_prepare_1D_recovery(
      ghl_con2prim_id_t method,
      const ghl_parameters *params,
      const ghl_eos_parameters *eos,
      const ghl_metric_quantities *metric,
      const ghl_conservative_quantities *raw,
      const ghl_primitive_quantities *prims,
      ghl_conservative_quantities *local,
      ghl_tabulated_primitive_guess_aux *aux,
      ghl_con2prim_diagnostics *diagnostics) {

  const double D = raw->rho;
  if(!isfinite(D) || D <= 0.0) {
    return ghl_error_neg_rho;
  }
  const bool newman = method == ghl_con2prim_id_Newman1D
                      || method == ghl_con2prim_id_Newman1D_entropy;
  const double E = D + raw->tau;
  if(!isfinite(raw->tau) || !isfinite(E)) {
    return ghl_error_c2p_singular;
  }
  if(E <= 0.0) {
    return newman ? ghl_error_newman_invalid_discriminant : ghl_error_c2p_singular;
  }

  // Cold bound matter can have tau below rho_min * eps_min.
  const bool tabulated = eos->eos_type == ghl_eos_tabulated;
  if(!tabulated && eos->eos_type != ghl_eos_simple && eos->eos_type != ghl_eos_hybrid) {
    return ghl_error_unknown_eos_type;
  }
  if(tabulated && !isfinite(eos->eps_min)) {
    return ghl_error_c2p_singular;
  }
  const bool bound = tabulated && eos->eps_min < 0.0;
  const double floor_tau = bound ? D * eos->eps_min : eos->tau_atm;
  if(!isfinite(floor_tau) || (bound ? floor_tau == 0.0 : floor_tau < 0.0)) {
    return ghl_error_c2p_singular;
  }
  *local = (ghl_conservative_quantities){ .rho = D,
                                          .tau = fmax(raw->tau, floor_tau),
                                          .SD = { raw->SD[0], raw->SD[1], raw->SD[2] } };
  *aux = (ghl_tabulated_primitive_guess_aux){ 0 };
  if(!compute_contractions(metric, prims->BU, local, aux)) {
    return ghl_error_c2p_singular;
  }

  if(tabulated) {
    if(!isfinite(prims->temperature)
       || ((newman || params->evolve_temp) && prims->temperature <= 0.0)) {
      return ghl_error_c2p_singular;
    }
    if(newman) {
      const double invD = 1.0 / D;
      if(!isfinite(invD) || invD <= 0.0 || !isfinite(raw->Y_e * invD)) {
        return ghl_error_c2p_singular;
      }
      local->Y_e = raw->Y_e;
    }
    else if(!isfinite(prims->Y_e)) {
      return ghl_error_c2p_singular;
    }
  }
  if(method == ghl_con2prim_id_Newman1D_entropy
     || (method == ghl_con2prim_id_Palenzuela1D_entropy
         && (!tabulated || params->evolve_temp))) {
    if(!isfinite(raw->entropy)) {
      return ghl_error_c2p_singular;
    }
    local->entropy = raw->entropy;
  }
  if(method != ghl_con2prim_id_Newman1D_entropy
     && !normalize_recovery(local, !newman, aux)) {
    return ghl_error_c2p_singular;
  }
  if(!newman
     && (!isfinite(1.0 + aux->q - aux->s) || !isfinite(2.0 * (1.0 + aux->q) - aux->s))) {
    return ghl_error_c2p_singular;
  }

  diagnostics->tau_fix |= local->tau != raw->tau;
  for(int i = 0; i < 3; ++i) {
    diagnostics->Stilde_fix |= local->SD[i] != raw->SD[i];
  }
  return ghl_success;
}

/**
 * @ingroup c2p_internal
 * @brief Compute momentum and magnetic contractions for primitive recovery.
 * @author Leo Werneck
 *
 * If S_i gamma^ij S_j > (tau + D)^2, rescale a local copy of S_i to give
 * S^2 = 0.9999 (tau + D)^2. SU, Ssq, and BdotS all use that local momentum;
 * cons_undens is unchanged. Use finite positive D and D + tau with finite
 * momenta and rescaled magnetic field. If a squared norm underflows to zero,
 * set BdotS to zero. Invalid norms or nonfinite contractions produce NaN in
 * every output. No EOS floor is applied.
 *
 * @param[in] metric_adm ADM metric, including inverse spatial metric
 * @param[in] cons_undens Undensitized conservatives (D, tau, S_i)
 * @param[in] prims Primitives supplying the contravariant magnetic field
 * @param[out] SU Array of three raised, locally limited momentum components
 * @param[out] Bsq Magnetic norm B^i gamma_ij B^j
 * @param[out] Ssq Norm of the locally limited momentum
 * @param[out] BdotS Contraction B^i S_i using the locally limited momentum
 */
void ghl_compute_SU_Bsq_Ssq_BdotS(
      const ghl_metric_quantities *restrict metric_adm,
      const ghl_conservative_quantities *restrict cons_undens,
      const ghl_primitive_quantities *restrict prims,
      double *restrict SU,
      double *restrict Bsq,
      double *restrict Ssq,
      double *restrict BdotS) {

  ghl_conservative_quantities local
        = { .rho = cons_undens->rho,
            .tau = cons_undens->tau,
            .SD = { cons_undens->SD[0], cons_undens->SD[1], cons_undens->SD[2] } };
  ghl_tabulated_primitive_guess_aux aux;
  if(!isfinite(local.rho) || local.rho <= 0.0
     || !compute_contractions(metric_adm, prims->BU, &local, &aux)) {
    *Bsq = *Ssq = *BdotS = SU[0] = SU[1] = SU[2] = NAN;
    return;
  }
  *Bsq = aux.B_squared;
  *Ssq = aux.S_squared;
  *BdotS = aux.BdotS;
  for(int i = 0; i < 3; ++i) {
    SU[i] = aux.SU[i];
  }
}
