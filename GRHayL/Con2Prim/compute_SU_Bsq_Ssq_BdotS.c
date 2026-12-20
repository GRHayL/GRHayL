#include "recovery.h"

static bool limit_momentum(
      const ghl_metric_quantities *metric,
      double energy,
      double SD[3],
      double *S2) {
  *S2 = ghl_compute_vec2_from_vec3D(metric->gammaUU, SD);
  if(isfinite(*S2) && *S2 > 0.0 && sqrt(*S2) > energy) {
    const double factor = sqrt(0.9999) * (energy / sqrt(*S2));
    for(int i = 0; i < 3; ++i) {
      SD[i] *= factor;
    }
    *S2 = ghl_compute_vec2_from_vec3D(metric->gammaUU, SD);
    return true;
  }
  return false;
}

static void contractions(
      const ghl_metric_quantities *metric,
      const double SD[3],
      const double BU[3],
      double SU[3],
      double *B2,
      double *BS) {
  *B2 = ghl_compute_vec2_from_vec3D(metric->gammaDD, BU);
  *BS = BU[0] * SD[0] + BU[1] * SD[1] + BU[2] * SD[2];
  ghl_raise_lower_vector_3D(metric->gammaUU, SD, SU);
}

ghl_error_codes_t ghl_prepare_1D_conservatives(
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const bool use_energy,
      ghl_conservative_quantities *restrict cons,
      ghl_tabulated_primitive_guess_aux *restrict aux,
      ghl_con2prim_diagnostics *restrict diagnostics) {
  const double D = cons->rho;
  if(!isfinite(D) || D <= 0.0) {
    return ghl_error_neg_rho;
  }
  if(use_energy) {
    const double floor = ghl_1D_tau_floor(eos, D);
    if(!isfinite(D + cons->tau) || D + cons->tau <= 0.0 || !isfinite(floor)) {
      return ghl_error_c2p_singular;
    }
    if(cons->tau < floor) {
      cons->tau = floor;
      diagnostics->tau_fix = true;
    }
    if(!isfinite(D + cons->tau) || D + cons->tau <= 0.0) {
      return ghl_error_c2p_singular;
    }
    diagnostics->Stilde_fix
          |= limit_momentum(metric, D + cons->tau, cons->SD, &aux->S_squared);
  }
  else {
    aux->S_squared = ghl_compute_vec2_from_vec3D(metric->gammaUU, cons->SD);
  }
  contractions(metric, cons->SD, prims->BU, aux->SU, &aux->B_squared, &aux->BdotS);
  if(!isfinite(aux->B_squared) || aux->B_squared < 0.0 || !isfinite(aux->S_squared)
     || aux->S_squared < 0.0 || !isfinite(aux->BdotS)) {
    return ghl_error_c2p_singular;
  }
  for(int i = 0; i < 3; ++i) {
    if(!isfinite(aux->SU[i])) {
      return ghl_error_c2p_singular;
    }
  }

  aux->q = use_energy ? cons->tau / D : 0.0;
  aux->r = aux->S_squared / D / D;
  aux->s = aux->B_squared / D;
  aux->t = aux->BdotS / D / sqrt(D);
  if(!isfinite(aux->q) || !isfinite(aux->r) || !isfinite(aux->s) || !isfinite(aux->t)) {
    return ghl_error_c2p_singular;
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
 * cons_undens is unchanged. Magnetic fields use GRHayL's stored convention.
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

  // Step 1: Compute S^{2} = gamma^{ij}S_{i}S_{j}
  double SD[3] = {cons_undens->SD[0], cons_undens->SD[1], cons_undens->SD[2]};
  limit_momentum(metric_adm, fabs(cons_undens->tau + cons_undens->rho), SD, Ssq);
  contractions(metric_adm, SD, prims->BU, SU, Bsq, BdotS);
}
