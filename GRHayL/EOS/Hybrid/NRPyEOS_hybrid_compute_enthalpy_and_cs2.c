#include "ghl_nrpyeos_hybrid.h"
#include <float.h>

/**
 * @ingroup hyb_eos
 * @brief Computes the enthalpy and the sound speed squared;
 *        usually aliased as ghl_hybrid_compute_enthalpy_and_cs2
 *
 * @details
 * This function computes the specific enthalpy and sound speed squared for the
 * hybrid EOS by combining the cold EOS contribution with the thermal piece
 * implied by the primitive variables.
 *
 * @param[in] eos pointer to ghl_eos_parameters struct
 *
 * @param[in,out] prims Reconstructed Hybrid faces are bounded in density and
 * pressure. A projection also updates energy and entropy before speeds or fluxes.
 *
 * @param[out] enthalpy_ptr pointer to enthalpy
 *
 * @param[out] cs2_ptr pointer to squared sound speed
 *
 * @returns an error for invalid thermodynamics or acausal sound speed
 */
ghl_error_codes_t NRPyEOS_hybrid_compute_enthalpy_and_cs2(
      const ghl_eos_parameters *restrict eos,
      ghl_primitive_quantities *restrict prims,
      double *restrict enthalpy_ptr,
      double *restrict cs2_ptr) {

  double rho = prims->rho;
  double P = prims->press;
  const double Gamma_th = eos->Gamma_th;
  if(!isfinite(rho) || rho <= 0.0
     || !isfinite(P) || P < 0.0) {
    return ghl_error_invalid_eos_parameters;
  }

  double h, cs2, eps;
  if(eos->eos_type == ghl_eos_simple) {
    if(rho < eos->rho_min || rho > eos->rho_max || P < eos->press_min || P > eos->press_max) {
      return ghl_error_invalid_eos_parameters;
    }
    eps = P / rho / (Gamma_th - 1.0);
    h = 1.0 + Gamma_th * eps;
    cs2 = Gamma_th * (P / rho) / h;
  }
  else {
    // Independent reconstruction of rho and P can cross the cold curve.
    rho = ghl_clamp(rho, eos->rho_min, eos->rho_max);
    double Pc, eps_cold;
    ghl_hybrid_compute_P_cold_and_eps_cold(eos, rho, &Pc, &eps_cold);
    if(!isfinite(Pc) || Pc < 0.0) {
      return ghl_error_invalid_eos_parameters;
    }
    const double Gamma = eos->Gamma_ppoly[ghl_hybrid_find_polytropic_index(eos, rho)];
    P = fmax(Pc, P);
    const double thermal = (P - Pc) / rho;
    eps = eps_cold + thermal / (Gamma_th - 1.0);
    h = 1.0 + eps + P / rho;
    if(!isfinite(h) || h <= 0.0) {
      return ghl_error_invalid_eos_parameters;
    }
    cs2 = (Gamma * (Pc / rho) + Gamma_th * thermal) / h;
  }

  if(!isfinite(h) || !isfinite(cs2) || cs2 < 0.0 || cs2 > 1.0 + 32.0 * DBL_EPSILON) {
    return ghl_error_invalid_eos_parameters;
  }
  if(P != prims->press || rho != prims->rho) {
    const double entropy = ghl_hybrid_compute_entropy_function(eos, rho, P);
    if(!isfinite(entropy)) {
      return ghl_error_invalid_eos_parameters;
    }
    prims->rho = rho;
    prims->press = P;
    prims->eps = eps;
    prims->entropy = entropy;
  }
  *enthalpy_ptr = h;
  *cs2_ptr = fmin(1.0, cs2);
  return ghl_success;
}
