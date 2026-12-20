#include "NRPyEOS_cold.h"

/*
 * Function     : NRPyEOS_compute_P_cold_and_eps_cold()
 * Description  : Computes P_cold and eps_cold; usually aliased as
 *                ghl_hybrid_compute_P_cold_and_eps_cold
 * Documentation: https://github.com/GRHayL/GRHayL/wiki/ghl_hybrid_compute_P_cold_and_eps_cold
*/

void NRPyEOS_compute_P_cold_and_eps_cold(
      const ghl_eos_parameters *restrict eos,
      const double rho_in,
      double *restrict P_cold_ptr,
      double *restrict eps_cold_ptr) {
  if(!isfinite(rho_in)) {
    *P_cold_ptr = *eps_cold_ptr = NAN;
    return;
  }
  double rho = rho_in;
  NRPyEOS_hybrid_enforce_bounds__rho(eos, &rho);
  if(rho == 0.0) {
    // The first piece has Gamma > 1 and vanishing integration constant.
    *P_cold_ptr = *eps_cold_ptr = 0.0;
    return;
  }
  const int piece = ghl_hybrid_find_polytropic_index(eos, rho);
  NRPyEOS_cold_at_density(eos, rho, piece, P_cold_ptr, eps_cold_ptr);
}
