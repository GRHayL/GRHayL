#include "NRPyEOS_cold.h"

/**
 * @ingroup hyb_eos
 * @brief Computes epsilon from rho and P; usually aliased as ghl_hybrid_compute_epsilon
 *
 * @details
 * This function computes the specific internal energy using
 *
 * \f$ \epsilon = \epsilon_\mathrm{cold} + \frac{P - P_\mathrm{cold}}{\rho(\Gamma_\mathrm{th} - 1)} \f$
 *
 * @param[in] eos pointer to ghl_eos_parameters struct
 *
 * @param[in] rho density value
 *
 * @param[in] press pressure value
 *
 * @returns the specific internal energy
 */
double NRPyEOS_hybrid_compute_epsilon(
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const double press) {
  if(!isfinite(rho) || rho <= 0.0 || !isfinite(press)) {
    return NAN;
  }
  if(eos->eos_type == ghl_eos_simple
     || (eos->neos == 1 && eos->Gamma_ppoly[0] == eos->Gamma_th
         && eos->eps_integ_const[0] == 0.0)) {
    return press / rho / (eos->Gamma_th - 1.0);
  }

  double P_cold, eps_cold;
  if(rho >= eos->rho_min && rho <= eos->rho_max) {
    ghl_hybrid_compute_P_cold_and_eps_cold(eos, rho, &P_cold, &eps_cold);
  }
  else {
    const int piece = ghl_hybrid_find_polytropic_index(eos, rho);
    NRPyEOS_cold_at_density(eos, rho, piece, &P_cold, &eps_cold);
  }
  return eps_cold + (press - P_cold) / rho / (eos->Gamma_th - 1.0);
}
