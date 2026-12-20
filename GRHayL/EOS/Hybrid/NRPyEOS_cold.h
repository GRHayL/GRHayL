#ifndef NRPYEOS_COLD_H
#define NRPYEOS_COLD_H

#include "ghl_nrpyeos_hybrid.h"

// Evaluate a single analytic piece at a positive density. Callers that
// enforce density limits must do so before selecting the piece.
static inline void NRPyEOS_cold_at_density(
      const ghl_eos_parameters *restrict eos,
      const double rho,
      const int piece,
      double *restrict P,
      double *restrict eps) {
  const double Gamma = eos->Gamma_ppoly[piece];
  *P = eos->K_ppoly[piece] * (Gamma == 2.0 ? rho * rho : pow(rho, Gamma));
  *eps = *P / rho / (Gamma - 1.0) + eos->eps_integ_const[piece];
}

#endif
