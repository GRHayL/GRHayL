#ifndef GHL_RECOVERY_H_
#define GHL_RECOVERY_H_

#include "ghl_con2prim.h"
#include "../EOS/Hybrid/NRPyEOS_cold.h"
#include <float.h>

ghl_error_codes_t ghl_limit_utilde_and_compute_v_checked(
      const ghl_parameters *restrict params,
      const ghl_metric_quantities *restrict metric_adm,
      double utU[3],
      ghl_primitive_quantities *restrict prims,
      bool *restrict speed_limited);

// The energy floor and momentum correction apply only to the solver's copy.
ghl_error_codes_t ghl_prepare_1D_conservatives(
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric,
      const ghl_primitive_quantities *restrict prims,
      const bool use_energy,
      ghl_conservative_quantities *restrict cons,
      ghl_tabulated_primitive_guess_aux *restrict aux,
      ghl_con2prim_diagnostics *restrict diagnostics);

static inline double ghl_1D_tau_floor(const ghl_eos_parameters *eos, double D) {
  return eos->eos_type == ghl_eos_tabulated && eos->eps_min < 0.0 ? D * eos->eps_min
                                                                  : eos->tau_atm;
}

// A trial outside the runtime bounds still belongs to its actual polytropic piece.
static inline void ghl_recovery_cold_curve(
      const ghl_eos_parameters *eos,
      double rho,
      double *P,
      double *eps) {
  if(ghl_hybrid_compute_P_cold_and_eps_cold != NRPyEOS_compute_P_cold_and_eps_cold) {
    ghl_hybrid_compute_P_cold_and_eps_cold(eos, rho, P, eps);
    return;
  }
  const int j = eos->neos == 1 ? 0 : ghl_hybrid_find_polytropic_index(eos, rho);
  NRPyEOS_cold_at_density(eos, rho, j, P, eps);
}
#ifndef GHL_DISABLE_HDF5
ghl_error_codes_t ghl_finish_tabulated_1D(
      const ghl_eos_parameters *eos,
      bool entropy,
      bool fixed,
      double target,
      ghl_primitive_quantities *p,
      bool *projected);

ghl_error_codes_t ghl_newman_1D(
      bool entropy,
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric,
      const ghl_conservative_quantities *restrict cons,
      ghl_primitive_quantities *restrict prims,
      ghl_con2prim_diagnostics *restrict diagnostics);
#endif
#endif
