#ifndef PALENZUELA_H_
#define PALENZUELA_H_

#include "recovery.h"
#include "roots.h"

#ifndef GHL_DISABLE_HDF5
#include "ghl_nrpyeos_tabulated.h"

// Only skip identical cold retries for deterministic built-in EOS calls.
static inline bool ghl_builtin_1D_inversion(bool entropy, bool newman) {
  if(entropy) {
    return ghl_tabulated_enforce_bounds_rho_Ye_S == NRPyEOS_enforce_table_bounds_rho_Ye_S
           && (newman ? ghl_tabulated_compute_P_T_from_S == NRPyEOS_P_and_T_from_rho_Ye_S
                      : ghl_tabulated_compute_P_eps_T_from_S == NRPyEOS_P_eps_and_T_from_rho_Ye_S);
  }
  return ghl_tabulated_enforce_bounds_rho_Ye_eps == NRPyEOS_enforce_table_bounds_rho_Ye_eps
         && ghl_tabulated_compute_P_T_from_eps == NRPyEOS_P_and_T_from_rho_Ye_eps;
}

ghl_error_codes_t ghl_finish_tabulated_1D(
      const ghl_eos_parameters *eos,
      ghl_palenzuela_closure closure,
      double target,
      ghl_primitive_quantities *p,
      bool *projected);
#endif

// Eq. (43) of Siegel et al. (2018). Divide before squaring t/x.
static inline double
ghl_palenzuela_eps(double x, double W, double q, double r, double s, double t) {
  // Subtract the magnetic energy once. Evaluate the transverse term
  // as (s*r - t^2)/(x+s)^2 to avoid subtracting two large parallel terms.
  const double transverse = (s / (x + s)) * (r / (x + s)) - SQR(t / (x + s));
  return W - 1.0 + (1.0 - W * W) * x / W + W * ((q - 0.5 * s) - 0.5 * transverse);
}

ghl_error_codes_t ghl_solve_Palenzuela1D(
      fparams_struct *restrict f,
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric,
      const ghl_conservative_quantities *restrict cons,
      ghl_primitive_quantities *restrict prims,
      ghl_con2prim_diagnostics *restrict diagnostics);

ghl_error_codes_t ghl_tabulated_Palenzuela1D(
      ghl_palenzuela_closure closure,
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric,
      const ghl_conservative_quantities *restrict cons,
      ghl_primitive_quantities *restrict prims,
      ghl_con2prim_diagnostics *restrict diagnostics);

ghl_error_codes_t ghl_hybrid_Palenzuela1D(
      ghl_palenzuela_closure closure,
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric,
      const ghl_conservative_quantities *restrict cons,
      ghl_primitive_quantities *restrict prims,
      ghl_con2prim_diagnostics *restrict diagnostics);
#endif
