#ifndef PALENZUELA_H_
#define PALENZUELA_H_

#include "recovery.h"
#include "roots.h"

// Eq. (42) of Siegel et al. (2018) before imposing the Lorentz factor limit.
static inline double
palenzuela_Wminus2(const double x, const fparams_struct *restrict fparams) {
  const double r = fparams->r;
  const double s = fparams->s;
  const double t = fparams->t;

  const double denominator = x * x * (x + s) * (x + s);
  if(!isfinite(denominator) || denominator <= 0.0) {
    return NAN;
  }
  return 1.0 - (x * x * r + (2 * x + s) * t * t) / denominator;
}

/**
 * @ingroup c2p_internal
 * @brief Compute rest-mass density and Lorentz factor from a Palenzuela iterate.
 * @author Leo Werneck
 *
 * Computes rho and W from x and the conservative variables using Eq. (42)
 * of https://arxiv.org/pdf/1712.07538.pdf and rho = D/W.
 *
 * @param[in] x Trial value of h W
 * @param[in] params Parameters supplying the maximum Lorentz factor
 * @param[in] cons_undens Undensitized conservatives supplying D = rho W
 * @param[in] fparams Normalized contractions r, s, and t from roots.h
 * @param[out] rho_ptr Rest-mass density D/W
 * @param[out] W_ptr Lorentz factor, limited to [1, max_Lorentz_factor]
 * @return false for a singular trial
 */
static inline bool compute_rho_W_from_x_and_conservatives(
      const double x,
      const ghl_parameters *restrict params,
      const ghl_conservative_quantities *restrict cons_undens,
      const fparams_struct *restrict fparams,
      double *restrict rho_ptr,
      double *restrict W_ptr) {

  double Wminus2 = palenzuela_Wminus2(x, fparams);
  if(!isfinite(Wminus2)) {
    return false;
  }
  Wminus2        = ghl_clamp(Wminus2, params->inv_sq_max_Lorentz_factor, 1.0);
  const double W = 1.0 / sqrt(Wminus2);

  const double rho = cons_undens->rho/W;

  *rho_ptr = rho;
  *W_ptr   = W;
  return isfinite(W) && W > 0.0 && isfinite(rho) && rho > 0.0;
}

/*
 * Function prototypes
 */
void ghl_tabulated_Palenzuela1D_energy_trial(
      const double x,
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_conservative_quantities *restrict cons_undens,
      fparams_struct *restrict fparams,
      ghl_primitive_quantities *restrict prims,
      double *restrict W_ptr);

ghl_error_codes_t ghl_tabulated_Palenzuela1D(
      void compute_rho_P_eps_T_W(
            const double x,
            const ghl_parameters *restrict params,
            const ghl_eos_parameters *restrict eos,
            const ghl_conservative_quantities *restrict cons_undens,
            fparams_struct *restrict fparams,
            ghl_primitive_quantities *restrict prims,
            double *restrict W_ptr),
      const ghl_con2prim_id_t method,
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric_adm,
      const ghl_conservative_quantities *restrict cons_undens,
      ghl_primitive_quantities *restrict prims,
      ghl_con2prim_diagnostics *restrict diagnostics);

ghl_error_codes_t ghl_hybrid_Palenzuela1D(
      void compute_rho_P_eps_W(
            const double x,
            const ghl_parameters *restrict params,
            const ghl_eos_parameters *restrict eos,
            const ghl_conservative_quantities *restrict cons_undens,
            fparams_struct *restrict fparams,
            ghl_primitive_quantities *restrict prims,
            double *restrict W_ptr),
      const ghl_con2prim_id_t method,
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric_adm,
      const ghl_conservative_quantities *restrict cons_undens,
      ghl_primitive_quantities *restrict prims,
      ghl_con2prim_diagnostics *restrict diagnostics);

#endif // PALENZUELA_H_
