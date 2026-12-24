#ifndef PALENZUELA_H_
#define PALENZUELA_H_

#include "ghl_con2prim.h"
#include "roots.h"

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
 */
static inline void compute_rho_W_from_x_and_conservatives(
      const double x,
      const ghl_parameters *restrict params,
      const ghl_conservative_quantities *restrict cons_undens,
      const fparams_struct *restrict fparams,
      double *restrict rho_ptr,
      double *restrict W_ptr) {

  // Step 1: Unpack the fparams struct
  const double r = fparams->r;
  const double s = fparams->s;
  const double t = fparams->t;

  // Step 2: Compute W
  double Wminus2 = 1.0 - (x * x * r + (2 * x + s) * t * t) / (x * x * (x + s) * (x + s));
  Wminus2 = ghl_clamp(Wminus2, params->inv_sq_max_Lorentz_factor, 1.0);
  const double W = pow(Wminus2, -0.5);

  // Step 3: Compute rho
  const double rho = cons_undens->rho / W;

  // Step 4: Set the output
  *rho_ptr = rho;
  *W_ptr = W;
}

/**
 * @ingroup c2p_internal
 * @brief Lower bound of the root x = h W that does not depend on tau
 *
 * With r = S^2/D^2 and s = B^2/D, S_i = (rho h W^2 + B^2) v_i - (v.B) B_i gives
 * (x + s)^2 >= h^2 + r. If W is limited, x = h W_max can lie below this bound.
 *
 * @param[in] params Parameters supplying the maximum Lorentz factor
 * @param[in] fparams Normalized contractions r and s from roots.h
 * @param[in] h_min Lower bound of h
 * @return Lower bound of x, at least h_min. For cold matter without B^i it equals the
 *         root, so a margin for roundoff keeps the root inside the interval.
 */
static inline double lower_bound_x(
      const ghl_parameters *restrict params,
      const fparams_struct *restrict fparams,
      const double h_min) {

  const double x_min = sqrt(h_min * h_min + fparams->r) - fparams->s;
  const double x_lim = h_min * params->max_Lorentz_factor;
  return fmax(h_min, (1 - 1e-10) * fmin(x_min, x_lim));
}

/**
 * @ingroup c2p_internal
 * @brief Lower the upper end of the search to a bound that does not depend on tau
 *
 * The momentum equation above also gives x^2 <= h^2 + r.
 *
 * @param[in] fparams Normalized contraction r from roots.h
 * @param[in] h_max Upper bound of h
 * @param[in] slack Relative error of h_max; it keeps the root inside the interval
 * @param[in,out] xup Upper end of the search. A nonfinite value is kept, so that
 *                    ghl_brent rejects a nonfinite B^2.
 */
static inline void lower_xup(
      const fparams_struct *restrict fparams,
      const double h_max,
      const double slack,
      double *restrict xup) {

  const double x_max = (1 + slack) * sqrt(h_max * h_max + fparams->r);
  if(x_max < *xup) {
    *xup = x_max;
  }
}

/*
 * Function prototypes
 */
ghl_error_codes_t ghl_tabulated_Palenzuela1D(
      void compute_rho_P_eps_T_W(
            const double x,
            const ghl_parameters *restrict params,
            const ghl_eos_parameters *restrict eos,
            const ghl_conservative_quantities *restrict cons_undens,
            fparams_struct *restrict fparams,
            ghl_primitive_quantities *restrict prims,
            double *restrict W_ptr),
      const bool use_tau,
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
      const bool use_tau,
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric_adm,
      const ghl_conservative_quantities *restrict cons_undens,
      ghl_primitive_quantities *restrict prims,
      ghl_con2prim_diagnostics *restrict diagnostics);

#endif // PALENZUELA_H_
