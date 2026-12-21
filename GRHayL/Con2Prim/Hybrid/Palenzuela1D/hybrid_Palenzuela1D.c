#include "../../utils_Palenzuela1D.h"

/**
 * @ingroup c2p_internal
 * @brief Evaluate the Palenzuela residual x - hW for the selected EOS callback.
 * @author Leo Werneck
 *
 * Implements Eq. (33) of Siegel et al. (2018), arXiv:1712.07538.
 * @param[in] x Trial value of hW
 * @param[in] params Recovery and velocity-limit parameters
 * @param[in] eos EOS parameters
 * @param[in] cons_undens Undensitized conservatives
 * @param[in,out] fparams Normalized contractions and thermodynamic callback
 * @param[in,out] prims Primitive state evaluated at x
 * @return Residual x - (1 + eps + P/rho) W
 */
static inline double
froot(
      const double x,
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_conservative_quantities *restrict cons_undens,
      fparams_struct *restrict fparams,
      ghl_primitive_quantities *restrict prims) {

  double W;
  fparams->compute_rho_P_eps_W(
    x, params, eos, cons_undens, fparams, prims, &W);

  if(!isfinite(W)) {
    return NAN;
  }
  // Eq: (33) of https://arxiv.org/pdf/1712.07538.pdf
  return x - (1.0 + prims->eps + prims->press/prims->rho)*W;
}

/**
 * @ingroup c2p_internal
 * @brief Recover hybrid primitives with a Palenzuela thermodynamic callback.
 * @author Leo Werneck
 *
 * @param[in] compute_rho_P_eps_W Internal energy/entropy callback for trial x
 * @param[in] method Palenzuela energy or entropy method
 * @param[in] params Recovery and velocity-limit parameters
 * @param[in] eos EOS parameters
 * @param[in] metric_adm ADM metric
 * @param[in] cons_undens Undensitized conservatives
 * @param[in,out] prims Supplies magnetic fields and receives recovered primitives
 * @param[in,out] diagnostics Initialized recovery diagnostics
 * @return ghl_success on recovery; otherwise a root-finding or EOS error.
 *
 * See Palenzuela et al. (2015), arXiv:1505.01607, and Siegel et al. (2018),
 * arXiv:1712.07538. This private callback interface is not an installed API.
 */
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
      ghl_con2prim_diagnostics *restrict diagnostics) {

  diagnostics->speed_limited = false;

  ghl_conservative_quantities local;
  ghl_tabulated_primitive_guess_aux aux;
  ghl_error_codes_t error = ghl_prepare_1D_recovery(
        method, params, eos, metric_adm, cons_undens, prims, &local, &aux, diagnostics);
  if(error) {
    return error;
  }

  fparams_struct fparams = { .q = aux.q,
                             .r = aux.r,
                             .s = aux.s,
                             .t = aux.t,
                             .compute_rho_P_eps_W = compute_rho_P_eps_W };

  // Bracket x (Eq. A8 of [1])
  double xlow = 1 + fparams.q - fparams.s;
  double xup  = 2*(1 + fparams.q) - fparams.s;
  // At equipartition the lower endpoint can hit the pole in Eq. (42).
  if(xlow == 0.0) {
    xlow = -DBL_EPSILON * xup;
  }

  // Call the main function and perform the con2prim
  roots_params rparams;
  rparams.tol = 1e-15;
  rparams.max_iters = 300;
  error = ghl_brent(froot, params, eos, &local, &fparams, prims, xlow, xup, &rparams);
  if(error)
    return error;

  diagnostics->n_iter = rparams.n_iters;

  // Set core primitives using the EOS and the root
  double x = rparams.root;
  double W;
  compute_rho_P_eps_W(x, params, eos, &local, &fparams, prims, &W);

  const double Z = x*prims->rho*W;

  if(!isfinite(Z) || Z <= 0.0 || !isfinite(Z + aux.B_squared)) {
    return ghl_error_c2p_singular;
  }

  double utildeU[3];
  for(int i = 0; i < 3; ++i) {
    utildeU[i] = W * (aux.SU[i] + aux.BdotS * prims->BU[i] / Z) / (Z + aux.B_squared);
    if(!isfinite(utildeU[i])) {
      return ghl_error_c2p_singular;
    }
  }

  // Set prims struct
  diagnostics->speed_limited = ghl_limit_utilde_and_compute_v(params, metric_adm, utildeU, prims);
  if(!isfinite(prims->u0) || prims->u0 <= 0.0 || !isfinite(prims->vU[0])
     || !isfinite(prims->vU[1]) || !isfinite(prims->vU[2])) {
    return ghl_error_c2p_singular;
  }
  prims->entropy = ghl_hybrid_compute_entropy_function(eos, prims->rho, prims->press);

  return ghl_success;
}
