#include "../../recovery.h"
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
  fparams->compute_rho_P_eps_T_W(
    x, params, eos, cons_undens, fparams, prims, &W);

  // Eq: (33) of https://arxiv.org/pdf/1712.07538.pdf
  return x - (1.0 + prims->eps + prims->press/prims->rho)*W;
}

/**
 * @ingroup c2p_internal
 * @brief Recover tabulated primitives with a Palenzuela thermodynamic callback.
 * @author Leo Werneck
 *
 * @param[in] compute_rho_P_eps_T_W Internal energy/entropy callback for trial x
 * @param[in] use_tau Whether the callback uses the internal energy, and so tau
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
      ghl_con2prim_diagnostics *restrict diagnostics) {

  diagnostics->speed_limited = false;

  // A solve without tau must not depend on it. This value is far above any rho h W^2 and
  // S_i, so it passes the input checks, limits no S_i, and gives W = 1 at xup.
  ghl_conservative_quantities cons = *cons_undens;
  if(!use_tau) {
    cons.tau = 1e30 * cons.rho;
  }

  ghl_conservative_quantities local;
  double SU[3], B_squared, S_squared, BdotS;
  ghl_error_codes_t error = ghl_prepare_1D_recovery(
        eos, metric_adm, &cons, prims, ghl_error_c2p_singular, &local, SU, &B_squared,
        &S_squared, &BdotS, diagnostics);
  if(error) {
    return error;
  }

  // Set specific quantities for this routine (Eq. A7 of [1])
  fparams_struct fparams;
  const double invD             = 1.0/cons_undens->rho;
  fparams.compute_rho_P_eps_T_W = compute_rho_P_eps_T_W;
  fparams.evolve_T              = params->evolve_temp;
  fparams.q                     = local.tau * invD;
  fparams.r                     = S_squared * invD * invD;
  fparams.s                     = B_squared * invD;
  fparams.t                     = BdotS/pow(cons_undens->rho, 1.5);

  // Bracket x (Eq. A8 of [1])
  double xlow = 1 + fparams.q - fparams.s;
  double xup  = 2*(1 + fparams.q) - fparams.s;
  if(xlow == 0 || !use_tau) {
    // The residual is negative for x < 0, as it must be here, but can be 0/0 at x = 0.
    xlow = lower_bound_x(params, &fparams, 1 + eos->eps_min);
  }
  const double xfar = xup;
  double xnear = xlow;
  if(!use_tau) {
    // At xfar, W = 1 and rho = D, where h is largest for a given entropy.
    double W;
    compute_rho_P_eps_T_W(xfar, params, eos, cons_undens, &fparams, prims, &W);
    // If the table has no T for this entropy at rho = D, P and eps are not set.
    if(!fparams.eos_error) {
      const double h_max = 1 + prims->eps + prims->press / prims->rho;
      lower_xup(&fparams, h_max, 1e-3, &xup);
      if(params->evolve_temp) {
        // If sound is slower than light, h W grows with W at a given entropy.
        xnear = fmax(xlow, (1 - 1e-3) * h_max);
      }
    }
  }

  // Call the main function and perform the con2prim
  roots_params rparams;
  rparams.tol = 1e-15;
  rparams.max_iters = 300;
  error = ghl_brent(
        froot, params, eos, cons_undens, &fparams, prims, xnear, xup, &rparams);
  if(error && params->evolve_temp) {
    // Adjust the temperature guess and try again, without the limits from h_max
    prims->temperature = eos->T_min;
    error = ghl_brent(
          froot, params, eos, cons_undens, &fparams, prims, xlow, xfar, &rparams);
  }
  else if(error && !use_tau) {
    // At a fixed temperature h can grow as rho falls, so the root can lie above xup.
    error = ghl_brent(
          froot, params, eos, cons_undens, &fparams, prims, xup, xfar, &rparams);
  }
  if(error)
    return error;
  diagnostics->n_iter = rparams.n_iters;

  // Set core primitives using the EOS and the root
  double x = rparams.root;
  double W;
  compute_rho_P_eps_T_W(x, params, eos, cons_undens, &fparams, prims, &W);
  // Brent may probe points where the table inversion fails; only the
  // evaluation at the root sets the returned primitives
  if(fparams.eos_error) {
    return fparams.eos_error;
  }

  // Set Z
  const double Z = x*prims->rho*W;

  // Compute utilde^{i}
  double utildeU[3] = {
    W*(SU[0] + BdotS*prims->BU[0]/Z)/(Z+B_squared),
    W*(SU[1] + BdotS*prims->BU[1]/Z)/(Z+B_squared),
    W*(SU[2] + BdotS*prims->BU[2]/Z)/(Z+B_squared)
  };

  // Set prims struct
  ghl_tabulated_enforce_bounds_rho_Ye_T(eos, &prims->rho, &prims->Y_e, &prims->temperature);
  diagnostics->speed_limited = ghl_limit_utilde_and_compute_v(params, metric_adm, utildeU, prims);
  return ghl_tabulated_compute_P_eps_S_from_T(eos, prims->rho, prims->Y_e, prims->temperature,
                                              &prims->press, &prims->eps, &prims->entropy);
}
