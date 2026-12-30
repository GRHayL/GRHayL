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
froot(const double x,
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_conservative_quantities *restrict cons_undens,
      fparams_struct *restrict fparams,
      ghl_primitive_quantities *restrict prims) {

  double W;
  fparams->compute_rho_P_eps_W(x, params, eos, cons_undens, fparams, prims, &W);

  // Eq: (33) of https://arxiv.org/pdf/1712.07538.pdf
  return x - (1.0 + prims->eps + prims->press / prims->rho) * W;
}

/**
 * @ingroup c2p_internal
 * @brief Recover hybrid primitives with a Palenzuela thermodynamic callback.
 * @author Leo Werneck
 *
 * @param[in] compute_rho_P_eps_W Internal energy/entropy callback for trial x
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
  const double invD = 1.0 / cons_undens->rho;
  fparams.compute_rho_P_eps_W = compute_rho_P_eps_W;
  fparams.q = local.tau * invD;
  fparams.r = S_squared * invD * invD;
  fparams.s = B_squared * invD;
  fparams.t = BdotS / pow(cons_undens->rho, 1.5);

  // Bracket x (Eq. A8 of [1])
  double xlow = 1 + fparams.q - fparams.s;
  double xup = 2 * (1 + fparams.q) - fparams.s;
  if(xlow == 0 || !use_tau) {
    // The residual is negative for x < 0, as it must be here, but can be 0/0 at x = 0.
    xlow = lower_bound_x(params, &fparams, 1);
  }
  if(!use_tau) {
    // At this xup, W = 1 and rho = D, where h is largest for a given entropy, except on
    // the cold-pressure floor outside [rho_min, rho_max]. There P/rho exceeds P_cold/rho
    // at rho = D by at most this factor, because W^2 <= 1 + r.
    double W;
    compute_rho_P_eps_W(xup, params, eos, cons_undens, &fparams, prims, &W);
    double h_max = 1 + prims->eps + prims->press / prims->rho;
    const double floor_factor
          = fmax(1, prims->rho / eos->rho_max)
            * fmax(1, sqrt(1 + fparams.r) * eos->rho_min / prims->rho);
    if(floor_factor > 1) {
      double P_cold, eps_cold;
      ghl_hybrid_compute_P_cold_and_eps_cold(eos, prims->rho, &P_cold, &eps_cold);
      h_max = fmax(h_max, 1 + eps_cold + floor_factor * P_cold / prims->rho);
    }
    lower_xup(&fparams, h_max, 1e-10, &xup);
  }

  // Call the main function and perform the con2prim
  roots_params rparams;
  rparams.tol = 1e-15;
  rparams.max_iters = 300;
  error = ghl_brent(
        froot, params, eos, cons_undens, &fparams, prims, xlow, xup, &rparams);
  if(error) {
    return error;
  }

  diagnostics->n_iter = rparams.n_iters;

  // Set core primitives using the EOS and the root
  double x = rparams.root;
  double W;
  compute_rho_P_eps_W(x, params, eos, cons_undens, &fparams, prims, &W);

  // Set Z
  const double Z = x * prims->rho * W;

  // Compute utilde^{i}
  double utildeU[3] = { W * (SU[0] + BdotS * prims->BU[0] / Z) / (Z + B_squared),
                        W * (SU[1] + BdotS * prims->BU[1] / Z) / (Z + B_squared),
                        W * (SU[2] + BdotS * prims->BU[2] / Z) / (Z + B_squared) };

  // Set prims struct
  diagnostics->speed_limited
        = ghl_limit_utilde_and_compute_v(params, metric_adm, utildeU, prims);
  prims->entropy = ghl_hybrid_compute_entropy_function(eos, prims->rho, prims->press);

  return ghl_success;
}
