#include "../../recovery.h"
#include "newman_cubic.h"

static ghl_error_codes_t ghl_newman_energy(
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const double S_squared,
      const double BdotS,
      const double B_squared,
      const double *restrict SU,
      const ghl_metric_quantities *restrict metric_adm,
      const ghl_conservative_quantities *restrict cons_undens,
      ghl_primitive_quantities *restrict prims,
      const double tol_x,
      ghl_con2prim_diagnostics *restrict diagnostics) {

  // Set basic quantities from input
  double invD = 1.0 / cons_undens->rho;
  double xye = cons_undens->Y_e * invD;
  double xtemp = prims->temperature;

  // Now, begin iterative procedure to derive the primitive variables
  unsigned step = 0;
  const unsigned maxsteps = 300;
  double AtP[maxsteps + 1]; // Initial pressure plus every iteration without a reset
  int AtStep = 0;

  const double tau = cons_undens->tau; // floored by ghl_prepare_1D_recovery
  const double e = tau + cons_undens->rho;
  const double a0 = e + 0.5 * B_squared;
  double R0;
  ghl_error_codes_t cubic_error
        = newman_scaled_gram(a0, B_squared, S_squared, BdotS, &R0);
  if(cubic_error) {
    return cubic_error;
  }
  double a, z, invW, W;

  // Now initialize the pressure and AtP
  double P_old, xprs = 0.0;
  AtP[0] = xprs;

  // Leo mod: compute auxiliary variables so we can find eps
  const double q = tau * invD;
  const double s = B_squared * invD;
  const double t = BdotS / (pow(cons_undens->rho, 1.5));

  bool conacc = false;
  do {
    P_old = xprs;
    step++;

    a = e + xprs + 0.5 * B_squared;
    cubic_error = newman_cubic_state(
          a, a0, R0, B_squared, S_squared, BdotS, params->max_Lorentz_factor, &z, &invW,
          &W);
    if(cubic_error) {
      return cubic_error;
    }

    // Set the prims (eps is computed as in Palenzuela et al.)
    // See e.g., Eq. (44) of https://arxiv.org/pdf/1712.07538.pdf
    double x = z * invD;
    double xrho = cons_undens->rho * invW;
    double xeps = -1.0 + (1.0 - W * W) * x * invW
                  + W * (1.0 + q - s + 0.5 * (s * invW * invW + (t * t) / (x * x)));
    ghl_tabulated_enforce_bounds_rho_Ye_eps(eos, &xrho, &xye, &xeps);
    const ghl_error_codes_t error
          = ghl_tabulated_compute_P_T_from_eps(eos, xrho, xye, xeps, &xprs, &xtemp);
    if(error) {
      // Stale xprs would equal P_old and pass the convergence test below
      return error;
    }

    if(!isfinite(xprs)) {
      return ghl_error_c2p_singular;
    }

    AtStep++;
    AtP[AtStep] = xprs;
    if(AtStep >= 2 && newman_aitken_pressure(AtP, AtStep, e, B_squared, &xprs)) {
      AtStep = 0;
      conacc = true;
      AtP[0] = xprs;
    }
  } while(fabs(xprs - P_old) > tol_x * (xprs + P_old) && step < maxsteps);

  if(step >= maxsteps) {
    return ghl_error_c2p_max_iter;
  }

  diagnostics->n_iter = step;

  // Reuse the last root if the converged pressure gives the same cubic.
  const double a_final = e + xprs + 0.5 * B_squared;
  if(conacc && a_final != a) {
    cubic_error = newman_cubic_state(
          a_final, a0, R0, B_squared, S_squared, BdotS, params->max_Lorentz_factor, &z,
          &invW, &W);
    if(cubic_error) {
      return cubic_error;
    }
  }

  // Set the primitives
  double utildeU[3];
  for(int i = 0; i < 3; i++) {
    utildeU[i] = W * ((SU[i] + (BdotS / z) * prims->BU[i]) / (z + B_squared));
    if(!isfinite(utildeU[i])) {
      return ghl_error_c2p_singular;
    }
  }
  prims->rho = cons_undens->rho * invW;
  prims->Y_e = xye;
  prims->temperature = xtemp;
  ghl_tabulated_enforce_bounds_rho_Ye_T(
        eos, &prims->rho, &prims->Y_e, &prims->temperature);
  diagnostics->speed_limited
        = ghl_limit_utilde_and_compute_v(params, metric_adm, utildeU, prims);
  if(!isfinite(prims->u0) || prims->u0 <= 0.0 || !isfinite(prims->vU[0])
     || !isfinite(prims->vU[1]) || !isfinite(prims->vU[2])) {
    return ghl_error_c2p_singular;
  }
  return ghl_tabulated_compute_P_eps_S_from_T(
        eos, prims->rho, prims->Y_e, prims->temperature, &prims->press, &prims->eps,
        &prims->entropy);
}

/**
 * @ingroup tab_c2p
 * @brief Recovers tabulated primitives with the Newman1D energy method.
 *
 * Uses the specific internal energy to recover temperature. After input
 * validation, a failed recovery is retried with the EOS minimum temperature
 * as the initial guess.
 *
 * @param[in] params recovery parameters
 * @param[in] eos initialized tabulated EOS parameters
 * @param[in] metric_adm ADM metric quantities
 * @param[in] metric_aux unused; retained for the common solver interface
 * @param[in] cons_undens undensitized conservatives with finite positive D and
 *                       D + tau
 * @param[in,out] prims supplies the magnetic field and temperature guess;
 *                     receives recovered primitives on success
 * @param[in,out] diagnostics initialized recovery diagnostics; speed_limited
 *                           records this call's result, tau_fix and Stilde_fix
 *                           record limits on the local tau and momentum, and
 *                           which_routine is assigned only on success
 *
 * @retval ghl_error_neg_rho conservative density is nonfinite or nonpositive
 * @returns ghl_success on success, or a recovery or EOS error code on failure
 */
ghl_error_codes_t ghl_tabulated_Newman1D_energy(
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric_adm,
      const ghl_ADM_aux_quantities *restrict metric_aux,
      const ghl_conservative_quantities *restrict cons_undens,
      ghl_primitive_quantities *restrict prims,
      ghl_con2prim_diagnostics *restrict diagnostics) {

  diagnostics->speed_limited = false;

  // Step 1: Compute auxiliary quantities
  ghl_conservative_quantities local;
  double SU[3], Bsq, Ssq, BdotS;
  ghl_error_codes_t error = ghl_prepare_1D_recovery(
        eos, metric_adm, cons_undens, prims, ghl_error_newman_invalid_discriminant,
        &local, SU, &Bsq, &Ssq, &BdotS, diagnostics);
  if(error) {
    return error;
  }

  // Step 2: Call the Newman routine that uses the energy to recover T
  const double tol_x = 1e-15;
  error = ghl_newman_energy(
        params, eos, Ssq, BdotS, Bsq, SU, metric_adm, &local, prims, tol_x, diagnostics);

  if(error) {
    prims->temperature = eos->T_min;
    error = ghl_newman_energy(
          params, eos, Ssq, BdotS, Bsq, SU, metric_adm, &local, prims, tol_x,
          diagnostics);
  }
  if(error == ghl_success) {
    diagnostics->which_routine = ghl_con2prim_id_Newman1D;
  }
  return error;
}
