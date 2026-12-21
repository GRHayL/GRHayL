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
 * @return Residual x - hW or its continuation above the table ceiling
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
  fparams->eos_error = ghl_success;
  fparams->compute_rho_P_eps_T_W(
    x, params, eos, cons_undens, fparams, prims, &W);

  if(!isfinite(W)) {
    return NAN;
  }
  if(fparams->eos_error) {
    if(!fparams->evolve_T || fparams->eos_error != ghl_error_table_bisection) {
      return NAN;
    }
    // A Brent trial can exceed the local table ceiling even for an in-table
    // root. Extend only the residual. The root must pass its own inversion.
    double Pmax, eps_max, Smax;
    const ghl_error_codes_t error = ghl_tabulated_compute_P_eps_S_from_T(
          eos, prims->rho, prims->Y_e, eos->table_T_max, &Pmax, &eps_max, &Smax);
    if(error) {
      fparams->eos_error = error;
      return NAN;
    }
    if(!isfinite(Pmax) || !isfinite(eps_max) || !isfinite(Smax)
       || !(fparams->use_entropy ? prims->entropy > Smax : prims->eps > eps_max)) {
      return NAN;
    }

    if(fparams->use_entropy) {
      fparams->entropy_above_table++;
      // For P >= 0, h >= 1 + eps_min bounds the residual from above.
      // Using h(T_max) can introduce an extra zero outside the table.
      return x - (1.0 + eos->eps_min) * W;
    }
    // The energy equation supplies eps(x) independently of the EOS.
    return x - (1.0 + prims->eps + Pmax / prims->rho) * W;
  }
  // Eq: (33) of https://arxiv.org/pdf/1712.07538.pdf
  return x - (1.0 + prims->eps + prims->press/prims->rho)*W;
}

/**
 * @ingroup c2p_internal
 * @brief Trial entropy minus the EOS entropy at the table maximum temperature.
 *
 * Takes the arguments of froot and sets rho, P, eps and S in prims at that
 * temperature.
 * @return The entropy difference, or NaN for a singular trial or EOS failure
 */
static double entropy_ceiling(
      const double x,
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_conservative_quantities *restrict cons_undens,
      fparams_struct *restrict fparams,
      ghl_primitive_quantities *restrict prims) {

  double W;
  if(!compute_rho_W_from_x_and_conservatives(
           x, params, cons_undens, fparams, &prims->rho, &W)) {
    return NAN;
  }
  prims->temperature = eos->table_T_max;
  ghl_tabulated_enforce_bounds_rho_Ye_T(
        eos, &prims->rho, &prims->Y_e, &prims->temperature);
  if(ghl_tabulated_compute_P_eps_S_from_T(
           eos, prims->rho, prims->Y_e, eos->table_T_max, &prims->press, &prims->eps,
           &prims->entropy)) {
    return NAN;
  }
  return cons_undens->entropy / W - prims->entropy;
}

// Raw W^-2 minus its value 5% below the Lorentz cap, with the arguments of froot
static double below_lorentz_cap(
      const double x,
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_conservative_quantities *restrict cons_undens,
      fparams_struct *restrict fparams,
      ghl_primitive_quantities *restrict prims) {
  return palenzuela_Wminus2(x, fparams) - params->inv_sq_max_Lorentz_factor / SQR(0.95);
}

/**
 * @ingroup c2p_internal
 * @brief Test whether a capped entropy root belongs to a slower flow.
 *
 * Where the Lorentz cap binds, W and h are constant, so x = hW can have a root
 * there even if a slower flow also solves it. Let xb be the x where raw W is 5%
 * below the cap. A negative energy residual at xb puts the energy root at a
 * smaller W. An entropy residual that is positive at xb and negative where the
 * entropy reaches the table ceiling puts another entropy root at a smaller W.
 * The 5% keeps flows at the speed limit if an error in tau lowers W at the energy
 * root by less than 5%. A relative error e lowers W by a fraction of about e W^2
 * in weak fields and by more in strong fields.
 * @param[in] x Entropy root where the cap binds
 * @param[in] xup Upper endpoint of the root search
 * @param[in] params Recovery and velocity-limit parameters
 * @param[in] eos EOS parameters
 * @param[in] cons_undens Undensitized conservatives
 * @param[in] fparams Normalized contractions
 * @param[in] prims Primitive state at x
 * @return true if both equations have a root with W more than 5% below the cap
 */
static bool slower_flow_exists(
      const double x,
      const double xup,
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_conservative_quantities *restrict cons_undens,
      const fparams_struct *restrict fparams,
      const ghl_primitive_quantities *restrict prims) {

  fparams_struct local = *fparams;
  ghl_primitive_quantities trial = *prims;
  roots_params rparams = { .tol = 1e-15, .max_iters = 300 };
  if(ghl_brent(
           below_lorentz_cap, params, eos, cons_undens, &local, &trial, x, xup,
           &rparams)) {
    return false;
  }
  const double xb = rparams.root;

  local.use_entropy = false;
  local.compute_rho_P_eps_T_W = ghl_tabulated_Palenzuela1D_energy_trial;
  if(!(froot(xb, params, eos, cons_undens, &local, &trial) < 0.0)) {
    return false;
  }

  if(ghl_brent(
           entropy_ceiling, params, eos, cons_undens, &local, &trial, xb, xup,
           &rparams)) {
    return false;
  }
  const double W = cons_undens->entropy / trial.entropy;
  if(!(rparams.root < (1.0 + trial.eps + trial.press / trial.rho) * W)) {
    return false;
  }

  local = *fparams;
  trial = *prims;
  return froot(xb, params, eos, cons_undens, &local, &trial) > 0.0;
}

/**
 * @ingroup c2p_internal
 * @brief Recover tabulated primitives with a Palenzuela thermodynamic callback.
 * @author Leo Werneck
 *
 * @param[in] compute_rho_P_eps_T_W Internal energy/entropy callback for trial x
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
      ghl_con2prim_diagnostics *restrict diagnostics) {

  diagnostics->speed_limited = false;

  ghl_conservative_quantities local;
  ghl_tabulated_primitive_guess_aux aux;
  ghl_error_codes_t error = ghl_prepare_1D_recovery(
        method, params, eos, metric_adm, cons_undens, prims, &local, &aux, diagnostics);
  if(error) {
    return error;
  }

  fparams_struct fparams
        = { .q = aux.q,
            .r = aux.r,
            .s = aux.s,
            .t = aux.t,
            .evolve_T = params->evolve_temp,
            .use_entropy = method == ghl_con2prim_id_Palenzuela1D_entropy,
            .compute_rho_P_eps_T_W = compute_rho_P_eps_T_W };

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
  if(error && fparams.evolve_T) {
    // Adjust the temperature guess and try again
    prims->temperature = eos->T_min;
    fparams.entropy_above_table = 0;
    error = ghl_brent(froot, params, eos, &local, &fparams, prims, xlow, xup, &rparams);
  }
  if(error) {
    return error == ghl_error_c2p_singular && fparams.eos_error ? fparams.eos_error
                                                                : error;
  }
  diagnostics->n_iter = rparams.n_iters;

  // Set core primitives using the EOS and the root
  double x = rparams.root;
  double W;
  fparams.eos_error = ghl_success;
  compute_rho_P_eps_T_W(x, params, eos, &local, &fparams, prims, &W);
  if(!isfinite(W) || W <= 0.0) {
    return ghl_error_c2p_singular;
  }
  if(fparams.eos_error) {
    return fparams.eos_error;
  }

  if(!isfinite(prims->rho) || prims->rho <= 0.0 || !isfinite(prims->press)
     || !isfinite(prims->eps) || !isfinite(prims->temperature)
     || !isfinite(prims->Y_e)) {
    return ghl_error_c2p_singular;
  }

  // A narrow interval can straddle the entropy ceiling without a root.
  if(fparams.entropy_above_table
     && fabs(x - (1.0 + prims->eps + prims->press / prims->rho) * W)
              > eos->root_finding_precision * fabs(x)) {
    return ghl_error_table_bisection;
  }

  if(fparams.entropy_above_table
     && palenzuela_Wminus2(x, &fparams) < params->inv_sq_max_Lorentz_factor
     && slower_flow_exists(x, xup, params, eos, &local, &fparams, prims)) {
    return ghl_error_c2p_singular;
  }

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
  ghl_tabulated_enforce_bounds_rho_Ye_T(eos, &prims->rho, &prims->Y_e, &prims->temperature);
  diagnostics->speed_limited = ghl_limit_utilde_and_compute_v(params, metric_adm, utildeU, prims);
  if(!isfinite(prims->u0) || prims->u0 <= 0.0 || !isfinite(prims->vU[0])
     || !isfinite(prims->vU[1]) || !isfinite(prims->vU[2])) {
    return ghl_error_c2p_singular;
  }
  error = ghl_tabulated_compute_P_eps_S_from_T(
        eos, prims->rho, prims->Y_e, prims->temperature, &prims->press, &prims->eps,
        &prims->entropy);
  if(error) {
    return error;
  }
  if(!isfinite(prims->press) || !isfinite(prims->eps) || !isfinite(prims->entropy)) {
    return ghl_error_c2p_singular;
  }
  return ghl_success;
}
