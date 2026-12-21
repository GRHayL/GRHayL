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
      fparams->entropy_above_table = true;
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

  // At a positive root x=hW, h >= h0 and x^2 v^2 >= min(r,t^2/s).
  // Account for the Lorentz cap in the trial velocity before raising xlow.
  const double h0 = 1.0 + eos->eps_min;
  const double d = params->inv_sq_max_Lorentz_factor;
  if(fparams.use_entropy && fparams.evolve_T) {
    // Raising xlow can select a different entropy root where W is capped.
    // At zero, step left on the scale of xup to avoid division by x².
    if(xlow == 0.0) {
      xlow = -DBL_EPSILON * xup;
    }
  }
  else if(fparams.s > 0.0 && h0 > 0.0 && d > 0.0 && d <= 1.0) {
    const double parallel = fmin(sqrt(fparams.r), fabs(fparams.t) / sqrt(fparams.s));
    const double lower = fmin(h0 / sqrt(d), hypot(h0, parallel));
    if(xlow < lower && lower < xup) {
      xlow = lower;
    }
  }

  // Call the main function and perform the con2prim
  roots_params rparams;
  rparams.tol = 1e-15;
  rparams.max_iters = 300;
  error = ghl_brent(froot, params, eos, &local, &fparams, prims, xlow, xup, &rparams);
  if(error && fparams.evolve_T) {
    // Adjust the temperature guess and try again
    prims->temperature = eos->T_min;
    fparams.entropy_above_table = false;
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

  // On the capped entropy branch x = hW can give v² >= 1 both for a
  // genuine outflow and for a spurious low-x root. Require the independent
  // energy solve to reach the speed limit too. Only entropy takes this path.
  if(fparams.use_entropy && fparams.evolve_T && palenzuela_Wminus2(x, &fparams) <= 0.0) {
    ghl_primitive_quantities energy = *prims;
    ghl_con2prim_diagnostics check;
    ghl_initialize_diagnostics(&check);
    if(ghl_tabulated_Palenzuela1D_energy(
             params, eos, metric_adm, NULL, cons_undens, &energy, &check)
       || !check.speed_limited) {
      return ghl_error_c2p_singular;
    }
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
