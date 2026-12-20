#include "../../utils_Noble.h"
#include "../../recovery.h"
#include "ghl_nrpyeos_tabulated.h"

#include <float.h>

#include "../../../EOS/Tabulated/interpolators/NRPyEOS_tabulated_helpers.h"

/**
 * @ingroup c2p_internal
 * @brief Bounds a finite state for tabulated enthalpy inversion.
 * @return ghl_success or a recoverable table-inversion error.
 */
static ghl_error_codes_t enforce_bounds_rho_Ye_h(
      const ghl_eos_parameters *restrict eos,
      double *restrict rho,
      double *restrict Y_e,
      double *restrict h) {

  if(!isfinite(*rho) || !isfinite(*Y_e) || !isfinite(*h) || *h <= 0.0) {
    return ghl_error_table_bisection;
  }

  *rho = ghl_clamp(*rho, eos->rho_min, eos->rho_max);
  *Y_e = ghl_clamp(*Y_e, eos->Y_e_min, eos->Y_e_max);

  if(*rho <= 0.0 || *rho < eos->table_rho_min || *rho > eos->table_rho_max
     || *Y_e < eos->table_Y_e[0] || *Y_e > eos->table_Y_e[eos->N_Ye - 1]) {
    return ghl_error_table_bisection;
  }
  // A physical table endpoint may round just outside the log axis.
  const double lr = log(*rho);
  if(!isfinite(lr) || (lr < eos->table_logrho[0] && *rho != eos->table_rho_min)
     || (lr > eos->table_logrho[eos->N_rho - 1] && *rho != eos->table_rho_max)) {
    return ghl_error_table_bisection;
  }
  return ghl_success;
}

/**
 * @ingroup c2p_internal
 * @brief Initializes the tabulated Noble enthalpy and squared-velocity guesses.
 */
static ghl_error_codes_t tabulated_initialize_Noble(
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric_adm,
      const ghl_ADM_aux_quantities *restrict metric_aux,
      const ghl_conservative_quantities *restrict cons_undens,
      const ghl_primitive_quantities *restrict prims,
      harm_aux_vars_struct *restrict harm_aux,
      double *restrict Z_ptr,
      double *restrict vsq_ptr) {

  // Shared initialization validates conservative density before using it.
  ghl_error_codes_t error = ghl_initialize_Noble(
        params, eos, metric_adm, metric_aux, cons_undens, prims, harm_aux, Z_ptr);
  if(error) {
    return error;
  }

  const double v_valenciaU[3] = {
    metric_adm->lapseinv * (prims->vU[0] + metric_adm->betaU[0]),
    metric_adm->lapseinv * (prims->vU[1] + metric_adm->betaU[1]),
    metric_adm->lapseinv * (prims->vU[2] + metric_adm->betaU[2]),
  };
  double vsq = ghl_compute_vec2_from_vec3D(metric_adm->gammaDD, v_valenciaU);
  if(!isfinite(vsq)) {
    return ghl_error_invalid_utsq;
  }
  vsq = ghl_clamp(vsq, 0.0, 1.0 - 1e-15);
  const double Wsq = 1.0 / (1.0 - vsq);
  const double W = sqrt(Wsq);

  double rho = cons_undens->rho / W;
  double Y_e = cons_undens->Y_e / cons_undens->rho;
  double T = prims->temperature;
  // Shared initialization made D finite; the bounded velocity gives W >= 1,
  // so D/W may underflow but cannot become nonfinite.
  if(!isfinite(Y_e) || !isfinite(T)) {
    return ghl_error_table_bisection;
  }
  ghl_tabulated_enforce_bounds_rho_Ye_T(eos, &rho, &Y_e, &T);

  double press = 0.0;
  double eps = 0.0;
  error = ghl_tabulated_compute_P_eps_from_T(eos, rho, Y_e, T, &press, &eps);
  if(error != ghl_success || !isfinite(press) || !isfinite(eps)) {
    return ghl_error_table_bisection;
  }

  harm_aux->Y_e = Y_e;
  harm_aux->temp_guess = T;

  const double w = rho * (1.0 + eps) + press;
  *Z_ptr = w * Wsq;
  *vsq_ptr = vsq;
  if(!isfinite(*Z_ptr) || *Z_ptr <= 0.0 || *Z_ptr > 1e20) {
    return ghl_error_invalid_Z;
  }

  return ghl_success;
}

/**
 * @ingroup c2p_internal
 * @brief Evaluates the tabulated Noble residual and Newton step.
 */
static void tabulated_func_2D(
      const ghl_eos_parameters *restrict eos,
      harm_aux_vars_struct *restrict harm_aux,
      const double dummy,
      const double x[],
      double dx[],
      double *restrict f,
      double *restrict df) {
  (void)dummy;

  const double Z = x[0];
  const double vsq = x[1];

  // Keep the shared callback signature; report recoverable failures in harm_aux.
  dx[0] = dx[1] = *f = *df = NAN;
  if(!isfinite(Z) || Z <= 0.0 || !isfinite(vsq) || vsq < 0.0 || vsq >= 1.0) {
    harm_aux->error = ghl_error_c2p_singular;
    return;
  }
  const double Wsq = 1.0 / (1.0 - vsq);
  const double W = sqrt(Wsq);
  const double rho = harm_aux->D / W;
  const double Y_e = harm_aux->Y_e;
  const double DW = harm_aux->D * W;
  if(!isfinite(DW) || DW <= 0.0) {
    harm_aux->error = ghl_error_c2p_singular;
    return;
  }
  const double h = Z / DW;

  if(!isfinite(rho) || rho <= 0.0 || !isfinite(Y_e) || !isfinite(h) || h <= 0.0
     || !isfinite(harm_aux->temp_guess)) {
    harm_aux->error = ghl_error_c2p_singular;
    return;
  }

  double press = 0.0;
  double eps = 0.0;
  double dPdrho = 0.0;
  double dPdeps = 0.0;
  double T = harm_aux->temp_guess;
  const ghl_error_codes_t error = ghl_tabulated_compute_P_eps_dPdrho_dPdeps_T_from_h(
        eos, rho, Y_e, h, &press, &eps, &dPdrho, &dPdeps, &T);

  if(error != ghl_success) {
    harm_aux->retryable
          = ghl_tabulated_compute_P_eps_dPdrho_dPdeps_T_from_h
                  == NRPyEOS_P_eps_dPdrho_dPdeps_and_T_from_rho_Ye_h
            && (error == ghl_error_table_min_rho || error == ghl_error_table_max_rho
                || error == ghl_error_table_bisection);
    harm_aux->error = error;
    return;
  }
  if(!isfinite(press) || !isfinite(eps) || !isfinite(dPdrho) || !isfinite(dPdeps)
     || !isfinite(T)) {
    harm_aux->error = ghl_error_table_bisection;
    return;
  }
  harm_aux->temp_guess = T;
  const double dPdeps_over_rho = dPdeps / rho;

  if((harm_aux->Qdotn >= 0.0 && press == 0.0) || !isfinite(dPdeps_over_rho)
     || 1.0 + dPdeps_over_rho == 0.0) {
    harm_aux->error = ghl_error_c2p_singular;
    return;
  }
  const double dPdZ = (dPdeps_over_rho / (1.0 + dPdeps_over_rho)) / Wsq;

  const double dPdvsq_1 = -0.5 * harm_aux->D * W * dPdrho;
  const double dPdvsq_2 = -0.5 * (Z + press * Wsq) / rho;
  const double dPdvsq = (dPdvsq_1 + dPdeps * dPdvsq_2) / (1.0 + dPdeps_over_rho);

  const double t2 = -0.5 * harm_aux->Bsq + dPdvsq;
  const double t3 = harm_aux->Bsq + Z;
  const double t4 = t3 * t3;
  const double Z2 = Z * Z;
  if(!isfinite(t4) || t4 <= 0.0 || !isfinite(Z2) || Z2 < 1.0 / DBL_MAX) {
    harm_aux->error = ghl_error_c2p_singular;
    return;
  }
  const double t9 = 1.0 / Z2;
  const double t11
        = harm_aux->Qtsq - vsq * t4 + harm_aux->QdotBsq * (harm_aux->Bsq + 2.0 * Z) * t9;
  const double t16 = harm_aux->QdotBsq * t9;
  const double t18
        = -harm_aux->Qdotn - 0.5 * harm_aux->Bsq * (1.0 + vsq) + 0.5 * t16 - Z + press;
  const double t21 = 1.0 / t3;
  const double t23 = 1.0 / Z;
  const double t24 = t16 * t23;
  const double t25 = -1.0 + dPdZ - t24;
  const double t35 = t25 * t3
                     + (harm_aux->Bsq - 2.0 * dPdvsq)
                             * (harm_aux->QdotBsq + vsq * Z * Z * Z) * t9 * t23;
  if(!isfinite(t35) || fabs(t35) < 1.0 / DBL_MAX) {
    harm_aux->error = ghl_error_c2p_singular;
    return;
  }
  const double t36 = 1.0 / t35;
  const double t40 = (vsq + t24) * t3;

  dx[0] = -(t2 * t11 + t4 * t18) * t21 * t36;
  dx[1] = -(-t25 * t11 - 2.0 * t40 * t18) * t21 * t36;

  *df = -t11 * t11 - t18 * t18;
  *f = -0.5 * (*df);
}

/**
 * @ingroup c2p_internal
 * @brief Recovers bounded thermodynamics using the final, speed-limited velocity.
 */
static ghl_error_codes_t tabulated_finalize_Noble(
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric_adm,
      const ghl_ADM_aux_quantities *restrict metric_aux,
      const ghl_conservative_quantities *restrict cons_undens,
      const harm_aux_vars_struct *restrict harm_aux,
      const double Z,
      const double vsq,
      ghl_primitive_quantities *restrict prims,
      ghl_con2prim_diagnostics *restrict diagnostics) {
  (void)metric_aux;

  const double gtmp = sqrt(1.0 - vsq);
  double W = 1.0 / gtmp;


  const double g_o_ZBsq = W / (Z + harm_aux->Bsq);
  const double QdB_o_Z = harm_aux->QdotB / Z;

  double utU[3] = {
    g_o_ZBsq * (harm_aux->QtU[0] + QdB_o_Z * prims->BU[0]),
    g_o_ZBsq * (harm_aux->QtU[1] + QdB_o_Z * prims->BU[1]),
    g_o_ZBsq * (harm_aux->QtU[2] + QdB_o_Z * prims->BU[2]),
  };

  const ghl_error_codes_t velocity_error = ghl_limit_utilde_and_compute_v_checked(
        params, metric_adm, utU, prims, &diagnostics->speed_limited);
  if(velocity_error) {
    return ghl_error_invalid_utsq;
  }
  W = metric_adm->lapse * prims->u0;
  const double DW = harm_aux->D * W;
  if(!isfinite(DW) || DW <= 0.0) {
    return ghl_error_table_bisection;
  }

  prims->rho = harm_aux->D / W;
  prims->Y_e = cons_undens->Y_e / cons_undens->rho;

  const double rho = prims->rho, ye = prims->Y_e;
  double h = Z / DW;
  double press = 0.0;
  double eps = 0.0;
  double S = 0.0;
  double T = harm_aux->temp_guess;
  ghl_error_codes_t error = enforce_bounds_rho_Ye_h(eos, &prims->rho, &prims->Y_e, &h);
  if(error != ghl_success) {
    return error;
  }
  error = ghl_tabulated_compute_P_eps_S_T_from_h(
        eos, prims->rho, prims->Y_e, h, &press, &eps, &S, &T);

  bool limited = rho != prims->rho || ye != prims->Y_e;
  const bool builtin
        = ghl_tabulated_compute_P_eps_S_T_from_h == NRPyEOS_P_eps_S_and_T_from_rho_Ye_h;
  if(error == ghl_success
     && (!isfinite(press) || !isfinite(eps) || !isfinite(S) || !isfinite(T))) {
    return ghl_error_table_bisection;
  }
  if(error && (!builtin || error != ghl_error_table_bisection)) {
    return ghl_error_table_bisection;
  }
  const bool initial_root = !error;
  if(error || T < eos->T_min || T > eos->T_max) {
    bool projected = true;
    if(builtin) {
      T = harm_aux->temp_guess;
      error = NRPyEOS_bounded_enthalpy_temperature(
            eos, prims->rho, prims->Y_e, h, &T, &projected);
      if(error) {
        return ghl_error_table_bisection;
      }
    }
    else {
      T = ghl_clamp(T, eos->T_min, eos->T_max);
    }
    // A different root can give the same h but a different energy.
    const double previous_press = press;
    const bool switched = initial_root && !projected;
    limited |= projected;
    const ghl_error_codes_t T_error = ghl_tabulated_compute_P_eps_S_from_T(
          eos, prims->rho, prims->Y_e, T, &press, &eps, &S);
    if(switched && !T_error
       && fabs(press - previous_press)
                > (eos->root_finding_precision + 64 * DBL_EPSILON) * Z) {
      limited = true;
    }
    if(T_error != ghl_success || !isfinite(press) || !isfinite(eps) || !isfinite(S)) {
      return ghl_error_table_bisection;
    }
  }

  if(!ghl_Noble_pressure_is_valid(press)) {
    return ghl_error_neg_pressure;
  }
  if(builtin && !limited) {
    const double recovered = 1.0 + eps + press / prims->rho;
    if(!isfinite(recovered)
       || fabs(recovered - h) > (eos->root_finding_precision + 64.0 * DBL_EPSILON) * h) {
      return ghl_error_table_bisection;
    }
  }
  if(builtin && !limited && !diagnostics->speed_limited) {
    // Two roots can have the same enthalpy but different pressure. Check
    // both Noble equations at the returned state in dimensionless units.
    const double z = (prims->rho * (1.0 + eps) + press) * W * W;
    const double B2 = harm_aux->Bsq;
    const double scale = z + B2;
    if(!(z > 0.0) || !isfinite(scale) || scale <= 0.0) {
      return ghl_error_c2p_singular;
    }
    const double bs = harm_aux->QdotB / z;
    const double v2 = 1.0 - 1.0 / (W * W);
    const double momentum
          = (harm_aux->Qtsq / scale + bs * bs * (1.0 + z / scale)) / scale - v2;
    const double energy
          = -harm_aux->Qdotn - 0.5 * B2 * (1.0 + v2) + 0.5 * bs * bs - z + press;
    const double tolerance = params->con2prim_solver_tolerance
                             + eos->root_finding_precision + 256.0 * DBL_EPSILON * W * W;
    if(!isfinite(momentum) || !isfinite(energy) || !isfinite(tolerance)
       || fabs(momentum) > tolerance
       || fabs(energy) > tolerance * fmax(scale, fabs(harm_aux->Qdotn))) {
      return ghl_error_c2p_singular;
    }
  }
  diagnostics->thermodynamic_limited = limited;
  prims->press = press;
  prims->eps = eps;
  prims->entropy = S;
  prims->temperature = T;

  return ghl_success;
}

/**
 * @ingroup tab_c2p
 * @brief Recovers tabulated-EOS primitives with the two-dimensional Noble solver.
 *
 * @details Solves for \f$ Z = \rho h W^2 \f$ and the squared Valencia velocity.
 * After speed limiting, thermodynamics use the final Lorentz factor. Density,
 * composition, and enthalpy obey the EOS bounds; temperature also obeys the
 * runtime bounds. Invalid numerical states return errors for caller fallback.
 * Nonfinite velocity or temperature guesses are rejected before bounding:
 * the shared clamp would otherwise silently replace NaN with a finite bound.
 *
 * @param[in] params recovery settings
 * @param[in] eos initialized tabulated EOS
 * @param[in] metric_adm ADM metric data
 * @param[in] metric_aux auxiliary four-metric data
 * @param[in] cons_undens undensitized conservative variables
 * @param[in,out] prims primitive guess, magnetic field, and recovered state
 * @param[in,out] diagnostics recovery diagnostics
 * @return ghl_success on recovery, or a recoverable numerical/EOS error.
 */
ghl_error_codes_t ghl_tabulated_Noble2D(
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric_adm,
      const ghl_ADM_aux_quantities *restrict metric_aux,
      const ghl_conservative_quantities *restrict cons_undens,
      ghl_primitive_quantities *restrict prims,
      ghl_con2prim_diagnostics *restrict diagnostics) {

  diagnostics->speed_limited = false;

  double gnr_out[2];
  harm_aux_vars_struct harm_aux;

  ghl_error_codes_t error = tabulated_initialize_Noble(
        params, eos, metric_adm, metric_aux, cons_undens, prims, &harm_aux, &gnr_out[0],
        &gnr_out[1]);
  if(error) {
    return error;
  }

  const ghl_error_codes_t retval = ghl_general_newton_raphson(
        eos, &harm_aux, 2, 0.0, gnr_out, ghl_validate_2D, tabulated_func_2D);
  if(retval != ghl_success) {
    return retval;
  }

  // The final residual evaluation already checked finite Z > 0 and 0 <= vsq < 1.
  const double Z = gnr_out[0];
  const double vsq = gnr_out[1];
  if(Z > 1e20) {
    return ghl_error_invalid_Z;
  }

  error = tabulated_finalize_Noble(
        params, eos, metric_adm, metric_aux, cons_undens, &harm_aux, Z, vsq, prims,
        diagnostics);
  if(error) {
    return error;
  }
  if(!ghl_Noble_pressure_is_valid(prims->press)) {
    return ghl_error_neg_pressure;
  }

  diagnostics->n_iter = harm_aux.n_iter;
  diagnostics->which_routine = ghl_con2prim_id_Noble2D;

  return ghl_success;
}
