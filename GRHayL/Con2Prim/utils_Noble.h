#ifndef GHL_CON2PRIM_UTILS_NOBLE_H
#define GHL_CON2PRIM_UTILS_NOBLE_H

#include "recovery.h"

// HARM uses lots of globals. These auxiliary variables
// allow us to pass useful quantities to the con2prim
// functions without having a large number of function
// arguments.
/**
 * @ingroup c2p_internal
 * @brief Stores HARM auxiliary variables for the Noble-style Con2Prim solvers.
 *
 * @details
 * This struct bundles frequently reused contractions, solver settings, and
 * iteration state so the internal residual and validation routines can share
 * a compact argument list. This is a private solver type, not an installed API.
 * Each Newton invocation has its own iteration budget; n_iter accumulates
 * attempted iterations across outer solves, nested solves, and retries.
 */
typedef struct harm_auxiliary_vars {
  double QtU[3]; // Spatial projection gamma^{ij} S_j
  double Bsq, QdotBsq, QdotB;
  double Qtsq, Qdotn;
  double D, W_times_S, Y_e, temp_guess;
  int n_iter;
  int max_iterations;
  double solver_tolerance;
  bool retryable;          /**< The trial left the built-in EOS domain. */
  ghl_error_codes_t error; /**< Residual callback failure for the active solve. */
} harm_aux_vars_struct;

#define GHL_NOBLE_VSQ_MAX (1.0 - 1e-15)

static inline ghl_error_codes_t ghl_Noble_velocity(
      const ghl_parameters *params, const ghl_metric_quantities *metric,
      const harm_aux_vars_struct *aux, double Z, double W,
      ghl_primitive_quantities *prims, bool *limited) {
  const double scale = W / (Z + aux->Bsq);
  const double parallel = aux->QdotB / Z;
  double utU[3];
  for(int i = 0; i < 3; ++i) {
    utU[i] = scale * (aux->QtU[i] + parallel * prims->BU[i]);
  }
  return ghl_limit_utilde_and_compute_v_checked(params, metric, utU, prims, limited);
}

/** Return whether a finalized Noble pressure can be reported as successful. */
static inline bool ghl_Noble_pressure_is_valid(const double press) {
  if(!isfinite(press)) {
    return false;
  }
  return press > 0.0;
}

/**
 * @ingroup c2p_internal
 * @brief Computes pressure and pressure derivatives for the Noble residuals.
 *
 * @details
 * Given the auxiliary variables \f$ Z \f$, \f$ v^2 \f$, and \f$ D \f$, this
 * function evaluates the hybrid-EOS pressure together with the derivatives
 * needed by the Noble-style Newton solves.
 */
static inline void ghl_compute_func_auxiliaries(
      const ghl_eos_parameters *restrict eos,
      const double Z,
      const double vsq,
      const double D,
      double *restrict pressure,
      double *restrict dPdvsq,
      double *restrict dPdZ) {

  // Compute W^{-2} = 1 - v^{2} and W^{-1}
  const double inv_Wsq = 1.0 - vsq;
  const double inv_W = sqrt(inv_Wsq);
  const double W = 1.0 / inv_W;

  // Compute rho_b = D / W
  const double rho_b = D * inv_W;

  if(eos->eos_type == ghl_eos_simple) {
    const double factor = (eos->Gamma_th - 1.0) / eos->Gamma_th;
    *pressure = factor * (Z * inv_Wsq - rho_b);
    *dPdvsq = factor * (0.5 * D * W - Z);
    *dPdZ = factor * inv_Wsq;
    return;
  }
  // Compute P_cold and eps_cold
  double P_cold, eps_cold;
  ghl_recovery_cold_curve(eos, rho_b, &P_cold, &eps_cold);

  // Set up some intermediate quantities
  const double Gth_m1 = eos->Gamma_th - 1.0;
  const double eps_p1 = eps_cold + 1.0;
  const double Gth_m1_Z_invWsq = Gth_m1 * Z * inv_Wsq;
  const double Gth_m1_rho_eps = Gth_m1 * rho_b * eps_p1;

  // Compute P = P_{cold} + P_{th}
  *pressure = (P_cold + Gth_m1_Z_invWsq - Gth_m1_rho_eps) / eos->Gamma_th;

  // At fixed D, drho/dvsq = -rho*W^2/2. Scale the cold derivatives by W^2.
  // At a piece boundary take the derivative of the selected piece.
  const double Gamma_ppoly
        = eos->Gamma_ppoly[ghl_hybrid_find_polytropic_index(eos, rho_b)];
  const double dPcold_dvsq_Wsq = -0.5 * Gamma_ppoly * P_cold;
  const double depscold_dvsq_Wsq = -0.5 * P_cold / rho_b;

  /* Now we implement the derivative of p_hybrid with respect to v^{2}, given by
   *  --------------------------------------------------------------------------
   * | dp/dvsq = Gamma_th^{-1}( dP_cold/dvsq                                   |
   * |                          + (Gamma_{th}-1)*(-Z                           |
   * |                                            + D W (1 + eps_cold)/2       |
   * |                                            - (D/W) * deps_cold/dvsq) )  |
   * |         = W^2/Gamma_th * (dP_cold/dvsq/W^2                              |
   * |                         + (Gamma_{th}-1)*(-Z/W^2                        |
   * |                                           + rho (1 + eps_cold)/2        |
   * |                                           - rho * deps_cold/dvsq/W^2) ) |
   *  --------------------------------------------------------------------------
   */
  *dPdvsq = W * W
            * (dPcold_dvsq_Wsq - Gth_m1_Z_invWsq + Gth_m1_rho_eps / 2.0
               - Gth_m1 * rho_b * depscold_dvsq_Wsq)
            / eos->Gamma_th;

  *dPdZ = Gth_m1 * inv_Wsq / eos->Gamma_th;
}

/*
   pressure as a function of rho0 and w = rho0 + u + p
   this is used by primtoU and Utoprim_1D
*/
/**
 * @ingroup c2p_internal
 * @brief Computes \f$ P \f$ from \f$ \rho \f$ and \f$ w = h \rho \f$
 *
 * @details
 * This function takes the density and the quantity \f$ w \f$ (density times
 * the enthalpy) and computes the pressure for the hybrid equation of state.
 * We first compute the cold pieces using @ref ghl_hybrid_compute_P_cold_and_eps_cold
 * and then calculate the full pressure:
 *
 * \f[
 * P = \frac{1}{\Gamma_\mathrm{th}}\left[P_\mathrm{cold}
 *                                       + \left( \Gamma_\mathrm{th} - 1 \right)
 *                                         \left( w - \rho \left(1 +
 * \epsilon_\mathrm{cold}\right) \right) \right]
 * \f]
 *
 * @param[in] eos pointer to ghl_eos_parameters struct
 *
 * @param[in] rho0 the density \f$ \rho \f$
 *
 * @param[in] w enthalpy times the density \f$ h \rho \f$
 *
 * @returns pressure
 */
static inline double ghl_pressure_rho0_w(
      const ghl_eos_parameters *restrict eos,
      const double rho0,
      const double w) {

  if(eos->eos_type == ghl_eos_simple) {
    return (eos->Gamma_th - 1.0) * (w - rho0) / eos->Gamma_th;
  }
  double P_cold, eps_cold;
  ghl_recovery_cold_curve(eos, rho0, &P_cold, &eps_cold);

  return (
        (P_cold + (eos->Gamma_th - 1.0) * (w - rho0 * (1.0 + eps_cold)))
        / eos->Gamma_th);
}

/****************************************************************************
   vsq_calc():

      -- evaluate v^2 (spatial, normalized velocity) from
            Z = \gamma^2 w

****************************************************************************/
/**
 * @ingroup c2p_internal
 * @brief Computes \f$ v^2 \f$ from the Noble auxiliary variables and \f$ Z \f$.
 *
 * @details
 * This helper evaluates the closed-form expression for the squared transport
 * velocity used by the Noble-style Con2Prim residual equations.
 */
static inline double
ghl_vsq_calc(const harm_aux_vars_struct *restrict harm_aux, const double Z) {
  const double Zsq = Z * Z;
  const double Xsq = (harm_aux->Bsq + Z) * (harm_aux->Bsq + Z);

  return (
        (Zsq * harm_aux->Qtsq + harm_aux->QdotBsq * (harm_aux->Bsq + 2. * Z))
        / (Zsq * Xsq));
}

ghl_error_codes_t ghl_general_newton_raphson(
      const ghl_eos_parameters *restrict eos,
      harm_aux_vars_struct *restrict harm_aux,
      const int ndim,
      const double indep_var_in,
      double x[],
      void (*validate_x)(
            const harm_aux_vars_struct *restrict harm_aux,
            const double[],
            const double[],
            double[]),
      void (*funcd)(
            const ghl_eos_parameters *restrict,
            harm_aux_vars_struct *restrict,
            const double,
            const double[],
            double[],
            double *restrict,
            double *restrict));

void ghl_func_Z(
      const ghl_eos_parameters *restrict eos,
      harm_aux_vars_struct *restrict harm_aux,
      const double rho_in,
      const double x[],
      double dx[],
      double *restrict f,
      double *restrict df);

void ghl_func_rho(
      const ghl_eos_parameters *restrict eos,
      harm_aux_vars_struct *restrict harm_aux,
      const double Z_in,
      const double x[],
      double dx[],
      double *restrict f,
      double *restrict df);

void ghl_func_rho2(
      const ghl_eos_parameters *restrict eos,
      harm_aux_vars_struct *restrict harm_aux,
      const double Z_in,
      const double x[],
      double dx[],
      double *restrict f,
      double *restrict df);

void ghl_func_1D(
      const ghl_eos_parameters *restrict eos,
      harm_aux_vars_struct *restrict harm_aux,
      const double dummy,
      const double x[],
      double dx[],
      double *restrict f,
      double *restrict df);

void ghl_func_2D(
      const ghl_eos_parameters *restrict eos,
      harm_aux_vars_struct *restrict harm_aux,
      const double dummy,
      const double x[],
      double dx[],
      double *restrict f,
      double *restrict df);

ghl_error_codes_t ghl_initialize_Noble(
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric_adm,
      const ghl_ADM_aux_quantities *restrict metric_aux,
      const ghl_conservative_quantities *restrict cons_undens,
      const ghl_primitive_quantities *restrict prims,
      harm_aux_vars_struct *restrict harm_aux,
      double *restrict Z_ptr);

ghl_error_codes_t ghl_initialize_Noble_entropy(
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric_adm,
      const ghl_ADM_aux_quantities *restrict metric_aux,
      const ghl_conservative_quantities *restrict cons_undens,
      const ghl_primitive_quantities *restrict prims,
      const double max_lorentz_factor,
      harm_aux_vars_struct *restrict harm_aux,
      double *restrict rho_ptr,
      double *restrict Z_ptr);

ghl_error_codes_t ghl_finalize_Noble(
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric_adm,
      const ghl_ADM_aux_quantities *restrict metric_aux,
      const ghl_conservative_quantities *restrict cons_undens,
      const harm_aux_vars_struct *restrict harm_aux,
      const double Z,
      const double vsq,
      ghl_primitive_quantities *restrict prims,
      bool *restrict limited);

ghl_error_codes_t ghl_finalize_Noble_entropy(
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric_adm,
      const ghl_ADM_aux_quantities *restrict metric_aux,
      const ghl_conservative_quantities *restrict cons_undens,
      const harm_aux_vars_struct *restrict harm_aux,
      const double Z,
      const double W,
      ghl_primitive_quantities *restrict prims,
      bool *restrict limited);

void ghl_validate_1D(
      const harm_aux_vars_struct *restrict harm_aux,
      const double dx[1],
      const double x_old[1],
      double x[1]);

void ghl_validate_1D_entropy(
      const harm_aux_vars_struct *restrict harm_aux,
      const double dx[1],
      const double x_old[1],
      double x[1]);

void ghl_validate_2D(
      const harm_aux_vars_struct *restrict harm_aux,
      const double dx[2],
      const double x_old[2],
      double x[2]);

#endif
