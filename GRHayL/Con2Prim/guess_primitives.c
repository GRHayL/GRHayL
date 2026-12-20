#include "recovery.h"

/**
 * @ingroup c2p_guess
 * @brief Computes an initial guess for the @ref Con2Prim solvers
 *
 * @details
 * This function sets a default initial guess for hybrid or simple EOSs. It can
 * be used whenever a better guess is not available. It sets
 *
 * \f[
 * \begin{aligned}
 * \rho &= D \\
 * u^0 &= 1 \\
 * v^i &= -\beta^i
 * \end{aligned}
 * \f]
 *
 * The input is already undensitized, so
 * \f$D=\rho_{\ast}/\sqrt{|\gamma|}\f$ and no
 * additional determinant division is needed. This choice sets transport/utilde
 * velocity \f$ v^i+\beta^i \f$ to zero; it is only an initial guess for the
 * Con2Prim solve. Pressure and specific internal energy \f$ \epsilon \f$ use
 * cold values. Magnetic field, entropy, electron fraction, and temperature
 * retain their incoming values.
 *
 * @param[in] params pointer to ghl_parameters struct
 *
 * @param[in] eos pointer to ghl_eos_parameters struct
 *
 * @param[in] metric_adm pointer to ghl_metric_quantities struct with ADM metric
 *
 * @param[in] cons_undens pointer to ghl_conservative_quantities struct with
 *                        **undensitized** conservative variables
 *
 * @param[in,out] prims pointer to partially updated ghl_primitive_quantities
 */
static void ghl_guess_primitives_hybrid_simple(
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric_adm,
      const ghl_conservative_quantities *restrict cons_undens,
      ghl_primitive_quantities *restrict prims) {

  // params is not used by this function
  (void)params;

  // Use a cold, stationary state at the undensitized conserved density.
  prims->rho   = cons_undens->rho;
  prims->u0    = 1.0;
  prims->vU[0] = -metric_adm->betaU[0];
  prims->vU[1] = -metric_adm->betaU[1];
  prims->vU[2] = -metric_adm->betaU[2];

  // Compute remaining primitives
  if(!isfinite(prims->rho) || prims->rho <= 0.0) {
    prims->rho = eos->rho_atm;
  }
  if(eos->eos_type == ghl_eos_simple) {
    prims->rho = ghl_clamp(prims->rho, eos->rho_min, eos->rho_max);
    prims->press = ghl_clamp(eos->press_atm, eos->press_min, eos->press_max);
    prims->eps = prims->press / ((eos->Gamma_th - 1.0) * prims->rho);
  }
  else {
    ghl_recovery_cold_curve(eos, prims->rho, &prims->press, &prims->eps);
  }
}

/**
 * @ingroup c2p_guess
 * @brief Computes an initial guess for the @ref Con2Prim solvers
 *
 * @details
 * This function sets a default initial guess for tabulated EOSs. It can be
 * used whenever a better guess is not available. It sets primitives following
 * the primitive-recovery strategy of the Palenzuela et al. routine, as outlined
 * in Siegel et al. (2018; https://arxiv.org/pdf/1712.07538).
 *
 * The normal algebraic path starts the table inversion from
 * \f$ T = T_\mathrm{max} \f$. Invalid conservative inputs or an unusable
 * algebraic candidate instead return the initialized EOS atmosphere, including
 * \f$ T = T_\mathrm{atm} \f$. Finite conservative composition at positive
 * density is retained within EOS bounds, including on this fallback path.
 * Incoming magnetic components are preserved.
 *
 * @param[in] params pointer to ghl_parameters struct
 *
 * @param[in] eos pointer to ghl_eos_parameters struct
 *
 * @param[in] metric_adm pointer to ghl_metric_quantities struct with ADM metric
 *
 * @param[in] cons_undens pointer to ghl_conservative_quantities struct with
 *                        **undensitized** conservative variables
 *
 * @param[in,out] prims pointer to ghl_primitive_quantities; incoming magnetic
 *                      components are preserved in the initial guess
 */
static void ghl_guess_primitives_tabulated(
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric_adm,
      const ghl_conservative_quantities *restrict cons_undens,
      ghl_primitive_quantities *restrict prims) {

  ghl_tabulated_primitive_guess_aux aux = { 0 };
  double x = NAN;
  ghl_conservative_quantities local = *cons_undens;
  ghl_con2prim_diagnostics ignored = { 0 };
  if(!ghl_prepare_1D_conservatives(
           eos, metric_adm, prims, true, &local, &aux, &ignored)) {

    // Compute the lower bound of the x variable, Eq. (35) of 1712.07538
    x = 1.0 + aux.q - aux.s;
  }

  // Complete the primitive guess using Eqs. (24), (42), (43), and (44) of
  // 1712.07538.
  ghl_tabulated_primitive_guess_from_x(params, eos, metric_adm,
                                       cons_undens, &aux, x, prims);
}

/**
 * @ingroup c2p_guess
 * @brief Computes an initial guess for the @ref Con2Prim solvers
 *
 * @param[in] params pointer to ghl_parameters struct
 *
 * @param[in] eos pointer to ghl_eos_parameters struct
 *
 * @param[in] metric_adm pointer to ghl_metric_quantities struct with ADM metric
 *
 * @param[in] cons_undens pointer to ghl_conservative_quantities struct with
 *                        **undensitized** conservative variables
 *
 * @param[in,out] prims pointer to ghl_primitive_quantities; incoming magnetic
 *                      components are preserved in the initial guess
 */
void ghl_guess_primitives(
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric_adm,
      const ghl_conservative_quantities *restrict cons_undens,
      ghl_primitive_quantities *restrict prims) {

  switch(eos->eos_type) {
    case ghl_eos_hybrid:
    case ghl_eos_simple:
      ghl_guess_primitives_hybrid_simple(params, eos, metric_adm, cons_undens, prims);
      break;
    case ghl_eos_tabulated:
      ghl_guess_primitives_tabulated(params, eos, metric_adm, cons_undens, prims);
      break;
  }
}
