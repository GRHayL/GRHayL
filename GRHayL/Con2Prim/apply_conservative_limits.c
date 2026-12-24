#include <float.h>

#include "ghl_con2prim.h"

/**
 * @ingroup Con2Prim
 * @brief Enforces constraining inequalities on \f$ \tilde{\tau} \f$ and \f$ \tilde{S}
 * \f$.
 *
 * @details
 * This function applies limits to \f$ \tilde{\tau} \f$ and \f$ \tilde{S_i} \f$
 * based on the work by \cite Faber_2007 and \cite Etienne_2012.
 * ghl_con2prim_diagnostics::tau_fix and ghl_con2prim_diagnostics::Stilde_fix
 * record whether any limits were applied.
 *
 * The only primitive that needs to be provided is ghl_primitive_quantities::BU.
 * This is used before the Con2Prim solver, so \f$ B^i \f$ is the only available
 * primitive.
 *
 * @param[in] params pointer to ghl_parameters struct
 *
 * @param[in] eos pointer to ghl_eos_parameters struct
 *
 * @param[in] metric_adm pointer to ghl_metric_quantities struct with ADM metric
 *
 * @param[in] prims pointer to ghl_primitive_quantities struct
 *
 * @param[in,out] cons pointer to ghl_conservative_quantities struct; returned
 *                      struct contains limit-enforced \f$ \tilde{tau} \f$ and
 *                      \f$ \tilde{S}_i \f$
 *
 * @param[in,out] diagnostics pointer to initialized ghl_con2prim_diagnostics
 *                            struct; accumulates whether any limits were applied
 */
void ghl_apply_conservative_limits(
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric_adm,
      const ghl_primitive_quantities *restrict prims,
      ghl_conservative_quantities *restrict cons,
      ghl_con2prim_diagnostics *restrict diagnostics) {

  /**
   * # Function Step-by-Step
   * ## Computing Intermediate Quantities
   *
   * We first compute \f$ \tilde{S}^2 \f$ and \f$B^2\f$ using
   * @ref ghl_compute_vec2_from_vec3D(). Then, we compute \f$ B\cdot S \f$,
   * \f$ \hat{B}\cdot S \f$ and some other intermediate quantities:
   */
  const double sdots = ghl_compute_vec2_from_vec3D(metric_adm->gammaUU, cons->SD);

  const double B2 = ghl_compute_vec2_from_vec3D(metric_adm->gammaDD, prims->BU);

  // Leave invalid input unchanged. Primitive recovery returns an error for it.
  if(!isfinite(cons->rho + cons->tau) || !isfinite(sdots) || !isfinite(B2)
     || cons->rho <= 0.0) {
    return;
  }

  /**
   * ## Tabulated EOS
   *
   * Binding energy allows \f$ \tilde{\tau} < 0 \f$. For \f$ P \ge 0 \f$ and
   * \f$ h > 0 \f$ the energy obeys \f$ \tilde{\tau} \ge \tilde{D}
   * \epsilon_\mathrm{min} + \frac{\sqrt{\gamma} B^2}{2} \f$. The dominant energy
   * condition gives \f$ |\tilde{S}| \le \tilde{D} + \tilde{\tau} \f$. Apply these
   * two bounds at every field strength and volume. The remaining steps apply to the
   * Simple and Hybrid EOSs.
   */
  if(eos->eos_type == ghl_eos_tabulated) {
    const double tau_min
          = cons->rho * eos->eps_min + 0.5 * metric_adm->sqrt_detgamma * B2;
    if(cons->tau < tau_min) {
      cons->tau = tau_min;
      diagnostics->tau_fix = true;
    }
    const double S2_max = SQR(cons->rho + cons->tau);
    if(sdots > S2_max) {
      const double factor = sqrt(0.999999 * S2_max / sdots);
      cons->SD[0] *= factor;
      cons->SD[1] *= factor;
      cons->SD[2] *= factor;
      diagnostics->Stilde_fix = true;
    }
    return;
  }

  /**
   * To prevent possible [floating-point underflow](https://en.wikipedia.org/wiki/Arithmetic_underflow)
   * or division by zero errors, we check if \f$ B^2 < 10^{-150} \f$. For the
   * case of very small \f$ B \f$, we compute the previous values using
   * expressions with \f$ B=0 \f$.
   */
  double BdotS, hatBdotS, half_psi6_B2, tau_fluid_term3;
  if(B2 < 1e-150) {
    BdotS = hatBdotS = half_psi6_B2 = tau_fluid_term3 = 0.0;
  }
  else {
    const double Bmag = sqrt(B2);
    /**
     * \f[
     * \Omega \equiv \mathrm{\texttt{BdotS}} = B^i \tilde{S}_i
     * \f]
     */
    BdotS = prims->BU[0] * cons->SD[0] + prims->BU[1] * cons->SD[1]
            + prims->BU[2] * cons->SD[2];
    /**
     * \f[
     * \hat{\Omega} \equiv \mathrm{\texttt{hatBdotS}} = \frac{\Omega}{|B|}
     * \f]
     */
    hatBdotS = BdotS / Bmag;
    /**
     * \f[
     * W_m \equiv \mathrm{\texttt{Wm}} = \frac{\sqrt{\hat{\Omega}^2 + \tilde{D}^2}}{\sqrt{\gamma}}
     * \f]
     */
    const double Wm = sqrt(SQR(hatBdotS) + SQR(cons->rho)) / metric_adm->sqrt_detgamma;
    /**
     * \f[
     * S_m^2 \equiv \mathrm{\texttt{Sm2}}
     *   = \frac{W_m^2 \tilde{S}^2 + \Omega^2 (B^2 + 2 W_m)}
     *          {\left(W_m + B^2\right)^2}
     * \f]
     */
    const double Sm2 = (SQR(Wm) * sdots + SQR(BdotS) * (B2 + 2.0 * Wm)) / SQR(Wm + B2);
    /**
     * \f[
     * W_\mathrm{min} \equiv \mathrm{\texttt{Wmin}}
     *   = \frac{\sqrt{S_m^2 + \tilde{D}^2}}{\sqrt{\gamma}}
     * \f]
     */
    const double Wmin = sqrt(Sm2 + SQR(cons->rho)) / metric_adm->sqrt_detgamma;
    half_psi6_B2 = 0.5 * metric_adm->sqrt_detgamma * B2;
    /**
     * \f[
     * \tilde{\tau}_3 \equiv \mathrm{\texttt{tau_fluid_term3}}
     *   = \frac{B^2 \tilde{S}^2
     *   - \Omega^2}{2 \sqrt{\gamma}\left( W_\mathrm{min} + B^2\right)^2}
     * \f]
     */
    /* Cauchy-Schwarz makes this Gram determinant nonnegative. For parallel
     * B and S, contraction roundoff can leave either sign depending on FMA
     * generation. Treat only a roundoff-sized residual as exact zero. */
    const double B2sdots = B2 * sdots;
    const double BdotS2 = SQR(BdotS);
    double gram_det = B2sdots - BdotS2;
    const double gram_roundoff = 32.0 * DBL_EPSILON * fmax(B2sdots, BdotS2);
    if(isfinite(gram_det) && isfinite(gram_roundoff)
       && fabs(gram_det) <= gram_roundoff) {
      gram_det = 0.0;
    }
    tau_fluid_term3 = gram_det * 0.5 / (metric_adm->sqrt_detgamma * SQR(Wmin + B2));
  }

  /**
   * ## Modifying Energy variable
   *
   * To start, we enforce that \f$ \tilde{\tau} > \tilde{\tau}_\mathrm{atm} \f$.
   * Afterwards, if \f$ \tilde{\tau} < \frac{\sqrt{\gamma} B^2}{2} \f$ then
   *
   * \f[
   * \tilde{\tau} = \tilde{\tau}_\mathrm{atm} + \frac{\sqrt{\gamma} B^2}{2}
   * \f]
   */
  const double tau_before_floor = cons->tau;
  cons->tau = fmax(cons->tau, eos->tau_atm);
  diagnostics->tau_fix |= (cons->tau != tau_before_floor);

  // tau fix, applicable when B==0 and B!=0:
  if(cons->tau < half_psi6_B2) {
    cons->tau = eos->tau_atm + half_psi6_B2;
    diagnostics->tau_fix = true;
  }

  /**
   * ## Modifying Momentum variable
   *
   * The logic for modifying \f$ \tilde{S}_i \f$ changes depending on the size of
   * the magnetic field:
   *
   * If \f$ B^2 = 0 \f$ or \f$ B^2 < \frac{P_\mathrm{atm}}{10^{32}} \f$, and
   * \f$ \tilde{S}^2 > 0.999999\,\tilde{\tau}(\tilde{\tau} + 2\tilde{D}) \f$
   * then
   *
   * \f[
   * \tilde{S}_i = \tilde{S}_i\sqrt{\frac{0.999999\,\tilde{\tau}(\tilde{\tau}
   *                                                   + 2\tilde{D})}{\tilde{S}^2}}
   * \f]
   */
  if(B2 == 0.0 || B2 < eos->press_atm * 1e-32) {
    const double rhot = 0.999999 * cons->tau * (cons->tau + 2.0 * cons->rho);

    if(sdots > rhot) {
      const double rfactm1 = sqrt(rhot / sdots);
      cons->SD[0] *= rfactm1;
      cons->SD[1] *= rfactm1;
      cons->SD[2] *= rfactm1;
      diagnostics->Stilde_fix = true;
    }
    /**
     * Otherwise, If \f$ \sqrt{\gamma} > \psi^6_\mathrm{threshold} \f$ then
     *
     * \f[
     * \tilde{\tau}_\mathrm{fluid,min}
     *   = \tilde{\tau} - \frac{\sqrt{\gamma}B^2}{2} - \tilde{\tau}_3
     * \f]
     *
     * If \f$ \tilde{\tau}_\mathrm{fluid,min} < 1.001 \tilde{\tau}_\mathrm{atm} \f$ then
     *
     * \f[
     * \tilde{\tau}_\mathrm{fluid,min} = 1.001 \tilde{\tau}_\mathrm{atm}
     * \f]
     *
     * \f[
     * \tilde{\tau} = \tilde{\tau}_\mathrm{fluid,min} + \frac{\sqrt{\gamma}B^2}{2} + \tilde{\tau}_3
     * \f]
     *
     * Finally, if \f$ \tilde{S}^2 > 0.999999\,\tilde{\tau}_\mathrm{fluid,min}
     *                               (\tilde{\tau}_\mathrm{fluid,min} + 2\tilde{D}) \f$
     * then
     *
     * \f[
     * \tilde{S}_i = \tilde{S}_i\sqrt{\frac{0.999999\,\tilde{\tau}_\mathrm{fluid,min}
     *               (\tilde{\tau}_\mathrm{fluid,min} + 2\tilde{D})}{\tilde{S}^2}}
     * \f]
     */
  }
  else if(metric_adm->sqrt_detgamma > params->psi6threshold) {
    double tau_fluid_min = cons->tau - half_psi6_B2 - tau_fluid_term3;
    if(tau_fluid_min < eos->tau_atm * 1.001) {
      tau_fluid_min = eos->tau_atm * 1.001;
      const double tau_before_fix = cons->tau;
      cons->tau = tau_fluid_min + half_psi6_B2 + tau_fluid_term3;
      diagnostics->tau_fix |= (cons->tau != tau_before_fix);
    }

    const double rhot = 0.999999 * tau_fluid_min * (tau_fluid_min + 2.0 * cons->rho);

    if(sdots > rhot) {
      const double rfactm1 = sqrt(rhot / sdots);
      cons->SD[0] *= rfactm1;
      cons->SD[1] *= rfactm1;
      cons->SD[2] *= rfactm1;
      diagnostics->Stilde_fix = true;
    }
  }
}
