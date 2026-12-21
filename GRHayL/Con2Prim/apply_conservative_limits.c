#include "recovery.h"
#include <float.h>

// Magnetic contribution beyond J B^2/2 in the Simple/Hybrid interior estimate
// of Faber et al. and Etienne et al. Use the incoming densitized momentum once.
static double magnetic_correction(
      const double J,
      const double D,
      const double B2,
      const double S2,
      const double BU[3],
      const double SD[3]) {

  if(B2 < 1e-150) {
    return 0.0;
  }
  const double BdotS = BU[0] * SD[0] + BU[1] * SD[1] + BU[2] * SD[2];
  const double BdotS2 = SQR(BdotS);
  const double B2S2 = B2 * S2;
  double gram = B2S2 - BdotS2;
  if(!isfinite(B2S2) || !isfinite(BdotS2) || !isfinite(gram)) {
    return NAN;
  }
  // Cauchy-Schwarz gives gram >= 0. Metric inversion can magnify
  // cancellation for aligned vectors beyond the positive roundoff cutoff.
  if(gram <= 32.0 * DBL_EPSILON * fmax(B2S2, BdotS2)) {
    gram = 0.0;
  }

  const double Wm = sqrt(SQR(BdotS / sqrt(B2)) + SQR(D)) / J;
  const double denom = SQR(Wm + B2);
  if(!isfinite(denom) || denom <= 0.0 || Wm <= 0.0) {
    return NAN;
  }
  const double Sm2 = (SQR(Wm) * S2 + BdotS2 * (B2 + 2.0 * Wm)) / denom;
  const double Wmin = sqrt(Sm2 + SQR(D)) / J;
  const double divisor = J * SQR(Wmin + B2);
  if(!isfinite(divisor) || divisor <= 0.0 || Wmin <= 0.0) {
    return NAN;
  }
  return gram * 0.5 / divisor;
}

static bool limit_fluid_momentum(
      const ghl_metric_quantities *metric,
      const double D,
      const double fluid,
      const double S2,
      double SD[3]) {

  const double target = fluid == 0.0 ? 0.0 : 0.999999 * fluid * (fluid + 2.0 * D);
  if(!isfinite(target) || fluid < 0.0 || (fluid > 0.0 && target == 0.0)) {
    return false;
  }
  if(S2 <= target) {
    return true;
  }
  if(fluid == 0.0) {
    SD[0] = SD[1] = SD[2] = 0.0;
    return true;
  }
  // A subnormal squared ratio can lose precision even for a normal scale.
  const double ratio = target / S2;
  const double factor = ratio >= DBL_MIN ? sqrt(ratio) : sqrt(target) / sqrt(S2);
  if(!(factor > 0.0 && factor <= 1.0)) {
    return false;
  }
  for(int i = 0; i < 3; ++i) {
    SD[i] *= factor;
  }
  const double limited = recovery_norm_squared(metric->gammaUU, SD);
  return limited >= 0.0 && 0.999999 * limited <= target;
}

/**
 * @ingroup Con2Prim
 * @brief Limit densitized energy and momentum before primitive recovery.
 *
 * For tabulated matter the minimum specific energy includes binding energy.
 * Apply the total-energy momentum bound at every field strength. Simple and
 * Hybrid retain the fluid estimate of \cite Faber_2007 and \cite Etienne_2012.
 *
 * @param[in] params Supplies the Simple/Hybrid interior threshold
 * @param[in] eos Initialized EOS parameters
 * @param[in] metric_adm ADM metric with positive volume element
 * @param[in] prims Supplies only the rescaled magnetic field BU
 * @param[in,out] cons Densitized conservatives with positive finite density
 * @param[in,out] diagnostics Accumulates actual energy and momentum changes
 * @return ghl_success after limiting, or an error with all inputs unchanged
 */
ghl_error_codes_t ghl_apply_conservative_limits_checked(
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric_adm,
      const ghl_primitive_quantities *restrict prims,
      ghl_conservative_quantities *restrict cons,
      ghl_con2prim_diagnostics *restrict diagnostics) {

  const double D = cons->rho;
  if(!isfinite(D) || D <= 0.0) {
    return ghl_error_neg_rho;
  }
  const bool tabulated = eos->eos_type == ghl_eos_tabulated;
  if(!tabulated && eos->eos_type != ghl_eos_simple && eos->eos_type != ghl_eos_hybrid) {
    return ghl_error_unknown_eos_type;
  }

  const double J = metric_adm->sqrt_detgamma;
  double tau = cons->tau;
  double SD[3] = { cons->SD[0], cons->SD[1], cons->SD[2] };
  double S2 = recovery_norm_squared(metric_adm->gammaUU, SD);
  const double B2 = recovery_norm_squared(metric_adm->gammaDD, prims->BU);
  if(!isfinite(J) || J <= 0.0 || !isfinite(tau) || !isfinite(D + tau) || !isfinite(S2)
     || !isfinite(B2)) {
    return ghl_error_c2p_singular;
  }

  const bool include_field = tabulated ? B2 > 0.0 : B2 >= 1e-150;
  const double magnetic = include_field ? 0.5 * J * B2 : 0.0;
  if(!isfinite(magnetic)) {
    return ghl_error_c2p_singular;
  }
  if(tabulated) {
    const double matter = D * eos->eps_min;
    const double floor_tau = matter + magnetic;
    if(!isfinite(floor_tau) || (matter == 0.0 && eos->eps_min != 0.0)) {
      return ghl_error_c2p_singular;
    }
    tau = fmax(tau, floor_tau);
    const double E = D + tau;
    if(!isfinite(E) || E <= 0.0
       || !limit_total_momentum(metric_adm, E, 0.999999, SD, &S2)) {
      return ghl_error_c2p_singular;
    }
  }
  else {
    if(!isfinite(eos->tau_atm) || eos->tau_atm < 0.0 || !isfinite(eos->press_atm)
       || eos->press_atm < 0.0) {
      return ghl_error_c2p_singular;
    }
    tau = fmax(tau, eos->tau_atm);
    if(tau < magnetic) {
      tau = eos->tau_atm + magnetic;
    }
    const bool weak = B2 == 0.0 || B2 < eos->press_atm * 1e-32;
    if(!weak && !isfinite(params->psi6threshold)) {
      return ghl_error_c2p_singular;
    }
    if(weak || J > params->psi6threshold) {
      double fluid = tau;
      if(!weak) {
        const double extra = magnetic_correction(J, D, B2, S2, prims->BU, SD);
        fluid = tau - magnetic - extra;
        if(!isfinite(fluid)) {
          return ghl_error_c2p_singular;
        }
        if(fluid < 1.001 * eos->tau_atm) {
          fluid = 1.001 * eos->tau_atm;
          tau = fluid + magnetic + extra;
        }
      }
      if(!limit_fluid_momentum(metric_adm, D, fluid, S2, SD)) {
        return ghl_error_c2p_singular;
      }
    }
    if(!isfinite(D + tau) || D + tau <= 0.0) {
      return ghl_error_c2p_singular;
    }
  }

  diagnostics->tau_fix |= tau != cons->tau;
  cons->tau = tau;
  for(int i = 0; i < 3; ++i) {
    diagnostics->Stilde_fix |= SD[i] != cons->SD[i];
    cons->SD[i] = SD[i];
  }
  return ghl_success;
}

/**
 * @ingroup Con2Prim
 * @brief Apply ghl_apply_conservative_limits_checked() and warn on failure.
 */
void ghl_apply_conservative_limits(
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric_adm,
      const ghl_primitive_quantities *restrict prims,
      ghl_conservative_quantities *restrict cons,
      ghl_con2prim_diagnostics *restrict diagnostics) {

  const ghl_error_codes_t error = ghl_apply_conservative_limits_checked(
        params, eos, metric_adm, prims, cons, diagnostics);
  if(error) {
    ghl_warn(
          "Conservative limiting failed with error %d. Energy and momentum unchanged.\n",
          (int)error);
  }
}
