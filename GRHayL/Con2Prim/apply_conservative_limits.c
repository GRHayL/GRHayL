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
ghl_error_codes_t ghl_apply_conservative_limits_checked(
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric_adm,
      const ghl_primitive_quantities *restrict prims,
      ghl_conservative_quantities *restrict cons,
      ghl_con2prim_diagnostics *restrict diagnostics) {

  const double J = metric_adm->sqrt_detgamma;
  const double D = cons->rho;
  const double S2 = ghl_compute_vec2_from_vec3D(metric_adm->gammaUU, cons->SD);
  const double B2 = ghl_compute_vec2_from_vec3D(metric_adm->gammaDD, prims->BU);
  const double BS = prims->BU[0] * cons->SD[0] + prims->BU[1] * cons->SD[1]
                    + prims->BU[2] * cons->SD[2];
  if(!isfinite(D) || D <= 0.0) {
    return ghl_error_neg_rho;
  }
  if(!isfinite(J) || J <= 0.0 || !isfinite(cons->tau) || !isfinite(BS) || !isfinite(B2)
     || B2 < 0.0 || !isfinite(S2) || S2 < 0.0) {
    return ghl_error_c2p_singular;
  }

  // Cauchy-Schwarz must hold in the same spatial metric used for the
  // contractions, including outside the fluid-only stabilization branch.
  // A subnormal norm loses relative precision. Rescale before testing the angle.
  double norm_B = sqrt(B2), norm_S = sqrt(S2);
  if(B2 < DBL_MIN && BS != 0.0) {
    double b[3];
    for(int i = 0; i < 3; i++) {
      b[i] = scalbn(prims->BU[i], 512);
    }
    norm_B = scalbn(sqrt(ghl_compute_vec2_from_vec3D(metric_adm->gammaDD, b)), -512);
  }
  if(S2 < DBL_MIN && BS != 0.0) {
    double s[3];
    for(int i = 0; i < 3; i++) {
      s[i] = scalbn(cons->SD[i], 512);
    }
    norm_S = scalbn(sqrt(ghl_compute_vec2_from_vec3D(metric_adm->gammaUU, s)), -512);
  }
  if(BS != 0.0
     && (!(norm_B > 0.0) || !(norm_S > 0.0)
         || fabs(BS) / norm_B > (1.0 + 16.0 * DBL_EPSILON) * norm_S)) {
    return ghl_error_c2p_singular;
  }
  double tau = cons->tau;
  double scale = 1.0;
  if(eos->eos_type == ghl_eos_tabulated) {
    // The total momentum includes field momentum, even inside the horizon.
    const double floor = D * eos->eps_min + 0.5 * J * B2;
    if(!isfinite(floor)) {
      return ghl_error_c2p_singular;
    }
    tau = fmax(tau, floor);
    const double energy = tau + D;
    if(!isfinite(energy) || energy <= 0.0) {
      return ghl_error_c2p_singular;
    }
    if(sqrt(S2) > energy) {
      scale = sqrt(0.999999) * (energy / sqrt(S2));
    }
  }
  else if(eos->eos_type == ghl_eos_hybrid || eos->eos_type == ghl_eos_simple) {
    if(!isfinite(eos->tau_atm) || eos->tau_atm < 0.0 || !isfinite(eos->press_atm)) {
      return ghl_error_c2p_singular;
    }
    const double magnetic = B2 < 1e-150 ? 0.0 : 0.5 * J * B2;
    tau = fmax(tau, eos->tau_atm);
    if(tau < magnetic) {
      tau = eos->tau_atm + magnetic;
    }

    const bool weak = B2 == 0.0 || B2 < eos->press_atm * 1e-32;
    if(weak || J > params->psi6threshold) {
      double fluid = tau;
      if(!weak) {
        double correction = 0.0;
        if(B2 >= 1e-150) {
          const double BS2 = BS * BS;
          const double product = B2 * S2;
          if(!isfinite(BS2) || !isfinite(product)) {
            return ghl_error_c2p_singular;
          }
          double gram = product - BS2;
          if(fabs(gram) <= 32.0 * DBL_EPSILON * fmax(product, BS2)) {
            gram = 0.0;
          }
          if(gram < 0.0) {
            return ghl_error_c2p_singular;
          }
          const double Wm = hypot(BS / sqrt(B2), D) / J;
          const double denom = SQR(Wm + B2);
          if(!isfinite(denom) || denom <= 0.0) {
            return ghl_error_c2p_singular;
          }
          const double Sm2 = (SQR(Wm) * S2 + BS2 * (B2 + 2.0 * Wm)) / denom;
          if(!isfinite(Sm2) || Sm2 < 0.0) {
            return ghl_error_c2p_singular;
          }
          const double Wmin = hypot(sqrt(Sm2), D) / J;
          const double denom_min = J * SQR(Wmin + B2);
          if(!isfinite(denom_min) || denom_min <= 0.0) {
            return ghl_error_c2p_singular;
          }
          correction = 0.5 * gram / denom_min;
          if(!isfinite(correction)) {
            return ghl_error_c2p_singular;
          }
        }
        fluid = tau - magnetic - correction;
        if(fluid < 1.001 * eos->tau_atm) {
          fluid = 1.001 * eos->tau_atm;
          tau = fluid + magnetic + correction;
        }
      }
      const double ceiling = 0.999999 * fluid * (fluid + 2.0 * D);
      if(!isfinite(ceiling) || ceiling < 0.0) {
        return ghl_error_c2p_singular;
      }
      if(S2 > ceiling) {
        scale = sqrt(ceiling / S2);
      }
    }
  }
  else {
    return ghl_error_unknown_eos_type;
  }

  if(!isfinite(tau) || !isfinite(scale)) {
    return ghl_error_c2p_singular;
  }
  diagnostics->tau_fix |= cons->tau != tau;
  cons->tau = tau;
  if(scale != 1.0) {
    for(int i = 0; i < 3; ++i) {
      cons->SD[i] *= scale;
    }
    diagnostics->Stilde_fix = true;
  }
  return ghl_success;
}

void ghl_apply_conservative_limits(
      const ghl_parameters *restrict params,
      const ghl_eos_parameters *restrict eos,
      const ghl_metric_quantities *restrict metric_adm,
      const ghl_primitive_quantities *restrict prims,
      ghl_conservative_quantities *restrict cons,
      ghl_con2prim_diagnostics *restrict diagnostics) {

  ghl_abort_if_error(ghl_apply_conservative_limits_checked(
        params, eos, metric_adm, prims, cons, diagnostics));
}
