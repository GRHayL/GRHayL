#include "ghl_m1.h"
#include "ghl_m1_rusanov_private.h"
#include "ghl_m1_utils.h"

#include <float.h>

static bool ghl_m1_face_velocity_is_valid(
      const ghl_metric_quantities *restrict metric_face,
      const double W_face,
      const double V_face[3]) {
  if(!isfinite(W_face) || W_face < 1.0) {
    return false;
  }
  double W_expected;
  if(ghl_m1_lorentz_factor(metric_face, NULL, V_face, &W_expected) != ghl_success) {
    return false;
  }
  const double scale = fmax(1.0, fmax(fabs(W_face), fabs(W_expected)));
  if(fabs(W_face - W_expected) <= 1e-8 * scale) {
    return true;
  }
  // The primitive conversion evaluates 1/W^2 before rounding V. Near
  // the light cone compare that gap within the roundoff of V^i V_i.
  return fabs(SQR(1.0 / W_face) - SQR(1.0 / W_expected)) <= 2.0 * DBL_EPSILON;
}

static ghl_error_codes_t compute_diffusion_flux(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric_face,
      const ghl_m1_direction_t direction,
      const double hll_flux_tildeE,
      const double E_star,
      const double Jthick_L,
      const bool Jthick_L_is_valid,
      const double Jthick_R,
      const bool Jthick_R_is_valid,
      const double gradJthick_face[3],
      const double grad_log_lapse[3],
      const double W_face,
      const double V_face[3],
      const double chi_tr_face,
      const double D_face,
      const double delta_l,
      double *restrict corrected_flux_tildeE,
      double *restrict a_face) {
  if(m1_params == NULL || metric_face == NULL || gradJthick_face == NULL
     || V_face == NULL || corrected_flux_tildeE == NULL) {
    return ghl_error_m1_null_pointer;
  }
  if(!isfinite(hll_flux_tildeE) || !isfinite(E_star) || !isfinite(chi_tr_face)
     || chi_tr_face < 0.0 || !isfinite(D_face) || D_face < 0.0 || !isfinite(delta_l)
     || delta_l <= 0.0) {
    return ghl_error_m1_invalid_state;
  }

  double corrected_flux_candidate = hll_flux_tildeE;
  double a_candidate = 1.0;

  ghl_error_codes_t error = ghl_m1_validate_direction(direction);
  if(error != ghl_success) {
    return error;
  }

  const double tau_face = chi_tr_face * delta_l;
  if(tau_face < m1_params->zeta_min) {
    *corrected_flux_tildeE = corrected_flux_candidate;
    if(a_face != NULL) {
      *a_face = a_candidate;
    }
    return ghl_success;
  }
  if(!(Jthick_L_is_valid && isfinite(Jthick_L) && Jthick_L > 0.0)
     || !(Jthick_R_is_valid && isfinite(Jthick_R) && Jthick_R > 0.0)) {
    *corrected_flux_tildeE = corrected_flux_candidate;
    if(a_face != NULL) {
      *a_face = a_candidate;
    }
    return ghl_success;
  }
  if(grad_log_lapse == NULL
     && !ghl_m1_face_velocity_is_valid(metric_face, W_face, V_face)) {
    *corrected_flux_tildeE = corrected_flux_candidate;
    if(a_face != NULL) {
      *a_face = a_candidate;
    }
    return ghl_success;
  }
  for(int i = 0; i < 3; ++i) {
    if(!isfinite(gradJthick_face[i])) {
      return ghl_error_m1_invalid_state;
    }
  }

  /*
   * Blend law: a = exp(-tau_face). The thick-limit asymptotic flux dominates
   * once tau_face is of order unity (a ~ 4.5e-5 at tau=10, ~2e-9 at tau=20),
   * while a -> 1 exactly as tau_face -> 0 (thin regime, input flux kept).
   * In the diffusion limit (Radice et al. 2022, Sec. 4.2), implicit
   * scattering combined with the slower tanh(1/tau)
   * decay leaves numerical diffusion of order D_num = c/(2 chi_tr).
   * The exponential removes that floor and preserves both limits.
   * An overflowing positive optical depth gives the thick limit a = 0.
   */
  const double a = exp(-tau_face);
  const int d = (int)direction;
  const double Jthick_face = ghl_rusanov_average_finite(Jthick_L, Jthick_R);

  const double *grad_J = gradJthick_face;
  double static_force[3];
  if(grad_log_lapse != NULL) {
    for(int i = 0; i < 3; ++i) {
      // For static matter the acceleration is a_i = partial_i log(alpha).
      static_force[i]
            = fabs(grad_log_lapse[i]) <= DBL_MAX / 4.0
                    ? fma(Jthick_face, 4.0 * grad_log_lapse[i], gradJthick_face[i])
                    : fma(4.0 * Jthick_face, grad_log_lapse[i], gradJthick_face[i]);
      if(!isfinite(grad_log_lapse[i])) {
        return ghl_error_m1_invalid_state;
      }
    }
    gradJthick_face = static_force;
  }

  const double W2 = SQR(W_face);
  const double F_adv = (4.0 * W2 * V_face[d] / 3.0) * Jthick_face;
  // Accumulate (gamma^di + V^d V^i) grad_i J in one sum. The
  // low part of V.grad J can determine the sign of the projection.
  ghl_m1_compensated_pair projection = { 0.0, 0.0 };
  for(int i = 0; i < 3; ++i) {
    ghl_m1_add_product(&projection, metric_face->gammaUU[d][i], gradJthick_face[i]);
    if(V_face[d] != 0.0) {
      ghl_m1_add_triple_product(&projection, V_face[d], V_face[i], gradJthick_face[i]);
    }
  }
  const double gradient = projection.hi + projection.lo;
  const double F_diff = W_face * D_face * gradient;
  const double scalar_shift = fmax(
        E_star, m1_params->state_admission == ghl_m1_state_admission_positive
                      ? 0.0
                      : m1_params->E_floor);
  // Subtract comparable advective and diffusive fluxes directly.
  // When diffusion is small, cancel the shift before adding it.
  const double alpha = metric_face->lapse;
  const double beta = metric_face->betaU[d];
  const double advection
        = ghl_m1_difference_of_products(alpha, F_adv, beta, scalar_shift);
  const double asymptotic = fabs(F_diff) >= 0.5 * fabs(F_adv) || !isfinite(advection)
                                  ? ghl_m1_difference_of_products(
                                          alpha, F_adv - F_diff, beta, scalar_shift)
                                  : fma(-alpha, F_diff, advection);
  const double flux_asym = metric_face->sqrt_detgamma * asymptotic;
  // Retain the asymptotic contribution even when exp(-tau) rounds to one.
  const double asym_weight = a > 0.5 ? -expm1(-tau_face) : 1.0 - a;
  // The weight alone may underflow while its product with the flux
  // remains normal. Apply half the optical depth twice in that range.
  double hyperbolic = a * hll_flux_tildeE;
  if(a < DBL_MIN) {
    const double half_weight = exp(-0.5 * tau_face);
    hyperbolic = (hll_flux_tildeE * half_weight) * half_weight;
  }
  corrected_flux_candidate = hyperbolic + asym_weight * flux_asym;
  if(!isnormal(F_diff) && D_face != 0.0 && gradient != 0.0 && isfinite(gradient)
     && isfinite(advection)) {
    // Include lapse, volume and blend before rounding the diffusive term.
    // This also works when long double has the same range as double.
    int ew, ed, eg, ea, ev, eb;
    const double product = frexp(W_face, &ew) * frexp(D_face, &ed) * frexp(gradient, &eg)
                           * frexp(alpha, &ea) * frexp(metric_face->sqrt_detgamma, &ev)
                           * frexp(asym_weight, &eb);
    const double diffusion = scalbn(product, ew + ed + eg + ea + ev + eb);
    const double adv = ghl_m1_scaled_product_ratio(
          asym_weight, metric_face->sqrt_detgamma, advection, 1.0, false);
    corrected_flux_candidate = hyperbolic + (adv - diffusion);
  }
  if(!isfinite(corrected_flux_candidate) || (fabs(F_adv) < DBL_MIN && V_face[d] != 0.0)
     || (fabs(asymptotic) < DBL_MIN && F_adv != F_diff
         && fabs(alpha * (F_adv - F_diff)) < DBL_MIN && isnormal(F_diff))) {
    // The lapse, volume and blend can restore a flux outside double range.
    // Keep the compensated projection when it fits.
    long double grad = gradient, static_diffusion = 0.0L;
    if(!isfinite(gradient)) {
      grad = 0.0L;
      for(int i = 0; i < 3; ++i) {
        const double force = gradJthick_face[i];
        if(grad_log_lapse != NULL && !isfinite(force)) {
          // Include D and the inverse metric before restoring the force exponent.
          int ej, el, ed, eg;
          const double j = frexp(Jthick_face, &ej);
          const double l = frexp(grad_log_lapse[i], &el);
          const double scaled_force = fma(4 * j, l, scalbn(grad_J[i], -ej - el));
          const double coeff
                = frexp(D_face, &ed) * frexp(metric_face->gammaUU[d][i], &eg);
          static_diffusion
                += scalbnl((long double)coeff * scaled_force, ej + el + ed + eg);
          continue;
        }
        grad += (metric_face->gammaUU[d][i] + (long double)V_face[d] * V_face[i])
                * force;
      }
    }
    const long double adv = (4.0L / 3.0L) * W_face * W_face * V_face[d] * Jthick_face;
    const long double diff = (long double)W_face * D_face * grad + static_diffusion;
    const long double shift = (long double)beta * scalar_shift;
    const long double thick = fabsl(diff) >= 0.5L * fabsl(adv)
                                    ? alpha * (adv - diff) - shift
                                    : (alpha * adv - shift) - alpha * diff;
    corrected_flux_candidate
          = hyperbolic + (long double)asym_weight * metric_face->sqrt_detgamma * thick;
  }
  if(!isfinite(corrected_flux_candidate)) {
    return ghl_error_m1_invalid_state;
  }
  a_candidate = a;
  *corrected_flux_tildeE = corrected_flux_candidate;
  if(a_face != NULL) {
    *a_face = a_candidate;
  }
  return ghl_success;
}

ghl_error_codes_t ghl_m1_compute_diffusion_flux(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric_face,
      const ghl_m1_direction_t direction,
      const double hll_flux_tildeE,
      const double E_star,
      const double Jthick_L,
      const bool Jthick_L_is_valid,
      const double Jthick_R,
      const bool Jthick_R_is_valid,
      const double gradJthick_face[3],
      const double W_face,
      const double V_face[3],
      const double chi_tr_face,
      const double D_face,
      const double delta_l,
      double *restrict corrected_flux_tildeE,
      double *restrict a_face) {
  return compute_diffusion_flux(
        m1_params, metric_face, direction, hll_flux_tildeE, E_star, Jthick_L,
        Jthick_L_is_valid, Jthick_R, Jthick_R_is_valid, gradJthick_face, NULL, W_face,
        V_face, chi_tr_face, D_face, delta_l, corrected_flux_tildeE, a_face);
}

ghl_error_codes_t ghl_m1_compute_static_diffusion_flux(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric_face,
      const ghl_m1_direction_t direction,
      const double hll_flux_tildeE,
      const double E_star,
      const double Jthick_L,
      const bool Jthick_L_is_valid,
      const double Jthick_R,
      const bool Jthick_R_is_valid,
      const double gradJthick_face[3],
      const double grad_log_lapse[3],
      const double chi_tr_face,
      const double D_face,
      const double delta_l,
      double *restrict corrected_flux_tildeE,
      double *restrict a_face) {
  if(grad_log_lapse == NULL) {
    return ghl_error_m1_null_pointer;
  }
  const double rest[3] = { 0 };
  return compute_diffusion_flux(
        m1_params, metric_face, direction, hll_flux_tildeE, E_star, Jthick_L,
        Jthick_L_is_valid, Jthick_R, Jthick_R_is_valid, gradJthick_face, grad_log_lapse,
        1.0, rest, chi_tr_face, D_face, delta_l, corrected_flux_tildeE, a_face);
}

ghl_error_codes_t ghl_m1_compute_neutrino_diffusion_flux(
      const ghl_m1_parameters *restrict m1_params,
      const ghl_metric_quantities *restrict metric_face,
      const ghl_m1_direction_t direction,
      const double hll_flux_tildeE,
      const double E_star,
      const double Jthick_L,
      const bool Jthick_L_is_valid,
      const double Jthick_R,
      const bool Jthick_R_is_valid,
      const double gradJthick_face[3],
      const double W_face,
      const double V_face[3],
      const ghl_m1_neutrino_rates *restrict rates_face,
      const double D_face,
      const double delta_l,
      double *restrict corrected_flux_tildeE,
      double *restrict a_face) {
  if(rates_face == NULL) {
    return ghl_error_m1_null_pointer;
  }
  return ghl_m1_compute_diffusion_flux(
        m1_params, metric_face, direction, hll_flux_tildeE, E_star, Jthick_L,
        Jthick_L_is_valid, Jthick_R, Jthick_R_is_valid, gradJthick_face, W_face, V_face,
        rates_face->kappa_tr, D_face, delta_l, corrected_flux_tildeE, a_face);
}
