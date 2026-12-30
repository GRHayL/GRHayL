#ifndef NRPYLEAKAGE_COHERENT_SCATTERING_H_
#define NRPYLEAKAGE_COHERENT_SCATTERING_H_

#include "ghl_radiation.h"
#include <float.h>
#include <math.h>

/* Use the dilute limit when the fugacity is below DBL_MIN. */
static inline double nrpyl_moment_ratio(
      const double eta,
      const double numerator,
      const double denominator,
      const double dilute_ratio) {
  return eta < log(DBL_MIN) ? dilute_ratio : numerator / denominator;
}

/*
 * Coherent scattering weights number by F4/F2 and energy by F5/F3.
 * Their dilute limits are 12 and 20, respectively.
 */
double nrpyl_coherent_moment_ratio(
      const double eta,
      const double numerator,
      const double denominator,
      const bool energy) __attribute__((visibility("hidden")));
/*
 * Multiply the coherent coefficient by the selected grey FD moment ratio.
 * The caller supplies C T² so both moments reuse the same temperature factor.
 */
static inline double nrpyl_coherent_opacity(
      const double coefficient_T_squared,
      const double eta,
      const double numerator,
      const double denominator,
      const bool energy) {
  return coefficient_T_squared
         * nrpyl_coherent_moment_ratio(eta, numerator, denominator, energy);
}

/*
 * Coherent elastic vector scattering on a representative heavy nucleus.
 * kappa_tr(E)=C_h E^2 [cm^-1], E in MeV, n_h=rho X_h/(m_u A).
 * Qw=A-(2-4sin²theta_W)Z. Weighting by (1-mu) gives sigma0 Qw²/24;
 * the total cross section has /16. nuX_WeakRates uses the latter and
 * neutron-only charge A-Z; this deliberate difference is documented.
 * Grey moments: C_h T² F4/F2 (number), C_h T² F5/F3 (energy).
 * No form factors, ion correlations, recoil or emissivity are included.
 * LS220 tabulates the alpha fraction separately. When alpha scattering is
 * active, allow the mass fractions to sum to 1 + 1e-9 instead of using
 * the tighter interpolation tolerance for free nucleons and heavy nuclei.
 * The coefficient is unchanged on error. Disabled channels require no EOS inputs.
 */
static inline ghl_error_codes_t nrpyl_coherent_scattering_coefficients(
      const ghl_nrpyleakage_medium *restrict m,
      const double rho_cgs,
      const double X_n,
      const double X_p,
      double *restrict coefficient_cgs,
      double components[2]) {
  if(coefficient_cgs == NULL) {
    return ghl_error_nrpyleakage_medium_invalid;
  }
  const bool heavy = m != NULL && m->use_coherent_scattering;
  const bool alpha = m != NULL && m->use_alpha_scattering;
  if(!heavy && !alpha) {
    *coefficient_cgs = 0.0;
    if(components != NULL) {
      components[0] = components[1] = 0.0;
    }
    return ghl_success;
  }
  if((heavy && !m->has_X_h) || (alpha && !m->has_X_a)) {
    return ghl_error_nrpyleakage_medium_unavailable;
  }
  double X_h = heavy ? m->X_h : 0.0;
  double X_a = alpha ? m->X_a : 0.0;
  const double gamma_64 = 64.0 * DBL_EPSILON / (1.0 - 64.0 * DBL_EPSILON);
  const double fraction_roundoff = 27.0 * gamma_64;
  const double sum_tolerance = alpha ? 1.0e-9 : fraction_roundoff;
  if(!robust_isfinite(X_h) || X_h < -fraction_roundoff || X_h > 1.0 + fraction_roundoff
     || !robust_isfinite(X_a) || X_a < -fraction_roundoff
     || X_a > 1.0 + fraction_roundoff || !robust_isfinite(X_n) || X_n < 0.0 || X_n > 1.0
     || !robust_isfinite(X_p) || X_p < 0.0 || X_p > 1.0 || !robust_isfinite(rho_cgs)
     || rho_cgs < 0.0) {
    return ghl_error_nrpyleakage_medium_invalid;
  }
  X_h = fmin(1.0, fmax(0.0, X_h));
  X_a = fmin(1.0, fmax(0.0, X_a));
  if(X_n + X_p + X_h + X_a > 1.0 + sum_tolerance) {
    return ghl_error_nrpyleakage_medium_invalid;
  }
  double heavy_coefficient = 0.0;
  if(X_h > 0.0) {
    if(!m->has_Abar || !m->has_Zbar) {
      return ghl_error_nrpyleakage_medium_unavailable;
    }
    if(!robust_isfinite(m->Abar) || m->Abar <= 0.0 || !robust_isfinite(m->Zbar)
       || m->Zbar < 0.0 || m->Zbar > m->Abar) {
      return ghl_error_nrpyleakage_medium_invalid;
    }
    const double Qw = m->Abar - (2.0 - 4.0 * NRPyLeakage_sinthw2) * m->Zbar;
    const double nh = (rho_cgs / NRPyLeakage_amu) * X_h / m->Abar;
    heavy_coefficient = nh * NRPyLeakage_sigma_0 * Qw * Qw
                        / (24.0 * NRPyLeakage_m_e_c2 * NRPyLeakage_m_e_c2);
  }
  double alpha_coefficient = 0.0;
  if(X_a > 0.0) {
    const double charge = 8.0 * NRPyLeakage_sinthw2;
    const double density = (rho_cgs / NRPyLeakage_amu) * X_a / 4.0;
    alpha_coefficient = density * NRPyLeakage_sigma_0 * charge * charge
                        / (24.0 * NRPyLeakage_m_e_c2 * NRPyLeakage_m_e_c2);
  }
  const double result = heavy_coefficient + alpha_coefficient;
  if(!robust_isfinite(result)) {
    return ghl_error_nrpyleakage_medium_invalid;
  }
  *coefficient_cgs = result;
  if(components != NULL) {
    components[0] = heavy_coefficient;
    components[1] = alpha_coefficient;
  }
  return ghl_success;
}
static inline ghl_error_codes_t nrpyl_coherent_scattering_coefficient(
      const ghl_nrpyleakage_medium *restrict medium,
      double rho_cgs,
      double X_n,
      double X_p,
      double *restrict coefficient_cgs) {
  return nrpyl_coherent_scattering_coefficients(
        medium, rho_cgs, X_n, X_p, coefficient_cgs, NULL);
}

#endif // NRPYLEAKAGE_COHERENT_SCATTERING_H_
