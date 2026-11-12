#ifndef NRPYLEAKAGE_COHERENT_SCATTERING_H_
#define NRPYLEAKAGE_COHERENT_SCATTERING_H_

#include "ghl_radiation.h"
#include <float.h>
#include <math.h>

/* In the exponentially dilute tail F_k=k! exp(eta) to exponentially small
 * error. Cancel that common exponential before it becomes subnormal/zero.
 * At eta<log(DBL_MIN) the neglected corrections are far below binary64 eps. */
static inline double nrpyl_coherent_moment_ratio(const double eta,
      const double numerator, const double denominator, const double dilute_ratio) {
  return eta < log(DBL_MIN) ? dilute_ratio : numerator/denominator;
}

/* Coherent elastic vector scattering on a representative heavy nucleus.
 * kappa_tr(E)=C_h E^2 [cm^-1], E in MeV, n_h=rho X_h/(m_u A).
 * Qw=A-(2-4sin²theta_W)Z. Weighting by (1-mu) gives sigma0 Qw²/24;
 * the total cross section has /16. nuX_WeakRates uses the latter and
 * neutron-only charge A-Z; this deliberate difference is documented.
 * Grey moments: C_h T² F4/F2 (number), C_h T² F5/F3 (energy).
 * No form factors, ion correlations, recoil or emissivity are included.
 * Output is unchanged on error; disabled calls inspect no EOS quantities. */
static inline ghl_error_codes_t nrpyl_coherent_scattering_coefficient(
      const ghl_nrpyleakage_medium *restrict m,
      const double rho_cgs, const double X_n, const double X_p,
      double *restrict coefficient_cgs) {
  if(coefficient_cgs == NULL) return ghl_error_nrpyleakage_medium_invalid;
  if(m == NULL || !m->use_coherent_scattering) {
    *coefficient_cgs=0.0;
    return ghl_success;
  }
  if(!m->has_X_h) return ghl_error_nrpyleakage_medium_unavailable;
  if(!isfinite(m->X_h) || m->X_h < 0.0 || m->X_h > 1.0
     || !isfinite(X_n) || X_n < 0.0 || X_n > 1.0
     || !isfinite(X_p) || X_p < 0.0 || X_p > 1.0
     || !isfinite(rho_cgs) || rho_cgs < 0.0)
    return ghl_error_nrpyleakage_medium_invalid;
  /* Same interpolation-roundoff envelope as free-nucleon blocking. */
  const double roundoff=27.0*(64.0*DBL_EPSILON/(1.0-64.0*DBL_EPSILON));
  if(X_n+X_p+m->X_h > 1.0+roundoff)
    return ghl_error_nrpyleakage_medium_invalid;
  if(m->X_h == 0.0) {
    *coefficient_cgs=0.0;
    return ghl_success; /* Abar/Zbar may be undefined when nuclei are absent. */
  }
  if(!m->has_Abar || !m->has_Zbar)
    return ghl_error_nrpyleakage_medium_unavailable;
  if(!isfinite(m->Abar) || m->Abar <= 0.0 || !isfinite(m->Zbar)
     || m->Zbar < 0.0 || m->Zbar > m->Abar)
    return ghl_error_nrpyleakage_medium_invalid;
  const double Qw=m->Abar-(2.0-4.0*NRPyLeakage_sinthw2)*m->Zbar;
  const double nh=(rho_cgs/NRPyLeakage_amu)*m->X_h/m->Abar;
  const double result=nh*NRPyLeakage_sigma_0*Qw*Qw
                   /(24.0*NRPyLeakage_m_e_c2*NRPyLeakage_m_e_c2);
  if(!isfinite(result)) return ghl_error_nrpyleakage_medium_invalid;
  *coefficient_cgs=result;
  return ghl_success;
}
#endif
