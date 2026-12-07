#include "NRPyLeakage_coherent_scattering.h"
#include "NRPyLeakage_coherent_reference_ratio.h"

double nrpyl_coherent_moment_ratio(
      const double eta,
      const double numerator,
      const double denominator,
      const bool energy) {
  const double dilute_ratio = energy ? 20.0 : 12.0;
  if(!robust_isfinite(eta)) {
    return nrpyl_moment_ratio(eta, numerator, denominator, dilute_ratio);
  }
  if(eta < -20.0) {
    return dilute_ratio;
  }

  if(eta <= 12.0) {
    const double u = (eta + 20.0) * 64.0;
    const int i = u < 2048.0 ? (int)u : 2047;
    const double lo = nrpyl_coherent_exact_ratio[i][energy];
    const double hi = nrpyl_coherent_exact_ratio[i + 1][energy];
    return lo + (u - i) * (hi - lo);
  }

  /*
   * Divide out the leading powers of eta in the reflection polynomials.
   * At eta > 12 the reflected exponential terms are negligible here.
   */
  const double pi_over_eta = M_PI / eta;
  const double q = pi_over_eta * pi_over_eta;
  const double eta_squared = eta * eta;
  if(energy) {
    return eta_squared
           * (1.0 / 6.0 + q * (5.0 / 6.0 + q * (7.0 / 6.0 + q * 31.0 / 126.0)))
           / (0.25 + q * (0.5 + q * 7.0 / 60.0));
  }
  return eta_squared * (0.2 + q * (2.0 / 3.0 + q * 7.0 / 15.0)) / (1.0 / 3.0 + q / 3.0);
}
