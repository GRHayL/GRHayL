#include "NRPyLeakage_rate_helpers.h"

/*
 * (c) Leo Werneck
 * Compute Fermi-Dirac integrals according to the approximations
 * in Takahashi, Eid, and Hillebrandt (1978)
 * https://adsabs.harvard.edu/pdf/1978A%26A....67..185T
 */
/*
 * The scalar and grouped evaluations share Fermi-Dirac fits and the
 * numerator exponential on the low-degeneracy branch.
 */
static inline double nrpyl_fermi_moment_2(double z, bool high, double fugacity) {
  return high ? ((1.0 / 3.0) * ((z) * (z) * (z)) + 3.2898999999999998 * z)
                      / (1 - exp(-1.8246 * z))
              : 2 * fugacity / (0.10920000000000001 * exp(0.89080000000000004 * z) + 1);
}

static inline double nrpyl_fermi_moment_3(double z, bool high, double fugacity) {
  return high ? ((1.0 / 4.0) * ((z) * (z) * (z) * (z)) + 4.9348000000000001 * ((z) * (z))
                 + 11.3644)
                      / (1 + exp(-1.9038999999999999 * z))
              : 6 * fugacity / (0.055899999999999998 * exp(0.90690000000000004 * z) + 1);
}

static inline double nrpyl_fermi_moment_4(double z, bool high, double fugacity) {
  return high ? ((1.0 / 5.0) * ((z) * (z) * (z) * (z) * (z))
                 + 6.5796999999999999 * ((z) * (z) * (z)) + 45.457599999999999 * z)
                      / (1 - exp(-1.9483999999999999 * z))
              : 24 * fugacity / (0.0287 * exp(0.92569999999999997 * z) + 1);
}

static inline double nrpyl_fermi_moment_5(double z, bool high, double fugacity) {
  return high ? ((1.0 / 6.0) * pow(z, 6) + 8.2247000000000003 * ((z) * (z) * (z) * (z))
                 + 113.6439 * ((z) * (z)) + 236.53229999999999)
                      / (1 + exp(-1.9726999999999999 * z))
              : 120 * fugacity / (0.0147 * exp(0.94310000000000005 * z) + 1);
}

static inline nrpyl_fermi_integrals nrpyl_evaluate_fermi_moments(double z) {
  const bool high = z > 1e-3;
  const double fugacity = high ? 0.0 : exp(z);
  return (nrpyl_fermi_integrals){
    .F2 = nrpyl_fermi_moment_2(z, high, fugacity),
    .F3 = nrpyl_fermi_moment_3(z, high, fugacity),
    .F4 = nrpyl_fermi_moment_4(z, high, fugacity),
    .F5 = nrpyl_fermi_moment_5(z, high, fugacity),
  };
}

ghl_error_codes_t NRPyLeakage_Fermi_Dirac_integrals(
      const int k,
      const double z,
      double *restrict Fermi_Dirac_integral) {
  const bool high = z > 1e-3;
  switch(k) {
    case 0:
      // Numerically stable form of log(exp(z) + 1).
      *Fermi_Dirac_integral = z > 0.0 ? z + log1p(exp(-z)) : log1p(exp(z));
      return ghl_success;
    case 1:
      *Fermi_Dirac_integral
            = high ? ((1.0 / 2.0) * ((z) * (z)) + 1.6449) / (1 + exp(-1.6855 * z))
                   : exp(z) / (0.21590000000000001 * exp(0.88570000000000004 * z) + 1);
      return ghl_success;
    case 2:
      *Fermi_Dirac_integral = nrpyl_fermi_moment_2(z, high, high ? 0.0 : exp(z));
      return ghl_success;
    case 3:
      *Fermi_Dirac_integral = nrpyl_fermi_moment_3(z, high, high ? 0.0 : exp(z));
      return ghl_success;
    case 4:
      *Fermi_Dirac_integral = nrpyl_fermi_moment_4(z, high, high ? 0.0 : exp(z));
      return ghl_success;
    case 5:
      *Fermi_Dirac_integral = nrpyl_fermi_moment_5(z, high, high ? 0.0 : exp(z));
      return ghl_success;
    default:
      *Fermi_Dirac_integral = 0.0;
      return ghl_error_invalid_fermi_dirac_integral_key;
  }
}

ghl_error_codes_t
nrpyl_fermi_moments(double z, nrpyl_fermi_integrals *restrict moments) {
  /*
   * Heavy-flavor moments have zero degeneracy. Fold those exponentials
   * using the same fits that serve the general case.
   */
  *moments
        = z == 0.0 ? nrpyl_evaluate_fermi_moments(0.0) : nrpyl_evaluate_fermi_moments(z);
  return ghl_success;
}
