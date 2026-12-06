#ifndef NRPYLEAKAGE_PAIR_RANGE_H_
#define NRPYLEAKAGE_PAIR_RANGE_H_

#include "ghl_nrpyleakage.h"

/* Negative log of the vacancy for log odds x. */
static inline double nrpyl_pair_softplus(double x) {
  /* For x >= 34, log1p(exp(-x)) is below half the spacing of x. */
  return x >= 34. ? x : fmax(x, 0.) + log1p(exp(-fabs(x)));
}

/* Round a subnormal exponential with an ordinary exp and a multiply. */
static inline double nrpyl_pair_exp(double x) {
  if(x >= log(DBL_MIN)) {
    return exp(x);
  }
  if(x <= -746.) {
    return 0.;
  }
  const double root = exp(.5 * x);
  return root * root;
}

ghl_error_codes_t nrpyl_pair_extract_log_annihilation_weighted(
      double T,
      double eta_e,
      const double eta_nu[2],
      const double lepton_F3[2],
      const double lepton_F4[2],
      double weak_strength,
      const ghl_nrpyleakage_medium *medium,
      ghl_nrpyleakage_pair_coefficients *packet,
      double *energy);

ghl_error_codes_t nrpyl_pair_extract_log_annihilation(
      double T,
      double eta_e,
      const double eta_nu[2],
      const double lepton_F3[2],
      const double lepton_F4[2],
      const ghl_nrpyleakage_medium *medium,
      ghl_nrpyleakage_pair_coefficients *packet,
      double *energy);

#endif // NRPYLEAKAGE_PAIR_RANGE_H_
