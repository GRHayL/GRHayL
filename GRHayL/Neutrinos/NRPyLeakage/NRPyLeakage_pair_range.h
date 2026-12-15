#ifndef NRPYLEAKAGE_PAIR_RANGE_H_
#define NRPYLEAKAGE_PAIR_RANGE_H_

#include "ghl_nrpyleakage.h"
#include "ghl_pair_forward_blocking.h"

/* Negative log of the vacancy for log odds x. */
static inline double nrpyl_pair_softplus(double x) {
  /* For x >= 34, log1p(exp(-x)) is below half the spacing of x. */
  return x >= 34. ? x : fmax(x, 0.) + log1p(exp(-fabs(x)));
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

#endif // NRPYLEAKAGE_PAIR_RANGE_H_
