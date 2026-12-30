#ifndef GHL_M1_NEUTRINO_TIME_INTEGRATOR_H_
#define GHL_M1_NEUTRINO_TIME_INTEGRATOR_H_

#include "ghl_m1_time_integrator.h"

/*
 * Internal source quadrature arithmetic. Leave both components unchanged
 * on overflow of either the running sum or its compensation.
 */
ghl_error_codes_t
ghl_m1_accumulate_lepton(double increment, double *lepton, double *tail);

/* Return infinity for an unresolved or nonfinite step difference. */
long double ghl_m1_source_error_ratio(
      double fine,
      double coarse,
      double initial,
      double atol,
      double rtol,
      double divisor,
      long double tail_difference);

#endif
