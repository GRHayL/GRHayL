#ifndef GHL_PAIR_FORWARD_BLOCKING_H_
#define GHL_PAIR_FORWARD_BLOCKING_H_

#include "ghl_nrpyleakage_medium.h"
#include <math.h>

/*
 * With LTE odds b=f_eq/(1-f_eq), the vacancy relative to LTE is
 * (1-f)*(1+b). A supplied upper bound on f gives a lower bound on gain.
 */
static inline double
ghl_pair_forward_vacancy(double odds, double dilution, double max_occupation) {
  const double unblocking = dilution * odds;
  if(max_occupation > 0.0 && odds > 0.0) {
    const double lower = odds - max_occupation * (1.0 + odds);
    if(lower > unblocking) {
      return 1.0 + lower;
    }
  }
  return 1.0 + unblocking;
}

static inline double ghl_pair_forward_factors(
      const ghl_nrpyleakage_pair_vacuum *vacuum,
      const double dilution[2],
      const double max_occupation[2],
      double vacancy[2]) {
  const double de = dilution[0];
  const double da = dilution[1];
  vacancy[0] = ghl_pair_forward_vacancy(vacuum->unblocking[0], de, max_occupation[0]);
  vacancy[1] = ghl_pair_forward_vacancy(vacuum->unblocking[1], da, max_occupation[1]);
  return de * da * vacuum->energy_asymmetry;
}

static inline void ghl_pair_forward_ratios(
      const ghl_nrpyleakage_pair_vacuum *vacuum,
      const double number_ratios[2],
      const double max_occupation[2],
      double forward[3]) {
  const double dilution[2]
        = { 1.0 - fmin(1.0, number_ratios[0]), 1.0 - fmin(1.0, number_ratios[1]) };
  double vacancy[2];
  const double split
        = ghl_pair_forward_factors(vacuum, dilution, max_occupation, vacancy);
  const double number = vacancy[0] * vacancy[1];
  forward[0] = number;
  forward[1] = number * (1.0 + split);
  forward[2] = number * (1.0 - split);
}

#endif // GHL_PAIR_FORWARD_BLOCKING_H_
