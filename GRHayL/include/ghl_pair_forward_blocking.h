#ifndef GHL_PAIR_FORWARD_BLOCKING_H_
#define GHL_PAIR_FORWARD_BLOCKING_H_

#include <math.h>
#include "ghl_nrpyleakage_medium.h"

typedef struct {
  double gain;
  bool limited, kink;
} ghl_pair_forward_leg;

/* With LTE odds b=f_eq/(1-f_eq), the vacancy relative to LTE is
 * (1-f)*(1+b). A supplied upper bound on f gives a lower bound on gain. */
static inline ghl_pair_forward_leg
ghl_pair_forward_vacancy(double odds, double dilution, double max_occupation) {
  const double unblocking = dilution * odds;
  ghl_pair_forward_leg leg = { .gain = 1.0 + unblocking };
  if(max_occupation > 0.0 && odds > 0.0) {
    const double lower = odds - max_occupation * (1.0 + odds);
    leg.kink = lower == unblocking;
    if(lower > unblocking) {
      leg.gain = 1.0 + lower;
      leg.limited = true;
    }
  }
  return leg;
}

static inline void ghl_pair_forward_ratios(
      const ghl_nrpyleakage_pair_vacuum *vacuum,
      const double number_ratios[2],
      const double max_occupation[2],
      double forward[3]) {
  const double de = 1.0 - fmin(1.0, number_ratios[0]);
  const double da = 1.0 - fmin(1.0, number_ratios[1]);
  const double number
        = ghl_pair_forward_vacancy(vacuum->unblocking[0], de, max_occupation[0]).gain
          * ghl_pair_forward_vacancy(vacuum->unblocking[1], da, max_occupation[1]).gain;
  const double split = de * da * vacuum->energy_asymmetry;
  forward[0] = number;
  forward[1] = number * (1.0 + split);
  forward[2] = number * (1.0 - split);
}

#endif // GHL_PAIR_FORWARD_BLOCKING_H_
