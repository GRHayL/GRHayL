#ifndef GHL_PAIR_FORWARD_BLOCKING_H_
#define GHL_PAIR_FORWARD_BLOCKING_H_

#include "ghl_nrpyleakage.h"
#include <float.h>
#include <math.h>

/* Both flavor energy factors must remain positive, including in vacuum. */
static inline bool ghl_pair_vacuum_valid(const ghl_nrpyleakage_pair_vacuum *v) {
  return robust_isfinite(v->unblocking[0]) && v->unblocking[0] >= 0.0
         && robust_isfinite(v->unblocking[1]) && v->unblocking[1] >= 0.0
         && robust_isfinite(v->energy_asymmetry) && fabs(v->energy_asymmetry) < 1.0;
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

/* Subtract the populations before dividing to retain the difference near LTE. */
static inline double ghl_pair_dilution(const double n, const double n_eq) {
  // A dilute LTE population can round to zero in transport units.
  if(n_eq == 0.0) {
    return n == 0.0 ? 1.0 : 0.0;
  }
  return (n_eq - fmin(n, n_eq)) / n_eq;
}

/*
 * log(v + d*f) with v = 1-f and d = 1-min(n/n_eq,1).
 * In particular, the equilibrium log vacancy can be finite when v rounds
 * to zero, and a positive dilution can still recover the vacuum gain.
 */
static inline double ghl_pair_log_vacancy(
      const double odds,
      const double dilution,
      const double occupation_bound) {
  double log_vacancy;
  if(dilution == 1.0) {
    return 0.0;
  }
  if(odds >= 80.) {
    /*
     * A nonzero difference of binary64 populations gives d >= 2^-54.
     * The omitted correction to log(d) is at most
     * exp(-odds)*(1-d)/d, below relative binary64 roundoff.
     */
    log_vacancy = dilution > 0. ? log(dilution) : -odds;
  }
  else {
    const double tail = nrpyl_pair_exp(-fabs(odds));
    const double normalizer = log1p(tail);
    if(odds > 0.) {
      log_vacancy = (dilution > 0. ? log(dilution + tail) : -odds) - normalizer;
    }
    else {
      log_vacancy = log1p(dilution * tail) - normalizer;
    }
  }
  if(occupation_bound > 0. && occupation_bound < 1.) {
    log_vacancy = fmax(log_vacancy, log1p(-occupation_bound));
  }
  return log_vacancy;
}

/*
 * Retain each log vacancy for callers rescaling an already blocked
 * moment. Subtracting the summed LTE weight can lose a small gain.
 */
static inline double ghl_pair_log_forward_weight(
      const double odds[2],
      const double dilution[2],
      const double bound[2],
      double factors[2]) {
  for(int s = 0; s < 2; ++s) {
    factors[s] = ghl_pair_log_vacancy(odds[s], dilution[s], bound[s]);
  }
  return factors[0] + factors[1];
}

/*
 * With LTE odds b=f_eq/(1-f_eq), the vacancy relative to LTE is
 * (1-f)*(1+b). A supplied upper bound on f gives a lower bound on gain.
 */
static inline double
ghl_pair_forward_vacancy(double odds, double dilution, double max_occupation) {
  const double gain = 1.0 + dilution * odds;
  if(max_occupation > 0.0 && odds > 0.0) {
    // Form the vacancy first. Subtracting nearly equal large odds loses the bound.
    return fmax(gain, (1.0 - max_occupation) * (1.0 + odds));
  }
  return gain;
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

static inline void ghl_pair_forward_from_dilution(
      const ghl_nrpyleakage_pair_vacuum *vacuum,
      const double dilution[2],
      const double max_occupation[2],
      double forward[3]) {
  double vacancy[2];
  const double split
        = ghl_pair_forward_factors(vacuum, dilution, max_occupation, vacancy);
  const double number = vacancy[0] * vacancy[1];
  forward[0] = number;
  forward[1] = number * (1.0 + split);
  forward[2] = number * (1.0 - split);
}

static inline void ghl_pair_forward_ratios(
      const ghl_nrpyleakage_pair_vacuum *vacuum,
      const double number_ratios[2],
      const double max_occupation[2],
      double forward[3]) {
  const double dilution[2]
        = { 1.0 - fmin(1.0, number_ratios[0]), 1.0 - fmin(1.0, number_ratios[1]) };
  ghl_pair_forward_from_dilution(vacuum, dilution, max_occupation, forward);
}

#endif // GHL_PAIR_FORWARD_BLOCKING_H_
