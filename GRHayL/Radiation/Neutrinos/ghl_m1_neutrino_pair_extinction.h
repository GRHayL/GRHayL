#ifndef GHL_M1_NEUTRINO_PAIR_EXTINCTION_H_
#define GHL_M1_NEUTRINO_PAIR_EXTINCTION_H_
#include "ghl_m1_neutrino_implicit.h"

#include <float.h>

/* An intermediate in the subnormal range may round away bits that a
 * later multiplier would bring back into range. */
static inline bool ghl_m1_pair_extinction_intermediate_lost(const double value) {
  return fabs(value) < DBL_MIN;
}

/* Reciprocal scalar coefficient times the partner density. Preserve a
 * representable result when the intermediate products lose range. */
static inline ghl_error_codes_t ghl_m1_pair_extinction_arithmetic(
      double eta, double equilibrium_energy, double partner_number,
      double partner_equilibrium, double *extinction) {
  if(eta == 0.0 || partner_number == 0.0) {
    *extinction = 0.0;
    return ghl_success;
  }
  const double rate = eta / equilibrium_energy;
  const double occupied = rate * partner_number;
  const double result = occupied / partner_equilibrium;
  if(isfinite(result) && result != 0.0 && !ghl_m1_pair_extinction_intermediate_lost(rate)
     && !ghl_m1_pair_extinction_intermediate_lost(occupied)) {
    *extinction = result;
    return ghl_success;
  }
  const double numerator[2] = { eta, partner_number };
  const double denominator[2] = { equilibrium_energy, partner_equilibrium };
  return ghl_m1_neutrino_scaled_ratio_of_products(numerator, 2, denominator, 2, extinction)
               ? ghl_success : ghl_error_m1_invalid_state;
}

static inline void ghl_m1_pair_zero_fields(ghl_m1_neutrino_rates *restrict rates) {
  for(int process = 0; process < ghl_m1_neutrino_pair_process_count; ++process) {
    rates->eta_N_pair[process] = 0.0;
    rates->eta_E_pair[process] = 0.0;
  }
}

/* Shared electron-pair number gain over one unit of time or one substep.
 * Apply the step before rounding if a large rate has a small multiplier. */
static inline double ghl_m1_pair_forward_number(
      const double eta[ghl_m1_neutrino_pair_process_count],
      double forward,
      double step) {
  const double annihilation = eta[ghl_m1_neutrino_pair_process_pair];
  const double direct
        = step
          * (forward * annihilation + eta[ghl_m1_neutrino_pair_process_plasmon]
             + eta[ghl_m1_neutrino_pair_process_bremsstrahlung]);
  if(isfinite(direct) && (annihilation == 0.0 || isnormal(forward * annihilation))) {
    return direct;
  }
  ghl_scaled_positive gain = ghl_scaled_positive_multiply(
        ghl_scaled_positive_from_double(annihilation),
        ghl_scaled_positive_from_double(forward));
  for(int p = ghl_m1_neutrino_pair_process_plasmon;
      p < ghl_m1_neutrino_pair_process_count; ++p) {
    gain = ghl_scaled_positive_add(gain, ghl_scaled_positive_from_double(eta[p]));
  }
  gain = ghl_scaled_positive_multiply(gain, ghl_scaled_positive_from_double(step));
  return scalbn(gain.mantissa, gain.exponent);
}

ghl_error_codes_t ghl_m1_pair_make_effective_rates(
      const ghl_m1_neutrino_rates *restrict pair_rates,
      const double partner_n_com,
      const double partner_n_eq,
      const double forward,
      ghl_m1_neutrino_rates *restrict effective_rates,
      ghl_scaled_positive *restrict scaled_emission);

#endif
