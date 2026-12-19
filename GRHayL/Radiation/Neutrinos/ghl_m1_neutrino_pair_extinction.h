#ifndef GHL_M1_NEUTRINO_PAIR_EXTINCTION_H_
#define GHL_M1_NEUTRINO_PAIR_EXTINCTION_H_
#include "ghl_m1_neutrino_implicit.h"

/*
 * A dilute coefficient already includes the two equilibrium denominators.
 * A positive product rounded to zero would suppress a reciprocal reaction.
 */
static inline bool
ghl_m1_pair_dilute_product(double coefficient, double partner_number, double *product) {
  const double value = coefficient * partner_number;
  if(!isfinite(value) || coefficient < 0.0
     || (value == 0.0 && coefficient != 0.0 && partner_number != 0.0)) {
    return false;
  }
  *product = value;
  return true;
}

/*
 * A nonzero extinction that rounds to zero invalidates the M1 step.
 * The Jacobian uses the same criterion for each reciprocal channel.
 */
static inline ghl_error_codes_t ghl_m1_pair_extinction_arithmetic(
      double eta,
      double equilibrium_energy,
      double partner_number,
      double partner_equilibrium,
      double *extinction) {
  const double result = ghl_pair_extinction_terms(
        eta, 0.0, equilibrium_energy, partner_number, partner_equilibrium);
  if(!isfinite(result) || (result == 0.0 && eta != 0.0 && partner_number != 0.0)) {
    return ghl_error_m1_invalid_state;
  }
  *extinction = result;
  return ghl_success;
}

static inline void ghl_m1_pair_zero_fields(ghl_m1_neutrino_rates *restrict rates) {
  rates->log_annihilation.active = false;
  rates->inverse_number = rates->inverse_energy = 0.0;
  for(int process = 0; process < ghl_m1_neutrino_pair_process_count; ++process) {
    rates->eta_N_pair[process] = 0.0;
    rates->eta_E_pair[process] = 0.0;
  }
}

/*
 * Shared electron-pair number gain over one unit of time or one substep.
 * Apply the step before rounding if a large rate has a small multiplier.
 */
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
      ghl_m1_pair_emission *restrict emission);

#endif
