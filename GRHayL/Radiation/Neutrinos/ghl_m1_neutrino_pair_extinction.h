#ifndef GHL_M1_NEUTRINO_PAIR_EXTINCTION_H_
#define GHL_M1_NEUTRINO_PAIR_EXTINCTION_H_
#include "ghl_m1_neutrino_implicit.h"

#include <float.h>

/* An intermediate in the subnormal range may round away bits that a
 * later multiplier would bring back into range. */
static inline bool ghl_m1_pair_extinction_intermediate_lost(const double value) {
  return fabs(value) < DBL_MIN;
}

/* One shared arithmetic primitive, not a new validation boundary. Callers
 * own their existing admissibility checks and a nonnull output. In particular
 * the current endpoint path retains its zero-occupancy short circuit, while
 * the restored public helper retains positive active equilibrium checks.
 * No rate, floor, closure or interaction-model policy is changed here. */
static inline ghl_error_codes_t ghl_m1_pair_extinction_arithmetic(
      double eta,
      double equilibrium_energy,
      double partner_number,
      double partner_equilibrium,
      double *extinction) {
  if(eta == 0. || partner_number == 0.) {
    *extinction = 0.;
    return ghl_success;
  }
  const double eta_over_equilibrium = eta / equilibrium_energy;
  const double partner_weighted = eta_over_equilibrium * partner_number;
  const double direct = partner_weighted / partner_equilibrium;
  if(isfinite(direct) && direct != 0.0
     && !ghl_m1_pair_extinction_intermediate_lost(eta_over_equilibrium)
     && !ghl_m1_pair_extinction_intermediate_lost(partner_weighted)) {
    *extinction = direct;
    return ghl_success;
  }
  const double numerator[2] = { eta, partner_number };
  const double denominator[2] = { equilibrium_energy, partner_equilibrium };
  if(!ghl_m1_neutrino_scaled_ratio_of_products(
           numerator, 2, denominator, 2, extinction)) {
    return ghl_error_m1_invalid_state;
  }
  return ghl_success;
}

static inline void ghl_m1_pair_zero_fields(ghl_m1_neutrino_rates *restrict rates) {
  rates->inverse_annihilation = (ghl_pair_inverse_material){ 0 };
  for(int process = 0; process < ghl_m1_neutrino_pair_process_count; ++process) {
    rates->eta_N_pair[process] = 0.0;
    rates->eta_E_pair[process] = 0.0;
  }
}

ghl_error_codes_t ghl_m1_pair_make_effective_rates(
      const ghl_m1_neutrino_rates *restrict pair_rates,
      const double partner_n_com,
      const double partner_n_eq,
      const ghl_m1_pair_weight *dilation,
      const double forward,
      ghl_m1_neutrino_rates *restrict effective_rates,
      ghl_scaled_positive *restrict scaled_emission);

#endif
