#include "NRPyLeakage_pair_range.h"
#include "ghl_pair_forward_blocking.h"
#include "ghl_radiation.h"
#include <float.h>

double NRPyLeakage_pair_vacuum_energy_asymmetry(
      const double mean_e_minus,
      const double mean_e_plus) {
  /*
   * The angle average of the chiral final-state distribution puts half
   * of the electron-positron mean-energy difference into the pair split.
   */
  const double weight
        = 2.0 * NRPyLeakage_C_V * NRPyLeakage_C_A / NRPyLeakage_C1pC2_nue_anue;
  /* A common energy unit cancels in the split, even if the sum overflows. */
  if(mean_e_minus > DBL_MAX / 2.0 || mean_e_plus > DBL_MAX / 2.0) {
    const double scale = fmax(mean_e_minus, mean_e_plus);
    return weight
           * (((mean_e_minus - mean_e_plus) / scale)
              / (1.0 + fmin(mean_e_minus, mean_e_plus) / scale));
  }
  return weight * ((mean_e_minus - mean_e_plus) / (mean_e_minus + mean_e_plus));
}

void NRPyLeakage_pair_vacuum_forward_ratios(
      const ghl_nrpyleakage_pair_vacuum *vacuum,
      const double number_ratios[2],
      double forward[3]) {
  const double no_bounds[2] = { 0.0, 0.0 };
  ghl_pair_forward_ratios(vacuum, number_ratios, no_bounds, forward);
}

/*
 * Evaluate the same F3 and F4 fits as the ordinary extractor, factoring
 * the dilute leg's fugacity out before computing its mean energy.
 */
ghl_error_codes_t nrpyl_pair_extract_log_annihilation_weighted(
      const double T,
      const double eta_e,
      const double eta_nu[2],
      const double lepton_F3[2],
      const double lepton_F4[2],
      const double weak_strength,
      const ghl_nrpyleakage_medium *medium,
      ghl_nrpyleakage_pair_coefficients *packet,
      double *energy) {
  const double z = fabs(eta_e);
  const int dilute = eta_e >= 0. ? 1 : 0;
  const int dense = 1 - dilute;
  /*
   * At z >= 16*DBL_MAX_EXP the exponential beats T^9 even at DBL_MAX,
   * the fixed normalization, and the degree-five FD polynomial. Both
   * vacuum rates round to zero there and further degeneracy only reduces
   * the bounds. In particular, avoid ever forming F4/F3 of infinities.
   */
  if(z >= 16. * DBL_MAX_EXP) {
    packet->eta_N[0] = *energy = 0.;
    return ghl_success;
  }
  if(!robust_isfinite(z) || !robust_isfinite(lepton_F3[dense])
     || !(lepton_F3[dense] > 0.) || !robust_isfinite(lepton_F4[dense])
     || !(lepton_F4[dense] > 0.) || !robust_isfinite(eta_nu[0])
     || !robust_isfinite(eta_nu[1])) {
    return ghl_error_nrpyleakage_pair_invalid;
  }
  const double d3 = .055899999999999998 * exp(-.90690000000000004 * z);
  const double d4 = .0287 * exp(-.92569999999999997 * z);
  double mean[2];
  mean[dilute] = 4. * (1. + d3) / (1. + d4);
  mean[dense] = lepton_F4[dense] / lepton_F3[dense];
  if(!robust_isfinite(mean[dense])) {
    return ghl_error_nrpyleakage_pair_invalid;
  }
  const double mean_pair = .5 * mean[0] + .5 * mean[1];
  const double log_T = log(T);
  const double log_vacuum_N = log((16. / 9.) * NRPyLeakage_beta * weak_strength * M_PI
                                  * M_PI / (NRPyLeakage_hc3 * NRPyLeakage_hc3))
                              + log(lepton_F3[dense]) + log(6.) - log1p(d3) + 8. * log_T
                              - z;
  const double log_vacuum_E = log_vacuum_N + log_T + log(mean_pair);
  const double odds[2] = { eta_nu[0] - mean_pair, eta_nu[1] - mean_pair };
  const double suppression = nrpyl_pair_softplus(odds[0]) + nrpyl_pair_softplus(odds[1]);
  const double log_N = log_vacuum_N - suppression;
  const double log_E = log_vacuum_E - suppression;
  packet->eta_N[0] = nrpyl_pair_exp(log_N);
  *energy = nrpyl_pair_exp(log_E);
  if(!robust_isfinite(packet->eta_N[0]) || !robust_isfinite(*energy)) {
    return ghl_error_nrpyleakage_nonfinite_output;
  }
  const bool veto = medium && medium->disable_pair_vacancy;
  packet->has_log_annihilation = true;
  packet->log_annihilation_number = veto ? log_N : log_vacuum_N;
  packet->log_annihilation_energy = veto ? log_E : log_vacuum_E;
  packet->log_annihilation_odds[0] = veto ? -INFINITY : odds[0];
  packet->log_annihilation_odds[1] = veto ? -INFINITY : odds[1];
  if(!(medium && medium->disable_pair_energy_asymmetry)) {
    packet->annihilation_vacuum.energy_asymmetry
          = NRPyLeakage_pair_vacuum_energy_asymmetry(mean[0], mean[1]);
  }
  return ghl_success;
}

ghl_error_codes_t nrpyl_pair_extract_log_annihilation(
      const double T,
      const double eta_e,
      const double eta_nu[2],
      const double lepton_F3[2],
      const double lepton_F4[2],
      const ghl_nrpyleakage_medium *medium,
      ghl_nrpyleakage_pair_coefficients *packet,
      double *energy) {
  return nrpyl_pair_extract_log_annihilation_weighted(
        T, eta_e, eta_nu, lepton_F3, lepton_F4, NRPyLeakage_C1pC2_nue_anue, medium,
        packet, energy);
}
