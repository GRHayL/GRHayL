#include "ghl_pair_forward_blocking.h"
#include "ghl_radiation.h"

double NRPyLeakage_pair_vacuum_energy_asymmetry(
      const double mean_e_minus,
      const double mean_e_plus) {
  /* The angle average of the chiral final-state distribution puts half
   * of the electron-positron mean-energy difference into the pair split. */
  const double weight
        = 2.0 * NRPyLeakage_C_V * NRPyLeakage_C_A / NRPyLeakage_C1pC2_nue_anue;
  return weight * ((mean_e_minus - mean_e_plus) / (mean_e_minus + mean_e_plus));
}

void NRPyLeakage_pair_vacuum_forward_ratios(
      const ghl_nrpyleakage_pair_vacuum *vacuum,
      const double number_ratios[2],
      double forward[3]) {
  const double no_bounds[2] = { 0.0, 0.0 };
  ghl_pair_forward_ratios(vacuum, number_ratios, no_bounds, forward);
}
