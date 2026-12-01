#include "ghl_pair_forward_blocking.h"
#include "ghl_pair_number_blocking.h"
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

double NRPyLeakage_pair_inverse_width_factor(
      const double width,
      const double lte_width,
      const double unblocked_ratio,
      const double lte_mean_sum,
      const double actual_mean_sum) {
  const double width_factor = width / lte_width;
  if(!(unblocked_ratio > 0.0 && actual_mean_sum > lte_mean_sum)) {
    return width_factor;
  }
  /* Continue the compact inverse blocking model from the LTE anchor to
   * the analytic unblocked kernel in the hard-spectrum limit. */
  const double r = lte_mean_sum / actual_mean_sum;
  const double r2 = r * r;
  return width_factor / (r2 + (1.0 - r2) / unblocked_ratio);
}

double ghl_pair_number_blocking_scale_cgs(double T, double mu_e) {
  const double energy = fmax(T, fabs(mu_e));
  const double t = T / energy, m = fabs(mu_e) / energy;
  const double t2 = t * t, m2 = m * m;
  const double pi2 = (double)M_PI * (double)M_PI;
  /* Taylor upper bound on T^4 F3(|mu_e|/T), divided by energy^4.
   * The linear coefficient is (9/2) zeta(3) and the cubic one is ln(2). */
  const double upper = (7 * pi2 * pi2 / 120) * t2 * t2 + 5.4092560642181743 * m * t * t2
                       + (pi2 / 4) * m2 * t2 + 0.6931471805599453 * m2 * m * t
                       + 0.25 * m2 * m2;
  const double phase = 4 * (double)M_PI / NRPyLeakage_hc3;
  return energy * (sqrt(sqrt(upper)) * sqrt(cbrt(9 * phase)));
}
