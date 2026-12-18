// GRHayL columns of the matched opacity panels. The reference calculation
// in matched.py uses only the input state and independent physical constants.
#include "NRPyLeakage_coherent_scattering.h"
#include "ghl_nrpyleakage_material.h"

double nuclear_opacity(
      double rho,
      double T,
      double X,
      double A,
      double Z,
      double eta,
      int moment) {
  const ghl_nrpyleakage_medium medium = { .use_coherent_scattering = true,
                                          .has_X_h = true,
                                          .has_Abar = true,
                                          .has_Zbar = true,
                                          .X_h = X,
                                          .Abar = A,
                                          .Zbar = Z };
  double coefficient;
  if(nrpyl_coherent_scattering_coefficient(&medium, rho, 0., 0., &coefficient)) {
    return NAN;
  }
  return nrpyl_coherent_opacity(coefficient * T * T, eta, moment == 1);
}

// Processes 0 and 1 give plasmon and bremsstrahlung inverse slopes.
// Process 2 gives the forward electron-pair number and energy gains.
int pair_observables(double T, double eta, int process, double fraction, double *out) {
  const double rho = 1.e12 / NRPyLeakage_units_geom_to_cgs_D;
  const ghl_nrpyleakage_composition state = { T * eta, T * eta, .9, .1 };
  const ghl_nrpyleakage_config config = { .pair_nue_anue = process == 2,
                                          .plasmon_nue_anue = process == 0,
                                          .brems_nue_anue = process == 1 };
  ghl_nrpyleakage_material_rates_v1 rates;
  ghl_nrpyleakage_pair_coefficients pair;
  if(NRPyLeakage_compute_prepared_material_rates_v1(
           &config, NULL, &state, rho, .1, T, &rates, &pair)) {
    return 1;
  }
  const ghl_nrpyleakage_pair_radiation rad
        = { .n = { fraction * pair.n_eq[0], fraction * pair.n_eq[1] },
            .J = { fraction * pair.J_eq[0], fraction * pair.J_eq[1] } };
  const ghl_neutrino_opacities base = { 0 };
  ghl_neutrino_opacities transport;
  ghl_nrpyleakage_pair_sources on, off;
  if(NRPyLeakage_compute_pair_sources(&pair, &rad, &base, &on, &transport)) {
    return 1;
  }
  if(process == 2) {
    out[0] = on.number_source;
    out[1] = on.energy_source[0];
    out[2] = on.energy_source[1];
    return 0;
  }
  pair.pair_inverse = ghl_pair_inverse_off;
  if(NRPyLeakage_compute_pair_sources(&pair, &rad, &base, &off, &transport)) {
    return 1;
  }
  out[0] = (off.number_source - on.number_source) / rad.n[0] / NRPyLeakage_c_light;
  out[1] = on.extinction[0] / NRPyLeakage_c_light;
  return 0;
}
