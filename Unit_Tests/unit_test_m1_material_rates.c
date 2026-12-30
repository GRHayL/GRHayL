/* Compare M1 channel selection and unit conversion with the material API. */
#include "../GRHayL/Radiation/Neutrinos/ghl_m1_neutrino_rate_backend.h"
#include "ghl_neutrino_rate_provider.h"
#include "ghl_nrpyleakage_material.h"
#include "m1_test_utils.h"

int main(void) {
  const ghl_nrpyleakage_composition c = { 2., 4., .6, .3 };
  const double rho = 1.e-6, Ye = .3, T = 1.;
  ghl_m1_neutrino_rates rates[3];
  double mismatch[3];
  bool valid[3];
  for(int i = 0; i < 8; ++i) {
    const bool ordinary = i & 1;
    const bool decay = i & 2;
    const ghl_nrpyleakage_medium medium
          = { .use_decay = true, .disable_nc_recoil = i & 4 };
    const int channels = ghl_neutrino_rate_channel_scatter_protons
                         | (decay ? ghl_neutrino_rate_channel_nucleon_decay
                                  : ghl_neutrino_rate_channel_beta_nue);
    const ghl_error_codes_t status = ghl_m1_neutrino_rate_backend_assemble_with_medium(
          &medium, ordinary, channels, 4., rho, T, Ye, c.muhat, c.mu_e, 0., c.muhat,
          c.X_n, c.X_p, rates, mismatch, valid);
#ifdef GHL_DISABLE_HDF5
    M1_TEST_REQUIRE_ERROR(status, ghl_error_used_disabled_hdf5, "M1 backend stub", i);
#else
    M1_TEST_REQUIRE_ERROR(status, ghl_success, "M1 rate assembly", i);
    const ghl_nrpyleakage_config config
          = { .beta_nue = !decay,
              .nucleon_decay = decay,
              .scatter_protons = true,
              .nc_recoil
              = NRPyLeakage_enable_nc_recoil_form_factors && !medium.disable_nc_recoil };
    ghl_nrpyleakage_material_rates_v1 material;
    ghl_abort_if_error(NRPyLeakage_compute_prepared_material_rates_v1(
          &config, &medium, &c, rho, Ye, T, &material, NULL));
    const double L = NRPyLeakage_units_geom_to_cgs_L;
    for(int s = 0; s < 3; ++s) {
      const ghl_nrpyleakage_species_rates_v1 *r = &material.species[s];
      const double multiplicity = s == ghl_m1_neutrino_nux ? 4. : 1.;
      M1_TEST_REQUIRE_CLOSE(
            rates[s].n_eq, multiplicity * r->equilibrium.number * L * L * L, 1.e-13, 0.,
            "M1 LTE number", i);
      M1_TEST_REQUIRE_CLOSE(
            rates[s].kappa_s_energy_squared, r->scatter_e2.energy * L, 1.e-13, 0.,
            "M1 rescalable scattering", i);
      M1_TEST_REQUIRE_CLOSE(
            rates[s].kappa_s_fixed, r->scatter_fixed.energy * L, 1.e-13, 0.,
            "M1 fixed scattering", i);
      M1_TEST_CHECK(rates[s].spectral.use_decay == (decay && s != ghl_m1_neutrino_nux));
      if(s == ghl_m1_neutrino_nux) {
        continue;
      }
      M1_TEST_CHECK(valid[s] == material.capture_selected[s]);
      const ghl_nrpyleakage_cc_rates_v1 *cc = &material.capture[s];
      const ghl_nrpyleakage_moment_pair_v1 opacity
            = ordinary ? cc->kappa_absorption : cc->kappa_relaxation;
      M1_TEST_REQUIRE_CLOSE(
            rates[s].kappa_a_N, opacity.number * L, 1.e-13, 0., "M1 number absorption",
            i);
      M1_TEST_REQUIRE_CLOSE(
            rates[s].kappa_a_E, opacity.energy * L, 1.e-13, 0., "M1 energy absorption",
            i);
    }
#endif
  }
  return 0;
}
