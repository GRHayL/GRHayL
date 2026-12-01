/*
 * Complete a number-density-only face opacity from each species' own rate
 * bundle and its partner's comoving and equilibrium number densities.
 * The shared extinction helper checks whether annihilation requires energy
 * moments. nux already includes its aggregate pair contribution in kappa_tr.
 */

#include "ghl_m1_transport.h"
#include "ghl_m1.h"

#include <math.h>

ghl_error_codes_t ghl_m1_compute_neutrino_transport_opacities(
      const ghl_m1_neutrino_rates rates[3],
      const double partner_n_com[3],
      double opacity[3]) {
  if(rates == NULL || partner_n_com == NULL || opacity == NULL) {
    return ghl_error_m1_null_pointer;
  }

  double candidate[3] = { 0.0, 0.0, 0.0 };
  for(int species = 0; species < 3; ++species) {
    if(rates[species].species != (ghl_m1_neutrino_species_t)species) {
      return ghl_error_m1_microphysics_failure;
    }
    /* This legacy interface has no energy moments for NEPS reconstruction. */
    if(rates[species].inelastic_scattering) {
      return ghl_error_m1_microphysics_failure;
    }
    double pair_extinct = 0.0;
    if(species == ghl_m1_neutrino_nue || species == ghl_m1_neutrino_anue) {
      const int partner = species == ghl_m1_neutrino_nue ? ghl_m1_neutrino_anue
                                                         : ghl_m1_neutrino_nue;
      if(rates[partner].species != (ghl_m1_neutrino_species_t)partner) {
        return ghl_error_m1_microphysics_failure;
      }
      const ghl_error_codes_t error = ghl_m1_neutrino_pair_energy_extinction(
            &rates[species], partner_n_com[species], rates[partner].n_eq, &pair_extinct);
      if(error != ghl_success) {
        return error;
      }
    }
    candidate[species] = rates[species].kappa_tr + pair_extinct;
    if(!isfinite(candidate[species]) || candidate[species] < 0.0) {
      return ghl_error_m1_microphysics_failure;
    }
  }

  for(int species = 0; species < 3; ++species) {
    opacity[species] = candidate[species];
  }
  return ghl_success;
}
