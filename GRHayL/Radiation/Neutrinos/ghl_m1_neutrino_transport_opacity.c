/*
 * Complete transport opacity for one face endpoint per species: the scalar
 * kappa_tr (charged-current absorption plus isoenergetic nucleon scattering)
 * from that endpoint's own rate bundle plus, for the electron flavors, the
 * partner-dependent inverse thermal-pair energy extinction evaluated at that
 * endpoint.
 *
 * The endpoint extinction composes the public
 * ghl_m1_neutrino_pair_energy_extinction helper with
 *   - the pair emissivities and equilibrium of the transported species' own
 *     endpoint bundle (eta_E_pair_s[c], J_eq_s), and
 *   - the partner equilibrium target n_eq_partner from the partner species'
 *     endpoint bundle, and
 *   - the partner comoving number density n_com_partner from the partner's
 *     endpoint transport state.
 * Electron flavors have possibly unequal nue/anue equilibria, so the partner
 * equilibrium is never inferred from the transported species' own n_eq. nux
 * carries its aggregate pair contribution in scalar kappa_tr already and
 * adds no extra extinction (no re-applied multiplicity).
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
    double pair_extinct = 0.0;
    if(species == ghl_m1_neutrino_nue || species == ghl_m1_neutrino_anue) {
      const int partner
            = species == ghl_m1_neutrino_nue ? ghl_m1_neutrino_anue
                                             : ghl_m1_neutrino_nue;
      if(rates[partner].species != (ghl_m1_neutrino_species_t)partner) {
        return ghl_error_m1_microphysics_failure;
      }
      const ghl_error_codes_t error = ghl_m1_neutrino_pair_energy_extinction(
            &rates[species], partner_n_com[species], rates[partner].n_eq,
            &pair_extinct);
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
