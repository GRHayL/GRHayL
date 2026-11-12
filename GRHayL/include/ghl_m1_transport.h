#ifndef GHL_M1_TRANSPORT_H
#define GHL_M1_TRANSPORT_H

#include "ghl_m1.h"

#ifdef __cplusplus
extern "C" {
#endif

/** @ingroup m1_transport
 * Complete transport opacities for one face endpoint over the three M1
 * species.
 *
 * Each opacity[s] is the scalar kappa_tr of the supplied endpoint bundle for
 * species s plus, for the electron flavors, the partner-dependent inverse
 * thermal-pair energy extinction composed by the public
 * ghl_m1_neutrino_pair_energy_extinction helper from that endpoint bundle's
 * pair emissivities/equilibrium, the partner's equilibrium n_eq, and
 * partner_n_com[s], the endpoint comoving density of the partner species for
 * transported species s (nux entries are unused). nux carries
 * its aggregate pair contribution in scalar kappa_tr already and adds no
 * extra extinction. A scalar-zero pair-only electron bundle yields a
 * complete opacity equal to its pair extinction and is valid.
 *
 * This is the per-endpoint pointwise completion only: no ownership, no face
 * averaging, no require-nonzero host policy, no generation validation, and no
 * caching live here. Callers own all of those.
 *
 * Returns:
 *   - ghl_success with opacity[s] published on success;
 *   - ghl_error_m1_null_pointer if rates, partner_n_com, or opacity is NULL;
 *   - ghl_error_m1_microphysics_failure if species identity tags mismatch or
 *     if any completed opacity is nonfinite or negative.
 * opacity[] is unchanged on every error return.
 */
ghl_error_codes_t ghl_m1_compute_neutrino_transport_opacities(
      const ghl_m1_neutrino_rates rates[3],
      const double partner_n_com[3],
      double opacity[3]);

#ifdef __cplusplus
}
#endif

#endif
