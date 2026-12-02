#ifndef GHL_NRPYLEAKAGE_NC_RECOIL_H_
#define GHL_NRPYLEAKAGE_NC_RECOIL_H_

#include "ghl.h"
#include <ghl_build_config.h>

#ifdef __cplusplus
extern "C" {
#endif

/** Material-spectrum neutral-current transport recoil and weak magnetism.
 * Inputs: T in MeV, electron-neutrino/antineutrino degeneracies.
 * Output: factors[species nue/anue/nux][number/energy][proton/neutron].
 * The heavy group averages equal neutrino/antineutrino spectra at eta=0.
 * Direct interpolation of positive factors; no runtime energy quadrature.
 * Evaluates Horowitz Appendix B form factors at the momentum transfer
 * using the GRHayL baseline constants.
 * Requires 0.1 <= T <= 50, -40 <= eta <= 40 and a supported GRHayL baseline
 * configuration. Disabled builds and unsupported/invalid inputs return
 * ghl_error_nrpyleakage_blocking without modifying output. No extrapolation.
 * This corrects transport opacity, not inelastic energy redistribution.
 */
ghl_error_codes_t NRPyLeakage_compute_nc_recoil_factors(
      double T,
      double eta_nue,
      double eta_anue,
      double factors[3][2][2]);

#ifdef __cplusplus
}
#endif
#endif // GHL_NRPYLEAKAGE_NC_RECOIL_H_
